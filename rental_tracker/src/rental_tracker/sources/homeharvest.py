"""HomeHarvest adapter (unofficial Realtor.com HTTP/2 fallback — free, no key, no browser)."""

from __future__ import annotations

import math
import re
from datetime import date, datetime, timedelta, timezone
from typing import Any, Callable

from ..config import DEFAULT_PROPERTY_TYPE, PullCircle
from ..normalize import (
    build_canonical_address_key,
    classify_bay_area_subregion,
    normalize_iso_date,
    normalize_property_type,
)
from .base import FetchResult, ListingRecord, SourceAdapter

# Scraper signature matches homeharvest.scrape_property keyword arguments.
HomeHarvestScraperFn = Callable[..., list[Any]]


class HomeHarvestUnavailableError(RuntimeError):
    """Raised when the optional homeharvest package is not installed."""


def _default_scraper(
    *,
    location: str,
    listing_type: str = "for_rent",
    property_type: list[str] | None = None,
    limit: int = 1000,
    extra_property_data: bool = False,
    exclude_pending: bool = False,
    parallel: bool = False,
) -> list[Any]:
    """Lazily import and invoke homeharvest.scrape_property with return_type='pydantic'."""
    try:
        import homeharvest  # type: ignore[import-not-found]
    except ImportError as exc:
        raise HomeHarvestUnavailableError(
            "Optional package 'homeharvest' is not installed. "
            "Run: pip install homeharvest (or pip install -e '.[homeharvest]')"
        ) from exc

    results = homeharvest.scrape_property(
        location=location,
        listing_type=listing_type,
        property_type=property_type,
        return_type="pydantic",
        limit=limit,
        extra_property_data=extra_property_data,
        exclude_pending=exclude_pending,
        parallel=parallel,
    )
    if results is None:
        return []
    return list(results)


def _to_homeharvest_property_types(property_type: str | None) -> list[str] | None:
    if not property_type:
        return None
    mapping = {
        "Single Family": "single_family",
        "Townhouse": "townhomes",
        "Condo": "condos",
        "Multi-Family": "multi_family",
        "Manufactured": "mobile",
    }
    out: list[str] = []
    for tok in property_type.split("|"):
        norm = normalize_property_type(tok)
        hh = mapping.get(norm)
        if hh and hh not in out:
            out.append(hh)
    return out or None


def _is_missing(val: Any) -> bool:
    if val is None:
        return True
    if isinstance(val, float) and math.isnan(val):
        return True
    # Handle pandas NA / NaT without importing pandas
    if type(val).__name__ in {"NAType", "NaTType"}:
        return True
    if isinstance(val, str):
        stripped = val.strip()
        if not stripped or stripped.lower() in {"<na>", "nan", "nat", "none", "null", "n/a", "-"}:
            return True
    return False


def _clean_str(val: Any) -> str | None:
    if _is_missing(val):
        return None
    if hasattr(val, "value") and not isinstance(val, (str, bytes)):
        val = val.value
    text = str(val).strip()
    if not text or text.lower() in {"<na>", "nan", "nat", "none", "null"}:
        return None
    return text


def _to_float(val: Any) -> float | None:
    if _is_missing(val) or isinstance(val, bool):
        return None
    text = str(val).strip().replace("$", "").replace(",", "")
    if not text or text.lower() in {"<na>", "nan", "none", "null", "n/a", "-"}:
        return None
    try:
        num = float(text)
    except ValueError:
        return None
    return None if math.isnan(num) else num


def _to_int(val: Any) -> int | None:
    num = _to_float(val)
    return int(round(num)) if num is not None else None


def _parse_date_any(val: Any) -> str | None:
    if _is_missing(val):
        return None
    if isinstance(val, datetime):
        return val.strftime("%Y-%m-%d")
    if isinstance(val, date):
        return val.isoformat()
    return normalize_iso_date(str(val))


def _strip_trailing_unit(street: str, unit: str | None) -> str:
    """Remove trailing duplicate unit marker from street when unit is stored separately."""
    if not street or not unit:
        return street
    esc_unit = re.escape(unit.strip())
    # Strip e.g. ", Unit 1549", " Unit 1549", " #1549"
    cleaned = re.sub(rf"(?:,\s*|\s+){esc_unit}\s*$", "", street, flags=re.IGNORECASE).strip(" ,")
    if cleaned != street:
        return cleaned
    # Also strip bare unit token when preceded by common designators
    bare = re.sub(
        r"^(?:APARTMENT|APT\.?|UNIT|SUITE|STE\.?|SPACE|SPC\.?|#)\s*#?\s*",
        "",
        unit.strip(),
        flags=re.IGNORECASE,
    ).strip()
    if bare:
        esc_bare = re.escape(bare)
        cleaned2 = re.sub(
            rf"(?:,\s*|\s+)(?:(?:APARTMENT|APT\.?|UNIT|SUITE|STE\.?|SPACE|SPC\.?|#)\s*#?\s*)?{esc_bare}\s*$",
            "",
            street,
            flags=re.IGNORECASE,
        ).strip(" ,")
        if cleaned2:
            return cleaned2
    return street


def _sanitize_for_json(obj: Any) -> Any:
    if _is_missing(obj):
        return None
    if isinstance(obj, (datetime, date)):
        return obj.isoformat()
    if isinstance(obj, dict):
        return {str(k): _sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_for_json(v) for v in obj]
    if hasattr(obj, "value") and not isinstance(obj, (str, bytes, int, float, bool)):
        return obj.value
    if isinstance(obj, (str, int, float, bool)):
        return obj
    return str(obj)


def _to_dict(item: Any) -> dict[str, Any] | None:
    if isinstance(item, dict):
        return item
    if hasattr(item, "model_dump"):
        try:
            dumped = item.model_dump(mode="json")
        except TypeError:
            dumped = item.model_dump()
        if isinstance(dumped, dict):
            return dumped
    return None


def parse_homeharvest_item(
    item: Any,
    source_name: str = "homeharvest",
    today: date | None = None,
) -> ListingRecord | None:
    """Parse one HomeHarvest Property Pydantic model or dict (nested or flattened)."""
    raw = _to_dict(item)
    if not raw:
        return None

    # Address extraction: support nested Pydantic `address` dict and flattened DataFrame row
    addr = raw.get("address") if isinstance(raw.get("address"), dict) else {}
    line2 = _clean_str(addr.get("unit") if addr else raw.get("unit"))
    # Prefer `address.street` over `full_line` / `full_street_line` to avoid duplicating unit tokens
    line1 = _clean_str(
        addr.get("street")
        or raw.get("street")
        or addr.get("full_line")
        or raw.get("full_street_line")
    )
    if not line1:
        return None
    if line2:
        line1 = _strip_trailing_unit(line1, line2) or line1

    city = _clean_str(addr.get("city") if addr else raw.get("city"))
    state_raw = _clean_str(addr.get("state") if addr else raw.get("state")) or "CA"
    state = state_raw.upper()[:2]
    zip_code = _clean_str(addr.get("zip") if addr else raw.get("zip_code") or raw.get("zip"))
    formatted = _clean_str(addr.get("formatted_address") if addr else raw.get("formatted_address"))

    # Description / structural attributes
    desc = raw.get("description") if isinstance(raw.get("description"), dict) else {}
    raw_prop_type = _clean_str(
        desc.get("style")
        or desc.get("type")
        or raw.get("style")
        or raw.get("property_type")
    )
    bedrooms = _to_float(desc.get("beds") if "beds" in desc else raw.get("beds"))

    full_baths = _to_float(desc.get("baths_full") if "baths_full" in desc else raw.get("full_baths"))
    half_baths = _to_float(desc.get("baths_half") if "baths_half" in desc else raw.get("half_baths"))
    if full_baths is None and half_baths is None:
        bathrooms = _to_float(raw.get("baths") or raw.get("bathrooms"))
    else:
        bathrooms = (full_baths or 0.0) + 0.5 * (half_baths or 0.0)

    sqft = _to_int(desc.get("sqft") if "sqft" in desc else raw.get("sqft"))
    lot_size = _to_int(desc.get("lot_sqft") if "lot_sqft" in desc else raw.get("lot_sqft"))
    if lot_size is not None and lot_size <= 0:
        lot_size = None

    year_built = _to_int(desc.get("year_built") if "year_built" in desc else raw.get("year_built"))
    if year_built is not None and year_built <= 1700:
        year_built = None

    hoa_fee = _to_float(raw.get("hoa_fee"))
    latitude = _to_float(raw.get("latitude"))
    longitude = _to_float(raw.get("longitude"))

    # Identifiers
    source_listing_id = (
        _clean_str(raw.get("property_id"))
        or _clean_str(raw.get("listing_id"))
        or _clean_str(raw.get("mls_id"))
    )

    # Price & status
    price = _to_float(raw.get("list_price"))
    if price is None:
        price = _to_float(raw.get("list_price_min"))
    if price is not None and price <= 0:
        price = None

    raw_status = (_clean_str(raw.get("status")) or "for_rent").lower()
    if raw_status in {
        "off_market",
        "off market",
        "closed",
        "sold",
        "leased",
        "rented",
        "inactive",
        "removed",
        "expired",
    }:
        status = "closed"
    else:
        status = "active"

    # Dates & DOM
    today_dt = today or datetime.now(timezone.utc).date()
    dom = _to_int(raw.get("days_on_mls"))
    if dom is not None and dom < 0:
        dom = None
    listed_date = _parse_date_any(raw.get("list_date"))
    if not listed_date and dom is not None:
        listed_date = (today_dt - timedelta(days=dom)).isoformat()
    last_seen_date = today_dt.isoformat()

    # Neighborhood & county
    nb_raw = raw.get("neighborhoods")
    if isinstance(nb_raw, (list, tuple)):
        parts = [_clean_str(v) for v in nb_raw]
        neighborhood = ", ".join(p for p in parts if p) or None
    else:
        neighborhood = _clean_str(nb_raw)
    county = _clean_str(raw.get("county"))

    # Advertisers / agent / office
    adv = raw.get("advertisers") if isinstance(raw.get("advertisers"), dict) else {}
    agent = adv.get("agent") if isinstance(adv.get("agent"), dict) else {}
    office = adv.get("office") if isinstance(adv.get("office"), dict) else {}
    broker = adv.get("broker") if isinstance(adv.get("broker"), dict) else {}

    agent_name = _clean_str(agent.get("name") or raw.get("agent_name"))
    office_name = _clean_str(office.get("name") or broker.get("name") or raw.get("office_name") or raw.get("broker_name"))

    url = _clean_str(raw.get("property_url"))
    mls_name = _clean_str(raw.get("mls"))
    mls_number = _clean_str(raw.get("mls_id"))

    # Keep raw_payload compact & JSON-safe
    sanitized = _sanitize_for_json(raw)
    if not isinstance(sanitized, dict):
        sanitized = {}

    return ListingRecord(
        source=source_name,
        source_listing_id=source_listing_id,
        address_line1=line1,
        address_line2=line2,
        formatted_address=formatted,
        city=city,
        state=state,
        zip_code=zip_code,
        county=county,
        neighborhood=neighborhood,
        latitude=latitude,
        longitude=longitude,
        property_type=raw_prop_type,
        bedrooms=bedrooms,
        bathrooms=bathrooms,
        square_footage=sqft,
        lot_size=lot_size,
        year_built=year_built,
        hoa_fee=hoa_fee,
        status=status,
        price=price,
        listed_date=listed_date,
        removed_date=None,
        last_seen_date=last_seen_date,
        days_on_market=dom,
        listing_type=_clean_str(raw.get("status")) or "FOR_RENT",
        url=url,
        agent_name=agent_name,
        office_name=office_name,
        mls_name=mls_name,
        mls_number=mls_number,
        raw_payload=sanitized,
    )


class HomeHarvestAdapter(SourceAdapter):
    """Fetch rental listings via HomeHarvest (unofficial Realtor.com HTTP/2 fallback)."""

    source_name = "homeharvest"

    def __init__(
        self,
        *,
        circles: list[PullCircle] | tuple[PullCircle, ...],
        property_type: str | None = DEFAULT_PROPERTY_TYPE,
        allowed_subregions: tuple[str, ...] | list[str] | None = None,
        limit: int = 1000,
        extra_property_data: bool = False,
        exclude_pending: bool = False,
        parallel: bool = False,
        scraper: HomeHarvestScraperFn | None = None,
    ) -> None:
        self.circles = tuple(circles)
        self.property_type = property_type
        self.allowed_subregions = tuple(allowed_subregions) if allowed_subregions else ()
        self.limit = max(1, int(limit))
        self.extra_property_data = bool(extra_property_data)
        self.exclude_pending = bool(exclude_pending)
        self.parallel = bool(parallel)
        self.scraper = scraper or _default_scraper

    def _allowed_types(self) -> set[str]:
        if not self.property_type:
            return set()
        return {normalize_property_type(tok) for tok in self.property_type.split("|") if tok.strip()}

    @staticmethod
    def _resolve_location(circle: PullCircle) -> str | None:
        if circle.location and circle.location.strip():
            return circle.location.strip()
        if circle.zip_code and circle.zip_code.strip():
            return circle.zip_code.strip()
        if circle.city and circle.city.strip():
            st = (circle.state or "CA").strip().upper()
            return f"{circle.city.strip()}, {st}"
        return None

    def fetch(self) -> FetchResult:
        locations: list[str] = []
        for circle in self.circles:
            loc = self._resolve_location(circle)
            if not loc:
                return FetchResult(
                    records=[],
                    api_requests_used=0,
                    partial=True,
                    error_message=(
                        "HomeHarvest requires a named location (--preset, --city, or --zip); "
                        "raw --lat/--lon coordinates are not supported."
                    ),
                    params={"propertyType": self.property_type},
                )
            locations.append(loc)

        hh_types = _to_homeharvest_property_types(self.property_type)
        allowed_types = self._allowed_types()

        query_meta: dict[str, Any] = {
            "locations": locations,
            "propertyType": self.property_type,
            "homeHarvestPropertyTypes": hh_types,
            "limit": self.limit,
            "extraPropertyData": self.extra_property_data,
            "excludePending": self.exclude_pending,
            "parallel": self.parallel,
        }

        records: list[ListingRecord] = []
        seen_keys: set[str] = set()
        run_requests = 0
        partial = False
        error_msg: str | None = None

        for loc in locations:
            try:
                rows = self.scraper(
                    location=loc,
                    listing_type="for_rent",
                    property_type=hh_types,
                    limit=self.limit,
                    extra_property_data=self.extra_property_data,
                    exclude_pending=self.exclude_pending,
                    parallel=self.parallel,
                )
                run_requests += 1
            except HomeHarvestUnavailableError as exc:
                partial = True
                error_msg = str(exc)
                break
            except Exception as exc:
                partial = True
                error_msg = f"HomeHarvest error for '{loc}': {type(exc).__name__}: {exc}"
                break

            for item in rows:
                rec = parse_homeharvest_item(item, source_name=self.source_name)
                if rec is None:
                    continue
                if allowed_types and normalize_property_type(rec.property_type) not in allowed_types:
                    continue
                if self.allowed_subregions:
                    sub = classify_bay_area_subregion(rec.city, rec.county, rec.zip_code)
                    if sub not in self.allowed_subregions:
                        continue
                dedup_key = rec.source_listing_id or build_canonical_address_key(
                    rec.address_line1,
                    rec.address_line2,
                    rec.city,
                    rec.state,
                    rec.zip_code,
                )
                if dedup_key in seen_keys:
                    continue
                seen_keys.add(dedup_key)
                records.append(rec)

        return FetchResult(
            records=records,
            api_requests_used=run_requests,
            partial=partial,
            error_message=error_msg,
            params=query_meta,
        )
