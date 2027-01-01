"""HouseData REST API adapter (free 1,000 lookups/mo, no credit card, hard pause at limit)."""

from __future__ import annotations

import json
import sqlite3
import urllib.error
import urllib.parse
import urllib.request
from datetime import date, datetime, timedelta, timezone
from typing import Any, Callable

from ..config import DEFAULT_PROPERTY_TYPE, PullCircle
from ..db import get_monthly_api_usage
from ..normalize import (
    build_canonical_address_key,
    classify_bay_area_subregion,
    normalize_iso_date,
    normalize_property_type,
)
from .base import FetchResult, ListingRecord, SourceAdapter

HOUSEDATA_BASE_URL = "https://api.housedata.dev"
MAX_COORD_PAGE_SIZE = 200
MAX_SEARCH_PAGE_SIZE = 40
MAX_ZILLOW_RESULTS = 1000
MAX_RADIUS_MILES = 10.0
FREE_BATCH_LIMIT = 10

# (method, url, headers, json_body_or_none) -> parsed JSON dict/list
HouseDataFetcherFn = Callable[[str, str, dict[str, str], dict[str, Any] | None], Any]


class HouseDataQuotaError(RuntimeError):
    """Raised when HouseData returns HTTP 429 quota_exceeded or rate_limited."""


def _default_fetcher(
    method: str,
    url: str,
    headers: dict[str, str],
    body: dict[str, Any] | None = None,
) -> Any:
    data = json.dumps(body).encode("utf-8") if body is not None else None
    req_headers = dict(headers)
    if data is not None:
        req_headers.setdefault("Content-Type", "application/json")
    req = urllib.request.Request(url, data=data, headers=req_headers, method=method.upper())
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read().decode("utf-8")
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")[:500]
        if exc.code == 429:
            raise HouseDataQuotaError(f"HouseData HTTP 429: {err_body}") from exc
        raise RuntimeError(f"HouseData HTTP {exc.code}: {err_body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"HouseData connection error: {exc.reason}") from exc

    return json.loads(raw)


def _to_housedata_home_types(property_type: str | None) -> str | None:
    if not property_type:
        return None
    mapping = {
        "Single Family": "SingleFamily",
        "Townhouse": "Townhome",
        "Condo": "Condo",
        "Multi-Family": "MultiFamily",
        "Apartment": "Apartment",
        "Manufactured": "Manufactured",
    }
    out: list[str] = []
    for tok in property_type.split("|"):
        norm = normalize_property_type(tok)
        hd = mapping.get(norm)
        if hd and hd not in out:
            out.append(hd)
    return ",".join(out) if out else None


def _to_float(val: Any) -> float | None:
    if val is None or val == "" or isinstance(val, bool):
        return None
    if isinstance(val, dict):
        for k in ("value", "amount", "fee", "minPrice"):
            if k in val and val[k] is not None:
                return _to_float(val[k])
        return None
    text = str(val).strip().replace("$", "").replace(",", "")
    if not text or text.lower() in {"null", "none", "n/a", "-"}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _to_int(val: Any) -> int | None:
    num = _to_float(val)
    return int(round(num)) if num is not None else None


def _parse_date_any(val: Any) -> str | None:
    if val is None or val == "":
        return None
    if isinstance(val, (int, float)):
        ts = float(val)
        # Epoch milliseconds vs seconds
        if ts > 1e11:
            ts /= 1000.0
        if ts > 1e8:
            try:
                return datetime.fromtimestamp(ts, tz=timezone.utc).strftime("%Y-%m-%d")
            except (OSError, ValueError):
                return None
        return None
    return normalize_iso_date(val)


def _extract_lot_sqft(obj: dict[str, Any], facts: dict[str, Any]) -> int | None:
    raw_val = (
        obj.get("lotSize")
        if obj.get("lotSize") is not None
        else obj.get("lotAreaValue")
    )
    unit = obj.get("lotAreaUnits") or obj.get("lotAreaUnit")
    if raw_val is None and isinstance(obj.get("lot"), dict):
        raw_val = obj["lot"].get("size") or obj["lot"].get("area") or obj["lot"].get("sqft")
        unit = unit or obj["lot"].get("units") or obj["lot"].get("unit")
    if raw_val is None:
        raw_val = facts.get("lotSize") if facts.get("lotSize") is not None else facts.get("lotAreaValue")
        unit = unit or facts.get("lotAreaUnits") or facts.get("lotAreaUnit")
    if raw_val is None and isinstance(facts.get("lot"), dict):
        raw_val = facts["lot"].get("value") or facts["lot"].get("sqft") or facts["lot"].get("size")
        unit = unit or facts["lot"].get("units") or facts["lot"].get("unit")

    val = _to_float(raw_val)
    if val is None or val <= 0:
        return None
    unit_str = str(unit or "").strip().lower()
    if "acre" in unit_str or (not unit_str and val < 25):
        return int(round(val * 43560.0))
    return int(round(val))


def _extract_search_rows(payload: Any) -> tuple[list[dict[str, Any]], bool | None]:
    """Extract row list and optional hasMore indicator from HouseData search payloads."""
    if isinstance(payload, list):
        return payload, None
    if not isinstance(payload, dict):
        return [], False

    has_more: bool | None = None
    if "hasMore" in payload and isinstance(payload["hasMore"], bool):
        has_more = payload["hasMore"]
    elif "nextPage" in payload and isinstance(payload["nextPage"], bool):
        has_more = payload["nextPage"]
    elif payload.get("page") is not None and payload.get("totalPages") is not None:
        try:
            if int(payload["page"]) >= int(payload["totalPages"]):
                has_more = False
        except (TypeError, ValueError):
            pass

    for key in ("searchResults", "results", "items", "listings", "data", "homes"):
        val = payload.get(key)
        if isinstance(val, list):
            return val, has_more
    return [], False


def parse_housedata_item(
    item: dict[str, Any],
    source_name: str = "housedata",
    today: date | None = None,
) -> ListingRecord | None:
    """Parse one HouseData listing row (/search/coordinates, /search, or /v1/search)."""
    if not isinstance(item, dict):
        return None

    result_type = str(item.get("resultType") or "").strip()
    if result_type == "propertyGroup":
        # Apartment community summary row without individual house/townhouse unit record
        return None

    obj = item.get("property") if isinstance(item.get("property"), dict) else item

    # Skip building-only grouped rows from /search/coordinates
    if obj.get("building") and not obj.get("zpid") and not obj.get("address"):
        return None
    if item.get("building") and not obj.get("zpid") and not obj.get("streetAddress") and not obj.get("address"):
        return None

    facts = obj.get("facts") if isinstance(obj.get("facts"), dict) else {}

    # Address extraction (supports nested dict or flat fields)
    addr = obj.get("address")
    if isinstance(addr, dict):
        line1 = str(addr.get("streetAddress") or addr.get("street") or addr.get("line1") or "").strip()
        line2 = str(addr.get("unit") or addr.get("addressLine2") or addr.get("line2") or "").strip() or None
        city = str(addr.get("city") or "").strip() or None
        state = str(addr.get("state") or "CA").strip().upper()[:2]
        zip_code = str(addr.get("zipcode") or addr.get("zipCode") or addr.get("zip") or "").strip() or None
        formatted = str(addr.get("formatted") or addr.get("full") or "").strip() or None
    else:
        formatted = str(addr).strip() if isinstance(addr, str) and addr.strip() else None
        line1 = str(obj.get("streetAddress") or obj.get("addressLine1") or "").strip()
        line2 = str(obj.get("unit") or obj.get("addressLine2") or "").strip() or None
        city = str(obj.get("city") or "").strip() or None
        state = str(obj.get("state") or "CA").strip().upper()[:2]
        zip_code = str(obj.get("zipcode") or obj.get("zipCode") or obj.get("zip") or "").strip() or None
        if not line1 and formatted:
            parts = [p.strip() for p in formatted.split(",")]
            line1 = parts[0]
            if not city and len(parts) >= 2:
                city = parts[1]
            if not zip_code and len(parts) >= 3:
                toks = parts[2].split()
                if toks:
                    state = toks[0][:2].upper()
                if len(toks) >= 2:
                    zip_code = toks[1]

    if not line1:
        return None

    # Coordinates
    loc = obj.get("location") if isinstance(obj.get("location"), dict) else {}
    lat_long = obj.get("latLong") if isinstance(obj.get("latLong"), dict) else {}
    latitude = _to_float(
        obj.get("latitude")
        if obj.get("latitude") is not None
        else loc.get("latitude", loc.get("lat", lat_long.get("latitude")))
    )
    longitude = _to_float(
        obj.get("longitude")
        if obj.get("longitude") is not None
        else loc.get("longitude", loc.get("lng", loc.get("lon", lat_long.get("longitude"))))
    )

    # Identifiers
    raw_id = obj.get("zpid") if obj.get("zpid") is not None else obj.get("propertyId", obj.get("id"))
    source_listing_id = str(raw_id).strip() if raw_id is not None and str(raw_id).strip() else None

    # Structural specs
    prop_type_raw = obj.get("homeType") or obj.get("propertyType") or facts.get("homeType") or facts.get("propertyType")
    bedrooms = _to_float(obj.get("bedrooms") if obj.get("bedrooms") is not None else obj.get("beds", facts.get("bedrooms")))
    bathrooms = _to_float(obj.get("bathrooms") if obj.get("bathrooms") is not None else obj.get("baths", facts.get("bathrooms")))
    sqft = _to_int(
        obj.get("livingArea")
        if obj.get("livingArea") is not None
        else obj.get("area", obj.get("sqft", obj.get("squareFootage", facts.get("livingArea"))))
    )
    lot_size = _extract_lot_sqft(obj, facts)
    year_built = _to_int(obj.get("yearBuilt") if obj.get("yearBuilt") is not None else facts.get("yearBuilt"))
    hoa_fee = _to_float(
        obj.get("hoa")
        if obj.get("hoa") is not None
        else obj.get("monthlyHoaFee", facts.get("hoaFee", facts.get("monthlyHoaFee")))
    )

    # Price & status
    price = _to_float(obj.get("price"))
    if price is not None and price <= 0:
        price = None

    raw_status = str(obj.get("status") or obj.get("listingStatus") or obj.get("homeStatus") or "for_rent").strip().lower()
    if raw_status in {"off_market", "off market", "closed", "leased", "rented", "sold", "inactive", "removed"}:
        status = "closed"
    else:
        status = "active"

    # Dates & DOM
    today_dt = today or datetime.now(timezone.utc).date()
    dom = _to_int(
        obj.get("daysOnZillow")
        if obj.get("daysOnZillow") is not None
        else obj.get("daysOnMarket", facts.get("daysOnZillow"))
    )
    listed_date = (
        _parse_date_any(obj.get("listedDate"))
        or _parse_date_any(obj.get("datePosted"))
        or _parse_date_any(obj.get("onMarketDate"))
        or _parse_date_any(facts.get("onMarketDate"))
    )
    if not listed_date and dom is not None and dom >= 0:
        listed_date = (today_dt - timedelta(days=dom)).isoformat()

    removed_date = _parse_date_any(obj.get("removedDate"))
    last_seen_date = _parse_date_any(obj.get("lastSeenDate")) or today_dt.isoformat()

    # URL normalization
    url_raw = obj.get("detailUrl") or obj.get("url") or obj.get("link")
    url: str | None = None
    if isinstance(url_raw, str) and url_raw.strip():
        u = url_raw.strip()
        if u.startswith("/"):
            url = f"https://www.zillow.com{u}"
        else:
            url = u

    agent = obj.get("agent") if isinstance(obj.get("agent"), dict) else {}
    broker = obj.get("broker") if isinstance(obj.get("broker"), dict) else {}

    return ListingRecord(
        source=source_name,
        source_listing_id=source_listing_id,
        address_line1=line1,
        address_line2=line2,
        formatted_address=formatted,
        city=city,
        state=state,
        zip_code=zip_code,
        county=str(obj.get("county")).strip() if obj.get("county") else None,
        neighborhood=str(obj.get("neighborhood")).strip() if obj.get("neighborhood") else None,
        latitude=latitude,
        longitude=longitude,
        property_type=str(prop_type_raw).strip() if prop_type_raw else None,
        bedrooms=bedrooms,
        bathrooms=bathrooms,
        square_footage=sqft,
        lot_size=lot_size,
        year_built=year_built,
        hoa_fee=hoa_fee,
        status=status,
        price=price,
        listed_date=listed_date,
        removed_date=removed_date,
        last_seen_date=last_seen_date,
        days_on_market=dom,
        listing_type=str(obj.get("listingType") or obj.get("listingSubType") or "Standard")
        if not isinstance(obj.get("listingSubType"), dict)
        else "Standard",
        url=url,
        agent_name=str(agent.get("name")).strip() if agent.get("name") else None,
        office_name=str(broker.get("name")).strip() if broker.get("name") else None,
        mls_name=str(obj.get("mlsName")).strip() if obj.get("mlsName") else None,
        mls_number=str(obj.get("mlsNumber") or obj.get("mlsId")).strip() if (obj.get("mlsNumber") or obj.get("mlsId")) else None,
        raw_payload=dict(item),
    )


def _is_numeric_zpid(listing_id: str | None) -> str | None:
    if not listing_id:
        return None
    s = listing_id.strip()
    if s.startswith("zillow:"):
        s = s.split(":", 1)[1]
    return s if s.isdigit() else None


def _apply_facts(rec: ListingRecord, facts_data: dict[str, Any]) -> None:
    if not isinstance(facts_data, dict):
        return
    facts = facts_data.get("facts") if isinstance(facts_data.get("facts"), dict) else facts_data
    lot_val = _extract_lot_sqft(facts_data, facts)
    if rec.lot_size is None and lot_val is not None:
        rec.lot_size = lot_val
    if rec.year_built is None:
        rec.year_built = _to_int(facts.get("yearBuilt") if facts.get("yearBuilt") is not None else facts_data.get("yearBuilt"))
    if rec.hoa_fee is None:
        rec.hoa_fee = _to_float(facts.get("hoaFee") if facts.get("hoaFee") is not None else facts.get("monthlyHoaFee", facts_data.get("hoa")))
    if rec.square_footage is None:
        rec.square_footage = _to_int(facts.get("livingArea") if facts.get("livingArea") is not None else facts_data.get("livingArea"))
    rec.raw_payload = {**rec.raw_payload, "facts": facts_data}


class HouseDataAdapter(SourceAdapter):
    """Fetch SF Bay Area rental listings from HouseData's free no-card API with hard budget guards."""

    source_name = "housedata"

    def __init__(
        self,
        api_key: str,
        conn: sqlite3.Connection,
        *,
        circles: list[PullCircle] | tuple[PullCircle, ...] | None = None,
        city: str | None = None,
        state: str | None = None,
        zip_code: str | None = None,
        latitude: float | None = None,
        longitude: float | None = None,
        radius: float | None = None,
        property_type: str | None = DEFAULT_PROPERTY_TYPE,
        allowed_subregions: tuple[str, ...] | list[str] | None = None,
        site: str | None = None,  # None | 'zillow' | 'redfin' | 'realtor'
        enrich_facts: bool = False,
        limit: int = MAX_COORD_PAGE_SIZE,
        max_requests: int = 20,
        monthly_cap: int = 950,
        fetcher: HouseDataFetcherFn | None = None,
    ) -> None:
        self.api_key = api_key
        self.conn = conn
        if circles:
            self.circles = tuple(circles)
        else:
            self.circles = (
                PullCircle(
                    label="custom",
                    latitude=latitude,
                    longitude=longitude,
                    radius=radius,
                    city=city,
                    state=state,
                    zip_code=zip_code,
                ),
            )
        self.property_type = property_type
        self.allowed_subregions = tuple(allowed_subregions) if allowed_subregions else ()
        self.site = site.lower() if site else None
        self.enrich_facts = enrich_facts
        self.limit = max(1, min(MAX_COORD_PAGE_SIZE, int(limit)))
        self.max_requests = max(1, int(max_requests))
        self.monthly_cap = max(0, int(monthly_cap))
        self.fetcher = fetcher or _default_fetcher

    def _allowed_types(self) -> set[str]:
        if not self.property_type:
            return set()
        return {normalize_property_type(tok) for tok in self.property_type.split("|") if tok.strip()}

    def _circle_location_string(self, circle: PullCircle) -> str:
        if circle.zip_code:
            return circle.zip_code.strip()
        if circle.city and circle.state:
            return f"{circle.city.strip()}, {circle.state.strip().upper()}"
        return (circle.city or circle.label or "").strip()

    def _enrich_missing_facts(
        self,
        records: list[ListingRecord],
        headers: dict[str, str],
        monthly_used: int,
        run_requests: int,
    ) -> tuple[int, bool, str | None]:
        """Batch-fetch /property/facts for records missing lot_size or year_built not yet complete in SQLite."""
        # Check which properties already have complete lot_size + year_built in DB
        complete_keys: set[str] = set()
        rows = self.conn.execute(
            "SELECT canonical_address_key FROM properties WHERE lot_size IS NOT NULL AND year_built IS NOT NULL"
        ).fetchall()
        for r in rows:
            complete_keys.add(str(r["canonical_address_key"]))

        candidates: list[tuple[str, ListingRecord]] = []
        for rec in records:
            if rec.lot_size is not None and rec.year_built is not None:
                continue
            zpid = _is_numeric_zpid(rec.source_listing_id)
            if not zpid:
                continue
            ckey = build_canonical_address_key(rec.address_line1, rec.address_line2, rec.city, rec.state, rec.zip_code)
            if ckey in complete_keys:
                continue
            candidates.append((zpid, rec))

        if not candidates:
            return run_requests, False, None

        partial = False
        error_msg: str | None = None
        for i in range(0, len(candidates), FREE_BATCH_LIMIT):
            remaining_monthly = self.monthly_cap - (monthly_used + run_requests)
            remaining_run = self.max_requests - run_requests
            allowed = min(remaining_monthly, remaining_run, FREE_BATCH_LIMIT)
            if allowed <= 0:
                partial = True
                error_msg = (
                    f"Stopped facts enrichment at quota cap "
                    f"(monthly {monthly_used + run_requests}/{self.monthly_cap}, run {run_requests}/{self.max_requests})."
                )
                break

            chunk = candidates[i : i + allowed]
            queries = [{"type": "facts", "zpid": zpid} for zpid, _ in chunk]
            url = f"{HOUSEDATA_BASE_URL}/batch"
            try:
                resp = self.fetcher("POST", url, headers, {"queries": queries})
                run_requests += len(chunk)
            except HouseDataQuotaError as exc:
                partial = True
                error_msg = str(exc)
                break
            except Exception as exc:
                partial = True
                error_msg = f"Facts enrichment failed: {exc}"
                break

            results = resp.get("results", []) if isinstance(resp, dict) else []
            for (_zpid, rec), item in zip(chunk, results):
                if isinstance(item, dict) and item.get("ok") and isinstance(item.get("data"), dict):
                    _apply_facts(rec, item["data"])

        return run_requests, partial, error_msg

    def fetch(self) -> FetchResult:
        monthly_used = get_monthly_api_usage(self.conn, source=self.source_name)
        headers = {
            "Accept": "application/json",
            "x-api-key": self.api_key,
        }

        allowed_types = self._allowed_types()
        hd_home_types = _to_housedata_home_types(self.property_type)
        records: list[ListingRecord] = []
        seen_keys: set[str] = set()
        run_requests = 0
        partial = False
        error_msg: str | None = None

        query_meta: dict[str, Any] = {
            "circles": [
                {
                    "label": c.label,
                    "city": c.city,
                    "state": c.state,
                    "zipCode": c.zip_code,
                    "latitude": c.latitude,
                    "longitude": c.longitude,
                    "radius": min(MAX_RADIUS_MILES, c.radius) if c.radius is not None else None,
                }
                for c in self.circles
            ],
            "propertyType": self.property_type,
            "homeTypeParam": hd_home_types,
            "site": self.site or "zillow_default",
            "enrichFacts": self.enrich_facts,
            "limit": self.limit,
            "maxRequests": self.max_requests,
            "monthlyCap": self.monthly_cap,
            "monthlyUsedBefore": monthly_used,
        }

        for circle in self.circles:
            use_coords = (circle.latitude is not None and circle.longitude is not None and not self.site)
            page_size = min(self.limit, MAX_COORD_PAGE_SIZE if use_coords else MAX_SEARCH_PAGE_SIZE)
            page = 1

            while True:
                if monthly_used + run_requests >= self.monthly_cap:
                    partial = True
                    error_msg = (
                        f"Stopped before exceeding monthly HouseData cap "
                        f"({monthly_used + run_requests}/{self.monthly_cap})."
                    )
                    break
                if run_requests >= self.max_requests:
                    partial = True
                    error_msg = f"Stopped at per-run --max-requests={self.max_requests} cap."
                    break

                if use_coords:
                    params: dict[str, Any] = {
                        "latitude": circle.latitude,
                        "longitude": circle.longitude,
                        "radius": min(MAX_RADIUS_MILES, circle.radius if circle.radius is not None else 8.5),
                        "listingStatus": "For_Rent",
                        "sortOrder": "Newest",
                        "page": page,
                        "pageSize": page_size,
                    }
                    if hd_home_types:
                        params["homeType"] = hd_home_types
                    url = f"{HOUSEDATA_BASE_URL}/search/coordinates?{urllib.parse.urlencode(params)}"
                    method, body = "GET", None
                elif self.site:
                    params = {
                        "source": self.site,
                        "location": self._circle_location_string(circle),
                        "status": "FOR_RENT",
                        "page": page,
                        "pageSize": page_size,
                    }
                    url = f"{HOUSEDATA_BASE_URL}/v1/search?{urllib.parse.urlencode(params)}"
                    method, body = "GET", None
                else:
                    url = f"{HOUSEDATA_BASE_URL}/search"
                    method = "POST"
                    body = {
                        "location": self._circle_location_string(circle),
                        "status": "forRent",
                        "page": page,
                        "pageSize": page_size,
                    }

                try:
                    payload = self.fetcher(method, url, headers, body)
                    run_requests += 1
                except HouseDataQuotaError as exc:
                    partial = True
                    error_msg = str(exc)
                    break
                except Exception as exc:
                    partial = True
                    error_msg = str(exc)
                    break

                rows, has_more = _extract_search_rows(payload)
                if not rows:
                    break

                for raw_item in rows:
                    rec = parse_housedata_item(raw_item, source_name=self.source_name)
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

                if has_more is False or len(rows) < page_size or page * page_size >= MAX_ZILLOW_RESULTS:
                    break
                page += 1

            if partial:
                break

        if self.enrich_facts and not partial and records:
            run_requests, enrich_partial, enrich_err = self._enrich_missing_facts(
                records,
                headers,
                monthly_used,
                run_requests,
            )
            if enrich_partial:
                # Listing search itself completed; keep error_msg as warning without dropping records.
                error_msg = enrich_err

        return FetchResult(
            records=records,
            api_requests_used=run_requests,
            partial=partial,
            error_message=error_msg,
            params=query_meta,
        )
