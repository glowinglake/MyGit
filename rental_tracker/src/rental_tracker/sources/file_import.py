"""Generic CSV and JSON rental listing file importer with flexible column aliases."""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path
from typing import Any

from ..normalize import normalize_iso_date, normalize_property_type
from .base import ListingRecord

# Lower-cased header aliases mapped to canonical field names
_FIELD_ALIASES: dict[str, tuple[str, ...]] = {
    "source_listing_id": ("id", "listing_id", "mls_id", "mls#", "mls_number", "source_listing_id", "zpid", "property_id"),
    "formatted_address": ("formattedaddress", "formatted_address", "full_address"),
    "address_line1": ("addressline1", "address_line1", "address", "street", "street_address", "street address"),
    "address_line2": ("addressline2", "address_line2", "unit", "apt", "suite", "apartment"),
    "city": ("city", "municipality", "town"),
    "state": ("state", "state_code", "st"),
    "zip_code": ("zipcode", "zip_code", "zip", "postal_code", "postal"),
    "county": ("county",),
    "neighborhood": ("neighborhood", "location", "subdivision", "district"),
    "latitude": ("latitude", "lat"),
    "longitude": ("longitude", "lon", "lng", "long"),
    "property_type": ("propertytype", "property_type", "home_type", "type", "home type", "property type"),
    "bedrooms": ("bedrooms", "beds", "bed", "br"),
    "bathrooms": ("bathrooms", "baths", "bath", "ba"),
    "square_footage": ("squarefootage", "square_footage", "sqft", "sq_ft", "square feet", "living_area"),
    "lot_size": ("lotsize", "lot_size", "lot_sqft", "lot square feet", "lot area"),
    "year_built": ("yearbuilt", "year_built", "year built", "built"),
    "hoa_fee": ("hoa_fee", "hoa", "hoa/month", "hoa_monthly"),
    "status": ("status", "listing_status"),
    "price": ("price", "rent", "monthly_rent", "listed_rent", "asking_rent", "list_price"),
    "listed_date": ("listeddate", "listed_date", "list_date", "date_listed", "on_market_date"),
    "removed_date": ("removeddate", "removed_date", "closed_date", "leased_date", "off_market_date"),
    "last_seen_date": ("lastseendate", "last_seen_date", "observed_date", "snapshot_date"),
    "days_on_market": ("daysonmarket", "days_on_market", "dom", "days on market"),
    "listing_type": ("listingtype", "listing_type"),
    "url": ("url", "link", "listing_url"),
    "agent_name": ("agent_name", "agent", "listing_agent"),
    "office_name": ("office_name", "broker", "brokerage", "office", "listing_office"),
    "mls_name": ("mlsname", "mls_name"),
    "mls_number": ("mlsnumber", "mls_number", "mls#"),
}


def _to_float(val: Any) -> float | None:
    if val is None:
        return None
    if isinstance(val, dict) and "fee" in val:
        return _to_float(val.get("fee"))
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


def _lookup(row: dict[str, Any], canonical: str) -> Any:
    lower_map = {str(k).strip().lower(): v for k, v in row.items()}
    for alias in _FIELD_ALIASES[canonical]:
        if alias in lower_map and lower_map[alias] not in (None, ""):
            return lower_map[alias]
    return None


def _row_to_record(row: dict[str, Any], source: str) -> ListingRecord | None:
    line1_raw = _lookup(row, "address_line1")
    formatted = _lookup(row, "formatted_address")
    city = _lookup(row, "city")
    state = _lookup(row, "state") or "CA"
    zip_code = _lookup(row, "zip_code")

    line1 = str(line1_raw).strip() if line1_raw is not None else ""
    if not line1 and formatted:
        parts = [p.strip() for p in str(formatted).split(",")]
        line1 = parts[0]
        if not city and len(parts) >= 2:
            city = parts[1]
        if not zip_code and len(parts) >= 3:
            tokens = parts[2].split()
            if tokens:
                state = tokens[0]
            if len(tokens) >= 2:
                zip_code = tokens[1]

    if not line1:
        return None

    agent = _lookup(row, "agent_name")
    if isinstance(agent, dict):
        agent = agent.get("name")
    office = _lookup(row, "office_name")
    if isinstance(office, dict):
        office = office.get("name")

    raw_status = str(_lookup(row, "status") or "active").strip().lower()
    removed_date = normalize_iso_date(_lookup(row, "removed_date"))
    norm_status = (
        "closed"
        if (removed_date or raw_status in {"inactive", "closed", "leased", "rented", "off market", "off-market", "removed"})
        else "active"
    )

    return ListingRecord(
        source=source,
        source_listing_id=str(_lookup(row, "source_listing_id")).strip() if _lookup(row, "source_listing_id") is not None else None,
        address_line1=line1,
        address_line2=str(_lookup(row, "address_line2")).strip() if _lookup(row, "address_line2") is not None else None,
        formatted_address=str(formatted).strip() if formatted is not None else None,
        city=str(city).strip() if city is not None else None,
        state=str(state).strip().upper()[:2] if state is not None else "CA",
        zip_code=str(zip_code).strip() if zip_code is not None else None,
        county=str(_lookup(row, "county")).strip() if _lookup(row, "county") is not None else None,
        neighborhood=str(_lookup(row, "neighborhood")).strip() if _lookup(row, "neighborhood") is not None else None,
        latitude=_to_float(_lookup(row, "latitude")),
        longitude=_to_float(_lookup(row, "longitude")),
        property_type=str(_lookup(row, "property_type")).strip() if _lookup(row, "property_type") is not None else None,
        bedrooms=_to_float(_lookup(row, "bedrooms")),
        bathrooms=_to_float(_lookup(row, "bathrooms")),
        square_footage=_to_int(_lookup(row, "square_footage")),
        lot_size=_to_int(_lookup(row, "lot_size")),
        year_built=_to_int(_lookup(row, "year_built")),
        hoa_fee=_to_float(_lookup(row, "hoa_fee")),
        status=norm_status,
        price=_to_float(_lookup(row, "price")),
        listed_date=normalize_iso_date(_lookup(row, "listed_date")),
        removed_date=removed_date,
        last_seen_date=normalize_iso_date(_lookup(row, "last_seen_date")),
        days_on_market=_to_int(_lookup(row, "days_on_market")),
        listing_type=str(_lookup(row, "listing_type")).strip() if _lookup(row, "listing_type") is not None else None,
        url=str(_lookup(row, "url")).strip() if _lookup(row, "url") is not None else None,
        agent_name=str(agent).strip() if agent else None,
        office_name=str(office).strip() if office else None,
        mls_name=str(_lookup(row, "mls_name")).strip() if _lookup(row, "mls_name") is not None else None,
        mls_number=str(_lookup(row, "mls_number")).strip() if _lookup(row, "mls_number") is not None else None,
        raw_payload=dict(row),
    )


def _filter_property_types(records: list[ListingRecord], property_type_filter: str | None) -> list[ListingRecord]:
    if not property_type_filter:
        return records
    allowed = {normalize_property_type(tok) for tok in property_type_filter.split("|") if tok.strip()}
    if not allowed:
        return records
    return [r for r in records if normalize_property_type(r.property_type) in allowed]


def load_listings_from_csv(
    path_or_text: str | Path,
    source: str = "csv_import",
    property_type_filter: str | None = None,
) -> list[ListingRecord]:
    """Load rental listings from a CSV file path or raw CSV text."""
    if isinstance(path_or_text, Path) or (isinstance(path_or_text, str) and "\n" not in path_or_text and Path(path_or_text).is_file()):
        text = Path(path_or_text).read_text(encoding="utf-8-sig")
    else:
        text = str(path_or_text)

    reader = csv.DictReader(io.StringIO(text))
    records: list[ListingRecord] = []
    for row in reader:
        rec = _row_to_record(row, source=source)
        if rec is not None:
            records.append(rec)
    return _filter_property_types(records, property_type_filter)


def load_listings_from_json(
    path_or_text: str | Path,
    source: str = "json_import",
    property_type_filter: str | None = None,
) -> list[ListingRecord]:
    """Load rental listings from a JSON file path or raw JSON text."""
    if isinstance(path_or_text, Path) or (isinstance(path_or_text, str) and not path_or_text.lstrip().startswith(("[", "{")) and Path(path_or_text).is_file()):
        text = Path(path_or_text).read_text(encoding="utf-8-sig")
    else:
        text = str(path_or_text)

    parsed = json.loads(text)
    if isinstance(parsed, dict):
        for key in ("listings", "records", "results", "data", "items"):
            if isinstance(parsed.get(key), list):
                parsed = parsed[key]
                break
        else:
            parsed = [parsed]

    records: list[ListingRecord] = []
    for item in parsed:
        if isinstance(item, dict):
            rec = _row_to_record(item, source=source)
            if rec is not None:
                records.append(rec)
    return _filter_property_types(records, property_type_filter)
