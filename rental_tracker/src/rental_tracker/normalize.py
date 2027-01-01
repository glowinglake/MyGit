"""Address normalization, property type mapping, Bay Area subregion classification, and hashing."""

from __future__ import annotations

import hashlib
import json
import re
from typing import Any

# USPS directional normalization
_DIRECTIONALS = {
    "NORTH": "N",
    "SOUTH": "S",
    "EAST": "E",
    "WEST": "W",
    "NORTHEAST": "NE",
    "NORTHWEST": "NW",
    "SOUTHEAST": "SE",
    "SOUTHWEST": "SW",
}

# Common USPS street suffix normalization
_SUFFIXES = {
    "AVENUE": "AVE",
    "AV": "AVE",
    "BOULEVARD": "BLVD",
    "CIRCLE": "CIR",
    "COURT": "CT",
    "COVE": "CV",
    "DRIVE": "DR",
    "EXPRESSWAY": "EXPY",
    "HEIGHTS": "HTS",
    "HIGHWAY": "HWY",
    "LANE": "LN",
    "LOOP": "LOOP",
    "PARKWAY": "PKWY",
    "PLACE": "PL",
    "PLAZA": "PLZ",
    "POINT": "PT",
    "ROAD": "RD",
    "SQUARE": "SQ",
    "STREET": "ST",
    "TERRACE": "TER",
    "TRAIL": "TRL",
    "WAY": "WAY",
}

_UNIT_DESIGNATORS = {
    "APARTMENT": "UNIT",
    "APT": "UNIT",
    "UNIT": "UNIT",
    "SUITE": "STE",
    "STE": "STE",
    "SPACE": "SPC",
    "SPC": "SPC",
    "BLDG": "BLDG",
    "BUILDING": "BLDG",
    "FL": "FL",
    "FLOOR": "FL",
    "RM": "RM",
    "ROOM": "RM",
    "#": "UNIT",
}

_TRAILING_UNIT_RE = re.compile(
    r"(?:,?\s+(?:APARTMENT|APT\.?|UNIT|SUITE|STE\.?|SPACE|SPC\.?|BLDG\.?|BUILDING|FL\.?|FLOOR|RM\.?|ROOM)\s*#?\s*([A-Z0-9-]+)"
    r"|,\s*#\s*([A-Z0-9-]+)"
    r"|\s+#\s*([A-Z0-9-]+))$",
    re.IGNORECASE,
)

_LEADING_UNIT_PREFIX_RE = re.compile(
    r"^(?:APARTMENT|APT\.?|UNIT|SUITE|STE\.?|SPACE|SPC\.?|BLDG\.?|BUILDING|FL\.?|FLOOR|RM\.?|ROOM|#)\s*#?\s*",
    re.IGNORECASE,
)

_NON_ALNUM_SPACE_RE = re.compile(r"[^A-Z0-9\s]+")
_MULTI_SPACE_RE = re.compile(r"\s+")

_PROPERTY_TYPE_MAP = {
    "single family": "Single Family",
    "single family residential": "Single Family",
    "single-family": "Single Family",
    "sfr": "Single Family",
    "sfh": "Single Family",
    "house": "Single Family",
    "detached": "Single Family",
    "townhouse": "Townhouse",
    "townhome": "Townhouse",
    "town home": "Townhouse",
    "town house": "Townhouse",
    "rowhouse": "Townhouse",
    "condo": "Condo",
    "condominium": "Condo",
    "co-op": "Condo",
    "coop": "Condo",
    "multi-family": "Multi-Family",
    "multifamily": "Multi-Family",
    "multi family": "Multi-Family",
    "duplex": "Multi-Family",
    "triplex": "Multi-Family",
    "fourplex": "Multi-Family",
    "quadruplex": "Multi-Family",
    "apartment": "Apartment",
    "apt": "Apartment",
    "manufactured": "Manufactured",
    "mobile": "Manufactured",
    "mobile home": "Manufactured",
}

_PENINSULA_CITIES = {
    "daly city",
    "colma",
    "south san francisco",
    "san bruno",
    "millbrae",
    "burlingame",
    "hillsborough",
    "san mateo",
    "foster city",
    "belmont",
    "san carlos",
    "redwood city",
    "redwood shores",
    "woodside",
    "portola valley",
    "atherton",
    "menlo park",
    "east palo alto",
    "palo alto",
    "stanford",
    "brisbane",
    "pacifica",
    "half moon bay",
    "el granada",
    "moss beach",
    "montara",
    "pescadero",
    "emerald hills",
    "ladera",
}

_SOUTH_BAY_CITIES = {
    "mountain view",
    "los altos",
    "los altos hills",
    "sunnyvale",
    "santa clara",
    "cupertino",
    "saratoga",
    "los gatos",
    "monte sereno",
    "campbell",
    "san jose",
    "milpitas",
    "morgan hill",
    "gilroy",
    "alviso",
    "san martin",
    "cambrian",
    "willow glen",
}

_SF_CITIES = {"san francisco"}

_EAST_BAY_CITIES = {
    "oakland",
    "berkeley",
    "alameda",
    "emeryville",
    "piedmont",
    "albany",
    "el cerrito",
    "richmond",
    "san leandro",
    "hayward",
    "fremont",
    "newark",
    "union city",
    "castro valley",
    "san lorenzo",
    "walnut creek",
    "concord",
    "pleasant hill",
    "lafayette",
    "orinda",
    "moraga",
    "danville",
    "san ramon",
    "dublin",
    "pleasanton",
    "livermore",
}

_NORTH_BAY_CITIES = {
    "sausalito",
    "mill valley",
    "tiburon",
    "belvedere",
    "corte madera",
    "larkspur",
    "san anselmo",
    "fairfax",
    "ross",
    "san rafael",
    "novato",
    "petaluma",
    "santa rosa",
    "napa",
    "vallejo",
    "benicia",
}

_PENINSULA_ZIP_PREFIXES = ("940", "943", "944")
_SOUTH_BAY_ZIP_PREFIXES = ("950", "951")
_SF_ZIP_PREFIXES = ("941",)
_EAST_BAY_ZIP_PREFIXES = ("945", "946", "947", "948")
_NORTH_BAY_ZIP_PREFIXES = ("949",)


def _clean_text(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


def normalize_zip(zip_code: Any) -> str:
    raw = _clean_text(zip_code)
    match = re.search(r"(\d{5})", raw)
    return match.group(1) if match else raw.upper()


def _normalize_street_tokens(street: str) -> str:
    upper = _NON_ALNUM_SPACE_RE.sub(" ", street.upper())
    tokens = _MULTI_SPACE_RE.sub(" ", upper).strip().split()
    if not tokens:
        return ""

    out: list[str] = []
    n = len(tokens)
    for idx, tok in enumerate(tokens):
        # Leading/trailing directional (not index 0 when house number is first, so usually index 1 or last)
        if tok in _DIRECTIONALS and (idx == 1 or idx == n - 1 or (idx == 0 and not tokens[0].isdigit())):
            out.append(_DIRECTIONALS[tok])
        elif idx == n - 1 and tok in _SUFFIXES:
            out.append(_SUFFIXES[tok])
        elif idx == n - 2 and tokens[-1] in _DIRECTIONALS and tok in _SUFFIXES:
            out.append(_SUFFIXES[tok])
        else:
            out.append(tok)
    return " ".join(out)


def _normalize_unit(unit: str) -> str:
    raw = _clean_text(unit).upper()
    if not raw:
        return ""
    raw = _LEADING_UNIT_PREFIX_RE.sub("", raw)
    raw = _NON_ALNUM_SPACE_RE.sub("", raw)
    if not raw:
        return ""
    return f"UNIT {raw}"


def extract_and_normalize_address(
    line1: str | None,
    line2: str | None = None,
) -> tuple[str, str]:
    """Return (normalized_line1, normalized_unit) preserving unit identifiers."""
    street = _clean_text(line1)
    unit = _clean_text(line2)

    if street and not unit:
        # Handle trailing unit markers inside address_line1 (e.g., "123 Main St #4B" or "123 Main St Apt 2")
        match = _TRAILING_UNIT_RE.search(street)
        if match:
            extracted = next((g for g in match.groups() if g), "")
            if extracted:
                unit = extracted
                street = street[: match.start()].rstrip(" ,")

    norm_line1 = _normalize_street_tokens(street)
    norm_unit = _normalize_unit(unit)
    return norm_line1, norm_unit


def build_canonical_address_key(
    line1: str | None,
    line2: str | None = None,
    city: str | None = None,
    state: str | None = None,
    zip_code: str | None = None,
) -> str:
    """Build deterministic deduplication key preserving unit number."""
    norm_line1, norm_unit = extract_and_normalize_address(line1, line2)
    norm_city = _MULTI_SPACE_RE.sub(" ", _NON_ALNUM_SPACE_RE.sub(" ", _clean_text(city).upper())).strip()
    norm_state = _clean_text(state).upper()[:2]
    norm_zip = normalize_zip(zip_code)

    parts = [norm_line1]
    if norm_unit:
        parts.append(norm_unit)
    if norm_city:
        parts.append(norm_city)
    if norm_state:
        parts.append(norm_state)
    if norm_zip:
        parts.append(norm_zip)
    return "|".join(p for p in parts if p)


def format_display_address(
    line1: str | None,
    line2: str | None,
    city: str | None,
    state: str | None,
    zip_code: str | None,
    fallback: str | None = None,
) -> str:
    """Build human-readable full address string."""
    if fallback and _clean_text(fallback):
        return _clean_text(fallback)
    street = _clean_text(line1)
    unit = _clean_text(line2)
    if unit and unit.upper() not in street.upper():
        if not _LEADING_UNIT_PREFIX_RE.match(unit):
            street = f"{street} #{unit}"
        else:
            street = f"{street} {unit}"
    locality_parts = [p for p in (_clean_text(city), _clean_text(state).upper()) if p]
    locality = ", ".join(locality_parts)
    nz = normalize_zip(zip_code)
    if nz:
        locality = f"{locality} {nz}".strip()
    return ", ".join(p for p in (street, locality) if p)


def normalize_property_type(raw: Any) -> str:
    """Map raw property type strings into consistent categories."""
    text = _clean_text(raw).lower()
    if not text:
        return "Other"
    if text in _PROPERTY_TYPE_MAP:
        return _PROPERTY_TYPE_MAP[text]
    if "single" in text or "sfr" in text or "sfh" in text or "detached" in text:
        return "Single Family"
    if "town" in text or "row" in text:
        return "Townhouse"
    if "condo" in text or "co-op" in text or "coop" in text:
        return "Condo"
    if "duplex" in text or "triplex" in text or "fourplex" in text or "multi" in text:
        return "Multi-Family"
    if "apart" in text:
        return "Apartment"
    if "manufact" in text or "mobile" in text:
        return "Manufactured"
    return raw.strip().title() if isinstance(raw, str) else "Other"


def classify_bay_area_subregion(
    city: str | None,
    county: str | None = None,
    zip_code: str | None = None,
) -> str:
    """Classify an address into SF Bay Area subregions with Peninsula/South Bay precision."""
    c = _clean_text(city).lower()
    cnty = _clean_text(county).lower().replace(" county", "")
    nz = normalize_zip(zip_code)

    if c in _PENINSULA_CITIES:
        return "Peninsula"
    if c in _SOUTH_BAY_CITIES:
        return "South Bay"
    if c in _SF_CITIES:
        return "San Francisco"
    if c in _EAST_BAY_CITIES:
        return "East Bay"
    if c in _NORTH_BAY_CITIES:
        return "North Bay"

    # County fallback
    if cnty == "san mateo":
        return "Peninsula"
    if cnty == "santa clara":
        return "South Bay"
    if cnty == "san francisco":
        return "San Francisco"
    if cnty in {"alameda", "contra costa"}:
        return "East Bay"
    if cnty in {"marin", "sonoma", "napa", "solano"}:
        return "North Bay"

    # ZIP prefix fallback (handle Palo Alto 943xx carefully as Peninsula)
    if nz:
        if nz.startswith(_SF_ZIP_PREFIXES):
            return "San Francisco"
        if nz.startswith(_PENINSULA_ZIP_PREFIXES):
            return "Peninsula"
        if nz.startswith(_SOUTH_BAY_ZIP_PREFIXES):
            return "South Bay"
        if nz.startswith(_EAST_BAY_ZIP_PREFIXES):
            return "East Bay"
        if nz.startswith(_NORTH_BAY_ZIP_PREFIXES):
            return "North Bay"

    return "Other"


def normalize_iso_date(value: Any) -> str | None:
    """Extract YYYY-MM-DD date string from ISO datetime or common date formats."""
    raw = _clean_text(value)
    if not raw:
        return None
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})", raw)
    if m:
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    m2 = re.match(r"^(\d{1,2})/(\d{1,2})/(\d{4})", raw)
    if m2:
        return f"{int(m2.group(3)):04d}-{int(m2.group(1)):02d}-{int(m2.group(2)):02d}"
    return None


def compute_payload_hash(payload: dict[str, Any]) -> str:
    """Compute canonical SHA-256 hash of a raw JSON payload for snapshot dedup."""
    serialized = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()
