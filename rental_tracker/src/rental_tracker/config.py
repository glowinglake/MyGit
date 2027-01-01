"""Configuration loading and SF Bay Area pull presets."""

from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

DEFAULT_DB_PATH = "./data/rental_tracker.db"
DEFAULT_SOURCE = "housedata"
DEFAULT_FALLBACK_SOURCE = "homeharvest"
DEFAULT_PRESET = "peninsula-south-bay"
DEFAULT_PROPERTY_TYPE = "Single Family|Townhouse"
DEFAULT_HOUSEDATA_MONTHLY_CAP = 950
DEFAULT_RENTCAST_MONTHLY_CAP = 45
DEFAULT_OFF_MARKET_GRACE_RUNS = 2
DEFAULT_RELIST_GAP_DAYS = 30


@dataclass(frozen=True)
class PullCircle:
    """One circular or named query region."""

    label: str
    latitude: float | None = None
    longitude: float | None = None
    radius: float | None = None
    city: str | None = None
    state: str | None = None
    zip_code: str | None = None
    location: str | None = None


@dataclass(frozen=True)
class PullPreset:
    """Named preset covering one or more query areas with shared filters."""

    name: str
    description: str
    scope: str
    circles: tuple[PullCircle, ...]
    property_type: str = DEFAULT_PROPERTY_TYPE
    allowed_subregions: tuple[str, ...] = ()


# HouseData enforces radius <= 10 miles per /search/coordinates query.
# Four overlapping 8.5–9.5 mi circles cover Peninsula + South Bay cleanly;
# overlapping listings are deduplicated in memory before off-market reconciliation.
_HD_NORTH_PENINSULA = PullCircle(
    label="north-peninsula",
    latitude=37.555,
    longitude=-122.320,
    radius=8.5,
)
_HD_MID_PENINSULA = PullCircle(
    label="mid-peninsula",
    latitude=37.445,
    longitude=-122.175,
    radius=8.5,
)
_HD_WEST_SOUTH_BAY = PullCircle(
    label="west-south-bay",
    latitude=37.345,
    longitude=-122.035,
    radius=8.5,
)
_HD_SAN_JOSE_SOUTH = PullCircle(
    label="san-jose-south",
    latitude=37.295,
    longitude=-121.915,
    radius=9.5,
)

HOUSEDATA_PRESETS: dict[str, PullPreset] = {
    "peninsula-south-bay": PullPreset(
        name="peninsula-south-bay",
        description="Peninsula & South Bay combined — 4 overlapping <=9.5mi circles (SFH & Townhouse)",
        scope="peninsula-south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            _HD_NORTH_PENINSULA,
            _HD_MID_PENINSULA,
            _HD_WEST_SOUTH_BAY,
            _HD_SAN_JOSE_SOUTH,
        ),
        allowed_subregions=("Peninsula", "South Bay"),
    ),
    "peninsula": PullPreset(
        name="peninsula",
        description="San Mateo County / Peninsula — 2 overlapping 8.5mi circles (SFH & Townhouse)",
        scope="peninsula:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(_HD_NORTH_PENINSULA, _HD_MID_PENINSULA),
        allowed_subregions=("Peninsula",),
    ),
    "south-bay": PullPreset(
        name="south-bay",
        description="Santa Clara County / South Bay — 2 overlapping <=9.5mi circles (SFH & Townhouse)",
        scope="south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(_HD_WEST_SOUTH_BAY, _HD_SAN_JOSE_SOUTH),
        allowed_subregions=("South Bay",),
    ),
    "sf": PullPreset(
        name="sf",
        description="San Francisco city (SFH & Townhouse)",
        scope="sf:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="sf", city="San Francisco", state="CA"),),
    ),
    "east-bay": PullPreset(
        name="east-bay",
        description="Inner East Bay — 9.5mi circle (SFH & Townhouse)",
        scope="east-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="east-bay", latitude=37.80, longitude=-122.24, radius=9.5),),
    ),
    "north-bay": PullPreset(
        name="north-bay",
        description="Marin / North Bay — 9.5mi circle (SFH & Townhouse)",
        scope="north-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="north-bay", latitude=37.97, longitude=-122.53, radius=9.5),),
    ),
}

# RentCast presets (supports larger radii up to ~14mi in fewer calls).
BAY_AREA_PRESETS: dict[str, PullPreset] = {
    "peninsula-south-bay": PullPreset(
        name="peninsula-south-bay",
        description="Peninsula & South Bay combined (SFH & Townhouse)",
        scope="peninsula-south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="peninsula",
                latitude=37.50,
                longitude=-122.25,
                radius=13,
            ),
            PullCircle(
                label="south-bay",
                latitude=37.33,
                longitude=-121.95,
                radius=14,
            ),
        ),
    ),
    "peninsula": PullPreset(
        name="peninsula",
        description="San Mateo County / Peninsula (SFH & Townhouse)",
        scope="peninsula:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="peninsula",
                latitude=37.50,
                longitude=-122.25,
                radius=13,
            ),
        ),
    ),
    "south-bay": PullPreset(
        name="south-bay",
        description="Santa Clara County / South Bay (SFH & Townhouse)",
        scope="south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="south-bay",
                latitude=37.33,
                longitude=-121.95,
                radius=14,
            ),
        ),
    ),
    "sf": PullPreset(
        name="sf",
        description="San Francisco city (SFH & Townhouse)",
        scope="sf:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="sf",
                city="San Francisco",
                state="CA",
            ),
        ),
    ),
    "east-bay": PullPreset(
        name="east-bay",
        description="Inner East Bay (SFH & Townhouse)",
        scope="east-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="east-bay",
                latitude=37.78,
                longitude=-122.18,
                radius=14,
            ),
        ),
    ),
    "north-bay": PullPreset(
        name="north-bay",
        description="Marin / North Bay (SFH & Townhouse)",
        scope="north-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(
                label="north-bay",
                latitude=38.01,
                longitude=-122.53,
                radius=14,
            ),
        ),
    ),
}


# HomeHarvest (Realtor.com fallback) accepts named city/county/ZIP locations rather than lat/lon circles.
HOMEHARVEST_PRESETS: dict[str, PullPreset] = {
    "peninsula-south-bay": PullPreset(
        name="peninsula-south-bay",
        description="Peninsula & South Bay — San Mateo & Santa Clara counties (SFH & Townhouse)",
        scope="peninsula-south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(label="san-mateo-county", location="San Mateo County, CA"),
            PullCircle(label="santa-clara-county", location="Santa Clara County, CA"),
        ),
        allowed_subregions=("Peninsula", "South Bay"),
    ),
    "peninsula": PullPreset(
        name="peninsula",
        description="San Mateo County + Palo Alto / Peninsula (SFH & Townhouse)",
        scope="peninsula:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(label="san-mateo-county", location="San Mateo County, CA"),
            PullCircle(label="palo-alto", location="Palo Alto, CA"),
        ),
        allowed_subregions=("Peninsula",),
    ),
    "south-bay": PullPreset(
        name="south-bay",
        description="Santa Clara County / South Bay (SFH & Townhouse)",
        scope="south-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="santa-clara-county", location="Santa Clara County, CA"),),
        allowed_subregions=("South Bay",),
    ),
    "sf": PullPreset(
        name="sf",
        description="San Francisco city (SFH & Townhouse)",
        scope="sf:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="sf", location="San Francisco, CA"),),
        allowed_subregions=("San Francisco",),
    ),
    "east-bay": PullPreset(
        name="east-bay",
        description="Alameda & Contra Costa counties / East Bay (SFH & Townhouse)",
        scope="east-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(
            PullCircle(label="alameda-county", location="Alameda County, CA"),
            PullCircle(label="contra-costa-county", location="Contra Costa County, CA"),
        ),
        allowed_subregions=("East Bay",),
    ),
    "north-bay": PullPreset(
        name="north-bay",
        description="Marin County / North Bay (SFH & Townhouse)",
        scope="north-bay:SFH+TH",
        property_type=DEFAULT_PROPERTY_TYPE,
        circles=(PullCircle(label="marin-county", location="Marin County, CA"),),
        allowed_subregions=("North Bay",),
    ),
}


@dataclass
class EmailConfig:
    """Optional SMTP email notification settings for pull summaries."""

    enabled: bool | None = None
    smtp_host: str | None = None
    smtp_port: int = 587
    use_ssl: bool = False
    smtp_username: str | None = None
    smtp_password: str | None = None
    from_address: str | None = None
    to_addresses: tuple[str, ...] = ()
    subject_prefix: str = "[BayRent]"
    timeout_seconds: int = 20

    @property
    def resolved_from(self) -> str | None:
        return self.from_address or self.smtp_username

    def missing_fields(self) -> list[str]:
        missing: list[str] = []
        if not self.smtp_host:
            missing.append("smtp_host")
        if not self.to_addresses:
            missing.append("to_addresses")
        if not self.resolved_from:
            missing.append("from_address (or smtp_username)")
        if self.smtp_username and not self.smtp_password:
            missing.append("smtp_password")
        return missing

    @property
    def is_configured(self) -> bool:
        return len(self.missing_fields()) == 0

    @property
    def should_send(self) -> bool:
        if self.enabled is False:
            return False
        if self.enabled is True:
            return True
        return self.is_configured


@dataclass
class AppConfig:
    """Resolved runtime configuration."""

    db_path: str = DEFAULT_DB_PATH
    default_source: str = DEFAULT_SOURCE
    fallback_source: str | None = DEFAULT_FALLBACK_SOURCE
    default_preset: str = DEFAULT_PRESET
    default_property_type: str = DEFAULT_PROPERTY_TYPE
    housedata_api_key: str | None = None
    housedata_monthly_cap: int = DEFAULT_HOUSEDATA_MONTHLY_CAP
    rentcast_api_key: str | None = None
    rentcast_monthly_cap: int = DEFAULT_RENTCAST_MONTHLY_CAP
    off_market_grace_runs: int = DEFAULT_OFF_MARKET_GRACE_RUNS
    relist_gap_days: int = DEFAULT_RELIST_GAP_DAYS
    email: EmailConfig = field(default_factory=EmailConfig)
    extra: dict[str, Any] = field(default_factory=dict)


def _normalize_fallback_source(raw: Any) -> str | None:
    if raw is None or raw is False:
        return None
    val = str(raw).strip().lower()
    if val in {"", "none", "off", "false"}:
        return None
    return val


def _parse_optional_bool(raw: Any) -> bool | None:
    if raw is None:
        return None
    if isinstance(raw, bool):
        return raw
    val = str(raw).strip().lower()
    if val in {"", "auto", "none"}:
        return None
    if val in {"1", "true", "yes", "on"}:
        return True
    if val in {"0", "false", "no", "off"}:
        return False
    raise ValueError(f"Invalid boolean value: {raw!r}")


def _parse_email_addresses(raw: Any) -> tuple[str, ...]:
    if raw is None:
        return ()
    if isinstance(raw, (list, tuple)):
        return tuple(str(x).strip() for x in raw if str(x).strip())
    return tuple(part.strip() for part in str(raw).split(",") if part.strip())


def _clean_optional_str(raw: Any) -> str | None:
    if raw is None:
        return None
    val = str(raw).strip()
    return val or None


def load_config(
    config_path: str | Path | None = None,
    db_override: str | None = None,
) -> AppConfig:
    """Load configuration from TOML file (if present) and apply env/CLI overrides."""
    data: dict[str, Any] = {}
    candidates: list[Path] = []
    if config_path is not None:
        candidates.append(Path(config_path))
    else:
        candidates.append(Path("config.toml"))

    for path in candidates:
        if path.is_file():
            with path.open("rb") as fh:
                parsed = tomllib.load(fh)
            if isinstance(parsed, dict):
                data.update(parsed)
            break

    env_db = os.environ.get("RENTAL_TRACKER_DB")
    env_fallback = os.environ.get("RENTAL_TRACKER_FALLBACK_SOURCE")
    env_hd_key = os.environ.get("HOUSEDATA_API_KEY")
    env_hd_cap = os.environ.get("HOUSEDATA_MONTHLY_CAP")
    env_rc_key = os.environ.get("RENTCAST_API_KEY")
    env_rc_cap = os.environ.get("RENTCAST_MONTHLY_CAP")

    hd_cap = int(data.get("housedata_monthly_cap", DEFAULT_HOUSEDATA_MONTHLY_CAP))
    if env_hd_cap:
        hd_cap = int(env_hd_cap)

    rc_cap = int(data.get("rentcast_monthly_cap", DEFAULT_RENTCAST_MONTHLY_CAP))
    if env_rc_cap:
        rc_cap = int(env_rc_cap)

    db_path = db_override or env_db or str(data.get("db_path", DEFAULT_DB_PATH))
    hd_key = env_hd_key or data.get("housedata_api_key") or None
    rc_key = env_rc_key or data.get("rentcast_api_key") or None
    raw_fallback = env_fallback if env_fallback is not None else data.get("fallback_source", DEFAULT_FALLBACK_SOURCE)
    fallback_source = _normalize_fallback_source(raw_fallback)

    raw_email = data.get("email")
    email_data = raw_email if isinstance(raw_email, dict) else {}

    env_email_enabled = os.environ.get("RENTAL_TRACKER_EMAIL_ENABLED")
    env_smtp_host = os.environ.get("RENTAL_TRACKER_SMTP_HOST")
    env_smtp_port = os.environ.get("RENTAL_TRACKER_SMTP_PORT")
    env_smtp_ssl = os.environ.get("RENTAL_TRACKER_SMTP_SSL")
    env_smtp_user = os.environ.get("RENTAL_TRACKER_SMTP_USERNAME")
    env_smtp_pass = os.environ.get("RENTAL_TRACKER_SMTP_PASSWORD")
    env_email_from = os.environ.get("RENTAL_TRACKER_EMAIL_FROM")
    env_email_to = os.environ.get("RENTAL_TRACKER_EMAIL_TO")
    env_email_prefix = os.environ.get("RENTAL_TRACKER_EMAIL_SUBJECT_PREFIX")
    env_email_timeout = os.environ.get("RENTAL_TRACKER_EMAIL_TIMEOUT")

    email_enabled = _parse_optional_bool(
        env_email_enabled if env_email_enabled is not None else email_data.get("enabled")
    )
    smtp_host = _clean_optional_str(
        env_smtp_host if env_smtp_host is not None else email_data.get("smtp_host")
    )
    smtp_port = int(env_smtp_port if env_smtp_port else email_data.get("smtp_port", 587))
    use_ssl_parsed = _parse_optional_bool(
        env_smtp_ssl if env_smtp_ssl is not None else email_data.get("use_ssl")
    )
    smtp_username = _clean_optional_str(
        env_smtp_user if env_smtp_user is not None else email_data.get("smtp_username")
    )
    smtp_password = _clean_optional_str(
        env_smtp_pass if env_smtp_pass is not None else email_data.get("smtp_password")
    )
    from_address = _clean_optional_str(
        env_email_from if env_email_from is not None else email_data.get("from_address")
    )
    to_addresses = _parse_email_addresses(
        env_email_to if env_email_to is not None else email_data.get("to_addresses")
    )
    subject_prefix = _clean_optional_str(
        env_email_prefix if env_email_prefix is not None else email_data.get("subject_prefix")
    ) or "[BayRent]"
    timeout_seconds = max(
        1,
        int(env_email_timeout if env_email_timeout else email_data.get("timeout_seconds", 20)),
    )

    email_cfg = EmailConfig(
        enabled=email_enabled,
        smtp_host=smtp_host,
        smtp_port=smtp_port,
        use_ssl=bool(use_ssl_parsed),
        smtp_username=smtp_username,
        smtp_password=smtp_password,
        from_address=from_address,
        to_addresses=to_addresses,
        subject_prefix=subject_prefix,
        timeout_seconds=timeout_seconds,
    )

    known_keys = {
        "db_path",
        "default_source",
        "fallback_source",
        "default_preset",
        "default_property_type",
        "housedata_api_key",
        "housedata_monthly_cap",
        "rentcast_api_key",
        "rentcast_monthly_cap",
        "off_market_grace_runs",
        "relist_gap_days",
        "email",
    }
    extra = {k: v for k, v in data.items() if k not in known_keys}

    return AppConfig(
        db_path=db_path,
        default_source=str(data.get("default_source", DEFAULT_SOURCE)),
        fallback_source=fallback_source,
        default_preset=str(data.get("default_preset", DEFAULT_PRESET)),
        default_property_type=str(data.get("default_property_type", DEFAULT_PROPERTY_TYPE)),
        housedata_api_key=hd_key,
        housedata_monthly_cap=max(0, hd_cap),
        rentcast_api_key=rc_key,
        rentcast_monthly_cap=max(0, rc_cap),
        off_market_grace_runs=max(1, int(data.get("off_market_grace_runs", DEFAULT_OFF_MARKET_GRACE_RUNS))),
        relist_gap_days=max(1, int(data.get("relist_gap_days", DEFAULT_RELIST_GAP_DAYS))),
        email=email_cfg,
        extra=extra,
    )
