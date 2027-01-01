"""Abstract data source adapter interface and normalized ListingRecord dataclass."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any


@dataclass
class ListingRecord:
    """Normalized rental listing record produced by any source adapter."""

    source: str
    source_listing_id: str | None
    address_line1: str
    address_line2: str | None = None
    formatted_address: str | None = None
    city: str | None = None
    state: str | None = "CA"
    zip_code: str | None = None
    county: str | None = None
    neighborhood: str | None = None
    latitude: float | None = None
    longitude: float | None = None
    property_type: str | None = None
    bedrooms: float | None = None
    bathrooms: float | None = None
    square_footage: int | None = None
    lot_size: int | None = None
    year_built: int | None = None
    hoa_fee: float | None = None
    status: str = "active"  # 'active' or 'closed'
    price: float | None = None
    listed_date: str | None = None  # YYYY-MM-DD
    removed_date: str | None = None  # YYYY-MM-DD
    last_seen_date: str | None = None  # YYYY-MM-DD
    days_on_market: int | None = None
    listing_type: str | None = None
    url: str | None = None
    agent_name: str | None = None
    office_name: str | None = None
    mls_name: str | None = None
    mls_number: str | None = None
    raw_payload: dict[str, Any] = field(default_factory=dict)


@dataclass
class FetchResult:
    """Result returned by a source adapter fetch call."""

    records: list[ListingRecord]
    api_requests_used: int = 0
    partial: bool = False
    error_message: str | None = None
    params: dict[str, Any] = field(default_factory=dict)


class SourceAdapter(ABC):
    """Base interface for pluggable rental listing sources."""

    source_name: str

    @abstractmethod
    def fetch(self) -> FetchResult:
        """Fetch rental listings and return normalized records plus request metadata."""
