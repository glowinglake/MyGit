"""Official RentCast API adapter with strict SQLite-backed monthly quota guard."""

from __future__ import annotations

import json
import sqlite3
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Callable

from ..config import DEFAULT_PROPERTY_TYPE, PullCircle
from ..db import get_monthly_api_usage
from ..normalize import build_canonical_address_key, normalize_iso_date
from .base import FetchResult, ListingRecord, SourceAdapter

RENTCAST_BASE_URL = "https://api.rentcast.io/v1/listings/rental/long-term"
MAX_LIMIT = 500

FetcherFn = Callable[[str, dict[str, str]], list[dict[str, Any]]]


class RentCastQuotaError(RuntimeError):
    """Raised when a RentCast request would exceed the configured monthly or run cap."""


def _default_fetcher(url: str, headers: dict[str, str]) -> list[dict[str, Any]]:
    req = urllib.request.Request(url, headers=headers, method="GET")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read().decode("utf-8")
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")[:500]
        raise RuntimeError(f"RentCast HTTP {exc.code}: {body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"RentCast connection error: {exc.reason}") from exc

    parsed = json.loads(raw)
    if isinstance(parsed, list):
        return parsed
    if isinstance(parsed, dict) and isinstance(parsed.get("listings"), list):
        return parsed["listings"]
    return []


def parse_rentcast_item(item: dict[str, Any]) -> ListingRecord | None:
    """Convert one raw RentCast rental listing JSON object into a ListingRecord."""
    line1 = (item.get("addressLine1") or "").strip()
    if not line1 and item.get("formattedAddress"):
        line1 = str(item["formattedAddress"]).split(",")[0].strip()
    if not line1:
        return None

    hoa_obj = item.get("hoa")
    hoa_fee = None
    if isinstance(hoa_obj, dict) and hoa_obj.get("fee") is not None:
        hoa_fee = float(hoa_obj["fee"])
    elif isinstance(hoa_obj, (int, float)):
        hoa_fee = float(hoa_obj)

    listing_agent = item.get("listingAgent") if isinstance(item.get("listingAgent"), dict) else {}
    listing_office = item.get("listingOffice") if isinstance(item.get("listingOffice"), dict) else {}

    def _to_float(val: Any) -> float | None:
        if val is None or val == "":
            return None
        try:
            return float(val)
        except (TypeError, ValueError):
            return None

    def _to_int(val: Any) -> int | None:
        if val is None or val == "":
            return None
        try:
            return int(round(float(val)))
        except (TypeError, ValueError):
            return None

    raw_status = str(item.get("status") or "Active").strip().lower()
    removed_date = normalize_iso_date(item.get("removedDate"))
    norm_status = "closed" if (raw_status != "active" or removed_date) else "active"

    return ListingRecord(
        source="rentcast",
        source_listing_id=str(item.get("id")) if item.get("id") is not None else None,
        address_line1=line1,
        address_line2=str(item["addressLine2"]).strip() if item.get("addressLine2") else None,
        formatted_address=str(item["formattedAddress"]).strip() if item.get("formattedAddress") else None,
        city=str(item["city"]).strip() if item.get("city") else None,
        state=str(item["state"]).strip().upper() if item.get("state") else "CA",
        zip_code=str(item["zipCode"]).strip() if item.get("zipCode") else None,
        county=str(item["county"]).strip() if item.get("county") else None,
        neighborhood=str(item["neighborhood"]).strip() if item.get("neighborhood") else None,
        latitude=_to_float(item.get("latitude")),
        longitude=_to_float(item.get("longitude")),
        property_type=str(item["propertyType"]).strip() if item.get("propertyType") else None,
        bedrooms=_to_float(item.get("bedrooms")),
        bathrooms=_to_float(item.get("bathrooms")),
        square_footage=_to_int(item.get("squareFootage")),
        lot_size=_to_int(item.get("lotSize")),
        year_built=_to_int(item.get("yearBuilt")),
        hoa_fee=hoa_fee,
        status=norm_status,
        price=_to_float(item.get("price")),
        listed_date=normalize_iso_date(item.get("listedDate")),
        removed_date=removed_date,
        last_seen_date=normalize_iso_date(item.get("lastSeenDate")),
        days_on_market=_to_int(item.get("daysOnMarket")),
        listing_type=str(item["listingType"]).strip() if item.get("listingType") else None,
        url=str(item["url"]).strip() if item.get("url") else None,
        agent_name=str(listing_agent["name"]).strip() if listing_agent.get("name") else None,
        office_name=str(listing_office["name"]).strip() if listing_office.get("name") else None,
        mls_name=str(item["mlsName"]).strip() if item.get("mlsName") else None,
        mls_number=str(item["mlsNumber"]).strip() if item.get("mlsNumber") else None,
        raw_payload=item,
    )


class RentCastAdapter(SourceAdapter):
    """Fetch paginated SF Bay Area rental listings from RentCast within a hard quota cap."""

    source_name = "rentcast"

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
        status: str | None = "Active",
        bedrooms: str | None = None,
        bathrooms: str | None = None,
        square_footage: str | None = None,
        lot_size: str | None = None,
        price: str | None = None,
        days_old: str | None = None,
        limit: int = MAX_LIMIT,
        max_requests: int = 10,
        monthly_cap: int = 45,
        fetcher: FetcherFn | None = None,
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
        self.status = status
        self.bedrooms = bedrooms
        self.bathrooms = bathrooms
        self.square_footage = square_footage
        self.lot_size = lot_size
        self.price = price
        self.days_old = days_old
        self.limit = max(1, min(MAX_LIMIT, int(limit)))
        self.max_requests = max(1, int(max_requests))
        self.monthly_cap = max(0, int(monthly_cap))
        self.fetcher = fetcher or _default_fetcher

    def _build_params(self, circle: PullCircle, offset: int) -> dict[str, Any]:
        params: dict[str, Any] = {
            "limit": self.limit,
            "offset": offset,
        }
        if circle.zip_code:
            params["zipCode"] = circle.zip_code
        elif circle.latitude is not None and circle.longitude is not None:
            params["latitude"] = circle.latitude
            params["longitude"] = circle.longitude
            params["radius"] = circle.radius if circle.radius is not None else 12
        else:
            if circle.city:
                params["city"] = circle.city
            if circle.state:
                params["state"] = circle.state

        if self.property_type:
            params["propertyType"] = self.property_type
        if self.status:
            params["status"] = self.status
        if self.bedrooms:
            params["bedrooms"] = self.bedrooms
        if self.bathrooms:
            params["bathrooms"] = self.bathrooms
        if self.square_footage:
            params["squareFootage"] = self.square_footage
        if self.lot_size:
            params["lotSize"] = self.lot_size
        if self.price:
            params["price"] = self.price
        if self.days_old:
            params["daysOld"] = self.days_old
        return params

    def fetch(self) -> FetchResult:
        monthly_used = get_monthly_api_usage(self.conn, source=self.source_name)
        headers = {
            "Accept": "application/json",
            "X-Api-Key": self.api_key,
        }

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
                    "radius": c.radius,
                }
                for c in self.circles
            ],
            "propertyType": self.property_type,
            "status": self.status,
            "daysOld": self.days_old,
            "limit": self.limit,
            "maxRequests": self.max_requests,
            "monthlyCap": self.monthly_cap,
            "monthlyUsedBefore": monthly_used,
        }

        for circle in self.circles:
            offset = 0
            while True:
                if monthly_used + run_requests >= self.monthly_cap:
                    partial = True
                    error_msg = (
                        f"Stopped before exceeding monthly RentCast cap "
                        f"({monthly_used + run_requests}/{self.monthly_cap})."
                    )
                    break
                if run_requests >= self.max_requests:
                    partial = True
                    error_msg = f"Stopped at per-run --max-requests={self.max_requests} cap."
                    break

                params = self._build_params(circle, offset)
                url = f"{RENTCAST_BASE_URL}?{urllib.parse.urlencode(params)}"
                try:
                    batch = self.fetcher(url, headers)
                    run_requests += 1
                except Exception as exc:
                    partial = True
                    error_msg = str(exc)
                    break

                if not batch:
                    break

                for item in batch:
                    rec = parse_rentcast_item(item)
                    if rec is None:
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

                if len(batch) < self.limit:
                    break
                offset += self.limit

            if partial:
                break

        return FetchResult(
            records=records,
            api_requests_used=run_requests,
            partial=partial,
            error_message=error_msg,
            params=query_meta,
        )
