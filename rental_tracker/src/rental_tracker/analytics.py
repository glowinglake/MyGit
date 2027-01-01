"""Temporal query engine, property deduplication, aggregations, and CSV export."""

from __future__ import annotations

import csv
import io
import json
import math
import sqlite3
import statistics
from dataclasses import dataclass, field
from datetime import date, timedelta
from typing import Any


@dataclass
class ListingFilter:
    """Unified filter specification shared by CLI, API, analytics, and CSV export."""

    search: str | None = None
    subregions: list[str] = field(default_factory=list)
    cities: list[str] = field(default_factory=list)
    zip_codes: list[str] = field(default_factory=list)
    mode: str = "all"  # 'current', 'period', or 'all'
    active_from: str | None = None
    active_to: str | None = None
    min_price: float | None = None
    max_price: float | None = None
    min_beds: float | None = None
    max_beds: float | None = None
    min_baths: float | None = None
    max_baths: float | None = None
    property_types: list[str] = field(default_factory=list)
    min_sqft: int | None = None
    max_sqft: int | None = None
    min_lot: int | None = None
    max_lot: int | None = None
    min_year_built: int | None = None
    max_year_built: int | None = None
    min_dom: int | None = None
    max_dom: int | None = None
    status: str = "all"  # 'all', 'active', 'closed'
    price_drop_only: bool = False
    source: str | None = None
    exclude_demo: bool = False
    min_lat: float | None = None
    max_lat: float | None = None
    min_lon: float | None = None
    max_lon: float | None = None


def _percentile(sorted_vals: list[float], pct: float) -> float | None:
    if not sorted_vals:
        return None
    if len(sorted_vals) == 1:
        return round(sorted_vals[0], 2)
    idx = (len(sorted_vals) - 1) * pct
    lo = math.floor(idx)
    hi = math.ceil(idx)
    if lo == hi:
        return round(sorted_vals[lo], 2)
    frac = idx - lo
    return round(sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * frac, 2)


def _median_or_none(vals: list[float]) -> float | None:
    return round(statistics.median(vals), 2) if vals else None


def _mean_or_none(vals: list[float]) -> float | None:
    return round(statistics.mean(vals), 2) if vals else None


def _build_where(filters: ListingFilter) -> tuple[str, list[Any]]:
    clauses: list[str] = []
    params: list[Any] = []

    if filters.search and filters.search.strip():
        like = f"%{filters.search.strip()}%"
        clauses.append(
            "(formatted_address LIKE ? OR city LIKE ? OR zip_code LIKE ? OR neighborhood LIKE ? OR subregion LIKE ?)"
        )
        params.extend([like, like, like, like, like])

    if filters.subregions:
        ph = ",".join("?" for _ in filters.subregions)
        clauses.append(f"subregion IN ({ph})")
        params.extend(filters.subregions)

    if filters.cities:
        ph = ",".join("?" for _ in filters.cities)
        clauses.append(f"LOWER(city) IN ({ph})")
        params.extend([c.strip().lower() for c in filters.cities])

    if filters.zip_codes:
        ph = ",".join("?" for _ in filters.zip_codes)
        clauses.append(f"zip_code IN ({ph})")
        params.extend([z.strip() for z in filters.zip_codes])

    mode = (filters.mode or "all").lower()
    if mode == "current":
        clauses.append("status = 'active'")
    elif mode == "period":
        if filters.active_to:
            clauses.append("effective_start_date <= ?")
            params.append(filters.active_to)
        if filters.active_from:
            clauses.append("effective_end_date >= ?")
            params.append(filters.active_from)

    status = (filters.status or "all").lower()
    if status in {"active", "closed"}:
        clauses.append("status = ?")
        params.append(status)

    if filters.min_price is not None:
        clauses.append("current_price >= ?")
        params.append(filters.min_price)
    if filters.max_price is not None:
        clauses.append("current_price <= ?")
        params.append(filters.max_price)

    if filters.min_beds is not None:
        clauses.append("bedrooms >= ?")
        params.append(filters.min_beds)
    if filters.max_beds is not None:
        clauses.append("bedrooms <= ?")
        params.append(filters.max_beds)

    if filters.min_baths is not None:
        clauses.append("bathrooms >= ?")
        params.append(filters.min_baths)
    if filters.max_baths is not None:
        clauses.append("bathrooms <= ?")
        params.append(filters.max_baths)

    if filters.property_types:
        ph = ",".join("?" for _ in filters.property_types)
        clauses.append(f"property_type IN ({ph})")
        params.extend(filters.property_types)

    if filters.min_sqft is not None:
        clauses.append("square_footage >= ?")
        params.append(filters.min_sqft)
    if filters.max_sqft is not None:
        clauses.append("square_footage <= ?")
        params.append(filters.max_sqft)

    if filters.min_lot is not None:
        clauses.append("lot_size >= ?")
        params.append(filters.min_lot)
    if filters.max_lot is not None:
        clauses.append("lot_size <= ?")
        params.append(filters.max_lot)

    if filters.min_year_built is not None:
        clauses.append("year_built >= ?")
        params.append(filters.min_year_built)
    if filters.max_year_built is not None:
        clauses.append("year_built <= ?")
        params.append(filters.max_year_built)

    if filters.min_dom is not None:
        clauses.append("days_on_market >= ?")
        params.append(filters.min_dom)
    if filters.max_dom is not None:
        clauses.append("days_on_market <= ?")
        params.append(filters.max_dom)

    if filters.price_drop_only:
        clauses.append("price_drop_count > 0")

    if filters.source:
        clauses.append("source = ?")
        params.append(filters.source)

    if filters.exclude_demo:
        clauses.append("source != 'demo_seed'")

    if filters.min_lat is not None and filters.max_lat is not None:
        clauses.append("latitude BETWEEN ? AND ?")
        params.extend([filters.min_lat, filters.max_lat])
    if filters.min_lon is not None and filters.max_lon is not None:
        clauses.append("longitude BETWEEN ? AND ?")
        params.extend([filters.min_lon, filters.max_lon])

    where_sql = ("WHERE " + " AND ".join(clauses)) if clauses else ""
    return where_sql, params


def fetch_deduped_episodes(conn: sqlite3.Connection, filters: ListingFilter) -> list[dict[str, Any]]:
    """Fetch matching episodes deduplicated to one authoritative row per property_id."""
    where_sql, params = _build_where(filters)
    sql = f"""
        SELECT *
        FROM v_listing_episodes_enriched
        {where_sql}
        ORDER BY
            CASE WHEN source = 'demo_seed' THEN 1 ELSE 0 END ASC,
            CASE WHEN status = 'active' THEN 0 ELSE 1 END ASC,
            last_seen_date DESC,
            CASE source WHEN 'housedata' THEN 0 WHEN 'rentcast' THEN 1 WHEN 'homeharvest' THEN 2 ELSE 3 END ASC,
            episode_id DESC
    """
    rows = conn.execute(sql, params).fetchall()
    seen_props: set[int] = set()
    result: list[dict[str, Any]] = []
    for r in rows:
        pid = int(r["property_id"])
        if pid in seen_props:
            continue
        seen_props.add(pid)
        result.append(dict(r))
    return result


def _attach_sparklines(conn: sqlite3.Connection, items: list[dict[str, Any]]) -> None:
    if not items:
        return
    eids = [int(it["episode_id"]) for it in items]
    ph = ",".join("?" for _ in eids)
    rows = conn.execute(
        f"""
        SELECT episode_id, observed_date, price
        FROM listing_events
        WHERE episode_id IN ({ph}) AND price IS NOT NULL
        ORDER BY episode_id, observed_date ASC, event_id ASC
        """,
        eids,
    ).fetchall()
    series: dict[int, list[dict[str, Any]]] = {}
    for row in rows:
        eid = int(row["episode_id"])
        series.setdefault(eid, []).append({"date": row["observed_date"], "price": row["price"]})

    for it in items:
        pts = series.get(int(it["episode_id"]), [])
        if not pts and it.get("current_price") is not None:
            pts = [{"date": it.get("effective_start_date"), "price": it["current_price"]}]
        it["price_sparkline"] = pts


def _sort_items(items: list[dict[str, Any]], sort_by: str, sort_dir: str) -> list[dict[str, Any]]:
    reverse = (sort_dir or "desc").lower() == "desc"
    key_map = {
        "last_seen": lambda x: (x.get("last_seen_date") or "", x.get("episode_id") or 0),
        "newest": lambda x: (x.get("effective_start_date") or "", x.get("episode_id") or 0),
        "price": lambda x: x.get("current_price") if x.get("current_price") is not None else (-1 if reverse else 1e12),
        "rent_per_sqft": lambda x: x.get("rent_per_sqft") if x.get("rent_per_sqft") is not None else (-1 if reverse else 1e12),
        "sqft": lambda x: x.get("square_footage") if x.get("square_footage") is not None else (-1 if reverse else 1e12),
        "lot_size": lambda x: x.get("lot_size") if x.get("lot_size") is not None else (-1 if reverse else 1e12),
        "dom": lambda x: x.get("days_on_market") if x.get("days_on_market") is not None else (-1 if reverse else 1e12),
        "price_drop": lambda x: (x.get("total_price_change") or 0) * (-1 if reverse else 1),
    }
    if sort_by == "price_drop":
        # Largest price drop (most negative total_price_change) first when desc
        return sorted(
            items,
            key=lambda x: x.get("total_price_change") if x.get("total_price_change") is not None else 0,
            reverse=not reverse,
        )
    key_fn = key_map.get(sort_by, key_map["last_seen"])
    return sorted(items, key=key_fn, reverse=reverse)


def query_listings(
    conn: sqlite3.Connection,
    filters: ListingFilter,
    sort_by: str = "last_seen",
    sort_dir: str = "desc",
    page: int = 1,
    page_size: int = 24,
    include_pins: bool = True,
    max_pins: int = 2000,
) -> dict[str, Any]:
    """Query paginated deduplicated listings plus lightweight map pins."""
    all_items = fetch_deduped_episodes(conn, filters)
    sorted_items = _sort_items(all_items, sort_by, sort_dir)

    total = len(sorted_items)
    page = max(1, int(page))
    page_size = max(1, min(200, int(page_size)))
    start = (page - 1) * page_size
    page_items = sorted_items[start : start + page_size]
    _attach_sparklines(conn, page_items)

    pins: list[dict[str, Any]] = []
    if include_pins:
        for it in sorted_items[:max_pins]:
            if it.get("latitude") is None or it.get("longitude") is None:
                continue
            pins.append(
                {
                    "property_id": it["property_id"],
                    "episode_id": it["episode_id"],
                    "lat": it["latitude"],
                    "lon": it["longitude"],
                    "price": it["current_price"],
                    "rent_per_sqft": it["rent_per_sqft"],
                    "status": it["status"],
                    "had_price_drop": bool(it["had_price_drop"]),
                    "total_price_change": it["total_price_change"],
                    "address": it["formatted_address"],
                    "city": it["city"],
                    "zip_code": it["zip_code"],
                    "property_type": it["property_type"],
                    "beds": it["bedrooms"],
                    "baths": it["bathrooms"],
                    "sqft": it["square_footage"],
                    "lot_size": it["lot_size"],
                    "dom": it["days_on_market"],
                }
            )

    return {
        "total": total,
        "page": page,
        "page_size": page_size,
        "total_pages": max(1, math.ceil(total / page_size)),
        "items": page_items,
        "map_pins": pins,
    }


def compute_summary(
    conn: sqlite3.Connection,
    filters: ListingFilter,
    items: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compute live KPI summary metrics for matching listings."""
    rows = items if items is not None else fetch_deduped_episodes(conn, filters)
    total = len(rows)
    active = sum(1 for r in rows if r["status"] == "active")
    closed = total - active

    prices = sorted(float(r["current_price"]) for r in rows if r.get("current_price") is not None)
    rpsf = [float(r["rent_per_sqft"]) for r in rows if r.get("rent_per_sqft") is not None]
    sqfts = [float(r["square_footage"]) for r in rows if r.get("square_footage") is not None]
    lots = [float(r["lot_size"]) for r in rows if r.get("lot_size") is not None]
    doms = [float(r["days_on_market"]) for r in rows if r.get("days_on_market") is not None]
    drops = [r for r in rows if int(r.get("price_drop_count") or 0) > 0]
    drop_amounts = [
        float(r["total_price_change"])
        for r in drops
        if r.get("total_price_change") is not None and float(r["total_price_change"]) < 0
    ]

    return {
        "total_count": total,
        "active_count": active,
        "closed_count": closed,
        "median_rent": _median_or_none(prices),
        "mean_rent": _mean_or_none(prices),
        "p25_rent": _percentile(prices, 0.25),
        "p75_rent": _percentile(prices, 0.75),
        "min_rent": round(prices[0], 2) if prices else None,
        "max_rent": round(prices[-1], 2) if prices else None,
        "median_rent_per_sqft": _median_or_none(rpsf),
        "median_sqft": _median_or_none(sqfts),
        "median_lot_size": _median_or_none(lots),
        "median_dom": _median_or_none(doms),
        "price_drop_count": len(drops),
        "price_drop_pct": round((len(drops) / total) * 100, 1) if total else 0.0,
        "avg_price_drop": round(abs(statistics.mean(drop_amounts)), 2) if drop_amounts else None,
    }


def _generate_periods(start_d: date, end_d: date, granularity: str) -> list[tuple[str, date, date]]:
    periods: list[tuple[str, date, date]] = []
    if granularity == "week":
        # Align to Monday
        cur = start_d - timedelta(days=start_d.weekday())
        while cur <= end_d:
            pend = cur + timedelta(days=6)
            periods.append((cur.isoformat(), cur, pend))
            cur += timedelta(days=7)
    else:
        cur = date(start_d.year, start_d.month, 1)
        while cur <= end_d:
            if cur.month == 12:
                nxt = date(cur.year + 1, 1, 1)
            else:
                nxt = date(cur.year, cur.month + 1, 1)
            pend = nxt - timedelta(days=1)
            periods.append((cur.strftime("%Y-%m"), cur, pend))
            cur = nxt
    return periods


def _load_zori_series(conn: sqlite3.Connection, zip_codes: set[str], cities: set[str]) -> dict[str, float]:
    """Load average monthly ZORI benchmark values keyed by YYYY-MM."""
    metric_row = conn.execute(
        """
        SELECT metric FROM market_benchmarks
        WHERE source = 'zillow_zori'
        ORDER BY CASE WHEN metric = 'zori_sfr' THEN 0 ELSE 1 END, metric
        LIMIT 1
        """
    ).fetchone()
    if metric_row is None:
        return {}
    metric = metric_row["metric"]

    if zip_codes:
        ph = ",".join("?" for _ in zip_codes)
        rows = conn.execute(
            f"""
            SELECT substr(period_date, 1, 7) AS ym, AVG(value) AS avg_val
            FROM market_benchmarks
            WHERE source = 'zillow_zori' AND metric = ? AND region_type = 'zip' AND region_name IN ({ph})
            GROUP BY ym
            """,
            [metric, *sorted(zip_codes)],
        ).fetchall()
        if rows:
            return {r["ym"]: round(float(r["avg_val"]), 2) for r in rows}

    if cities:
        ph = ",".join("?" for _ in cities)
        rows = conn.execute(
            f"""
            SELECT substr(period_date, 1, 7) AS ym, AVG(value) AS avg_val
            FROM market_benchmarks
            WHERE source = 'zillow_zori' AND metric = ? AND region_type = 'city' AND LOWER(region_name) IN ({ph})
            GROUP BY ym
            """,
            [metric, *sorted(c.lower() for c in cities)],
        ).fetchall()
        if rows:
            return {r["ym"]: round(float(r["avg_val"]), 2) for r in rows}

    rows = conn.execute(
        """
        SELECT substr(period_date, 1, 7) AS ym, AVG(value) AS avg_val
        FROM market_benchmarks
        WHERE source = 'zillow_zori' AND metric = ?
        GROUP BY ym
        """,
        (metric,),
    ).fetchall()
    return {r["ym"]: round(float(r["avg_val"]), 2) for r in rows}


def compute_time_series(
    conn: sqlite3.Connection,
    filters: ListingFilter,
    granularity: str = "month",
    items: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Compute chronological active inventory, flow, rent trends, price drops, and ZORI overlay."""
    rows = items if items is not None else fetch_deduped_episodes(conn, filters)
    if not rows:
        return []

    gran = "week" if granularity == "week" else "month"

    # Determine date window
    parsed_starts = []
    parsed_ends = []
    for r in rows:
        s = r.get("effective_start_date")
        e = r.get("effective_end_date")
        if s:
            parsed_starts.append(date.fromisoformat(s[:10]))
        if e:
            parsed_ends.append(date.fromisoformat(e[:10]))
    if not parsed_starts or not parsed_ends:
        return []

    start_d = date.fromisoformat(filters.active_from[:10]) if filters.active_from else min(parsed_starts)
    end_d = date.fromisoformat(filters.active_to[:10]) if filters.active_to else max(parsed_ends)
    if start_d > end_d:
        start_d, end_d = end_d, start_d

    # Guard against excessively long weekly charts
    if gran == "week" and (end_d - start_d).days > 450:
        start_d = end_d - timedelta(days=365)

    periods = _generate_periods(start_d, end_d, gran)

    # Pre-load price_change events for matched episodes
    eids = [int(r["episode_id"]) for r in rows]
    drop_dates: list[str] = []
    if eids:
        ph = ",".join("?" for _ in eids)
        ev_rows = conn.execute(
            f"""
            SELECT observed_date, price, prev_price
            FROM listing_events
            WHERE episode_id IN ({ph}) AND event_type = 'price_change'
              AND prev_price IS NOT NULL AND price IS NOT NULL AND price < prev_price
            """,
            eids,
        ).fetchall()
        drop_dates = [er["observed_date"] for er in ev_rows if er["observed_date"]]

    zip_set = {str(r["zip_code"]) for r in rows if r.get("zip_code")}
    city_set = {str(r["city"]) for r in rows if r.get("city")}
    zori_by_ym = _load_zori_series(conn, zip_set, city_set)

    out: list[dict[str, Any]] = []
    for label, pstart, pend in periods:
        ps = pstart.isoformat()
        pe = pend.isoformat()
        overlapping = [
            r for r in rows
            if (r.get("effective_start_date") or "9999-12-31") <= pe
            and (r.get("effective_end_date") or "0001-01-01") >= ps
        ]
        new_cnt = sum(1 for r in rows if ps <= (r.get("effective_start_date") or "") <= pe)
        closed_cnt = sum(
            1 for r in rows
            if r.get("status") == "closed" and ps <= (r.get("closed_date") or "") <= pe
        )
        drop_cnt = sum(1 for d in drop_dates if ps <= d <= pe)

        prices = [float(r["current_price"]) for r in overlapping if r.get("current_price") is not None]
        rpsf = [float(r["rent_per_sqft"]) for r in overlapping if r.get("rent_per_sqft") is not None]
        ym_key = pe[:7] if gran == "week" else label

        out.append(
            {
                "period": label,
                "active_count": len(overlapping),
                "new_listings": new_cnt,
                "closed_listings": closed_cnt,
                "median_rent": _median_or_none(prices),
                "mean_rent": _mean_or_none(prices),
                "median_rent_per_sqft": _median_or_none(rpsf),
                "price_drop_events": drop_cnt,
                "zori_benchmark": zori_by_ym.get(ym_key),
            }
        )
    return out


def _sqft_bucket(val: Any) -> str:
    if val is None:
        return "Unknown"
    s = int(val)
    if s < 1400:
        return "<1,400 sqft"
    if s < 1800:
        return "1,400–1,799 sqft"
    if s < 2200:
        return "1,800–2,199 sqft"
    if s < 2800:
        return "2,200–2,799 sqft"
    return "2,800+ sqft"


def _lot_bucket(val: Any) -> str:
    if val is None:
        return "Unknown"
    l = int(val)
    if l < 2500:
        return "<2,500 sqft"
    if l < 5000:
        return "2,500–4,999 sqft"
    if l < 7500:
        return "5,000–7,499 sqft"
    if l < 10000:
        return "7,500–9,999 sqft"
    return "10,000+ sqft"


def _bed_bucket(val: Any) -> str:
    if val is None:
        return "Unknown"
    b = float(val)
    if b <= 1:
        return "1 BD"
    if b <= 2:
        return "2 BD"
    if b <= 3:
        return "3 BD"
    if b <= 4:
        return "4 BD"
    return "5+ BD"


_BUCKET_ORDER = {
    "sqft_bucket": ["<1,400 sqft", "1,400–1,799 sqft", "1,800–2,199 sqft", "2,200–2,799 sqft", "2,800+ sqft", "Unknown"],
    "lot_bucket": ["<2,500 sqft", "2,500–4,999 sqft", "5,000–7,499 sqft", "7,500–9,999 sqft", "10,000+ sqft", "Unknown"],
    "bedrooms": ["1 BD", "2 BD", "3 BD", "4 BD", "5+ BD", "Unknown"],
}


def compute_breakdown(
    conn: sqlite3.Connection,
    filters: ListingFilter,
    group_by: str = "city",
    items: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Aggregate matching rentals by subregion, city, zip_code, bedrooms, property_type, sqft_bucket, or lot_bucket."""
    rows = items if items is not None else fetch_deduped_episodes(conn, filters)
    groups: dict[str, list[dict[str, Any]]] = {}

    for r in rows:
        if group_by == "subregion":
            key = str(r.get("subregion") or "Other")
        elif group_by == "city":
            key = str(r.get("city") or "Unknown")
        elif group_by == "zip_code":
            key = str(r.get("zip_code") or "Unknown")
        elif group_by == "property_type":
            key = str(r.get("property_type") or "Other")
        elif group_by == "bedrooms":
            key = _bed_bucket(r.get("bedrooms"))
        elif group_by == "sqft_bucket":
            key = _sqft_bucket(r.get("square_footage"))
        elif group_by == "lot_bucket":
            key = _lot_bucket(r.get("lot_size"))
        else:
            key = str(r.get("city") or "Unknown")
        groups.setdefault(key, []).append(r)

    out: list[dict[str, Any]] = []
    for label, g_rows in groups.items():
        active = sum(1 for r in g_rows if r["status"] == "active")
        closed = len(g_rows) - active
        prices = [float(r["current_price"]) for r in g_rows if r.get("current_price") is not None]
        rpsf = [float(r["rent_per_sqft"]) for r in g_rows if r.get("rent_per_sqft") is not None]
        sqfts = [float(r["square_footage"]) for r in g_rows if r.get("square_footage") is not None]
        lots = [float(r["lot_size"]) for r in g_rows if r.get("lot_size") is not None]
        doms = [float(r["days_on_market"]) for r in g_rows if r.get("days_on_market") is not None]
        drops = sum(1 for r in g_rows if int(r.get("price_drop_count") or 0) > 0)

        out.append(
            {
                "group": label,
                "group_by": group_by,
                "total_count": len(g_rows),
                "active_count": active,
                "closed_count": closed,
                "median_rent": _median_or_none(prices),
                "mean_rent": _mean_or_none(prices),
                "median_rent_per_sqft": _median_or_none(rpsf),
                "median_sqft": _median_or_none(sqfts),
                "median_lot_size": _median_or_none(lots),
                "median_dom": _median_or_none(doms),
                "price_drop_pct": round((drops / len(g_rows)) * 100, 1) if g_rows else 0.0,
            }
        )

    if group_by in _BUCKET_ORDER:
        order_idx = {label: i for i, label in enumerate(_BUCKET_ORDER[group_by])}
        out.sort(key=lambda x: order_idx.get(x["group"], 99))
    else:
        out.sort(key=lambda x: (-x["total_count"], -(x["median_rent"] or 0)))
    return out


def compute_rent_histogram(
    conn: sqlite3.Connection,
    filters: ListingFilter,
    bins: int = 10,
    items: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Compute monthly rent distribution histogram bins."""
    rows = items if items is not None else fetch_deduped_episodes(conn, filters)
    prices = [float(r["current_price"]) for r in rows if r.get("current_price") is not None]
    if not prices:
        return []
    lo = min(prices)
    hi = max(prices)
    if hi - lo < 1:
        return [{"low": lo, "high": hi, "label": f"${lo:,.0f}", "count": len(prices)}]

    # Round edges to clean $100 or $500 boundaries
    raw_step = (hi - lo) / max(1, bins)
    step = max(250, int(math.ceil(raw_step / 250.0) * 250))
    start = int(math.floor(lo / step) * step)
    edges = []
    cur = start
    while cur < hi or len(edges) < 1:
        edges.append(cur)
        cur += step
    edges.append(cur)

    counts = [0] * (len(edges) - 1)
    for p in prices:
        idx = min(len(counts) - 1, max(0, int((p - start) // step)))
        counts[idx] += 1

    result = []
    for i, cnt in enumerate(counts):
        b_lo = edges[i]
        b_hi = edges[i + 1]
        result.append(
            {
                "low": b_lo,
                "high": b_hi,
                "label": f"${b_lo/1000:.1f}k–${b_hi/1000:.1f}k",
                "count": cnt,
            }
        )
    return result


def get_property_detail(conn: sqlite3.Connection, property_id: int) -> dict[str, Any] | None:
    """Return full property profile, episodes, event timeline, latest raw snapshot, and comps."""
    prop = conn.execute(
        "SELECT * FROM properties WHERE property_id = ?",
        (property_id,),
    ).fetchone()
    if prop is None:
        return None

    episodes = [
        dict(r)
        for r in conn.execute(
            """
            SELECT * FROM v_listing_episodes_enriched
            WHERE property_id = ?
            ORDER BY first_seen_date DESC, episode_id DESC
            """,
            (property_id,),
        ).fetchall()
    ]

    events = []
    for er in conn.execute(
        """
        SELECT event_id, episode_id, run_id, observed_at, observed_date,
               event_type, price, prev_price, status, days_on_market, diff_json
        FROM listing_events
        WHERE property_id = ?
        ORDER BY observed_date ASC, event_id ASC
        """,
        (property_id,),
    ).fetchall():
        ev = dict(er)
        if ev.get("diff_json"):
            try:
                ev["diff"] = json.loads(ev["diff_json"])
            except json.JSONDecodeError:
                ev["diff"] = None
        else:
            ev["diff"] = None
        events.append(ev)

    snap_row = conn.execute(
        """
        SELECT snapshot_id, source, source_listing_id, observed_at, payload_hash, payload_json
        FROM raw_snapshots
        WHERE property_id = ?
        ORDER BY observed_at DESC, snapshot_id DESC
        LIMIT 1
        """,
        (property_id,),
    ).fetchone()
    latest_snapshot = None
    if snap_row is not None:
        latest_snapshot = dict(snap_row)
        try:
            latest_snapshot["payload"] = json.loads(snap_row["payload_json"])
        except json.JSONDecodeError:
            latest_snapshot["payload"] = snap_row["payload_json"]

    # Price series across all episodes for step chart
    price_history = [
        {"date": ev["observed_date"], "price": ev["price"], "event_type": ev["event_type"], "episode_id": ev["episode_id"]}
        for ev in events
        if ev.get("price") is not None
    ]

    # Comparable properties from SQLite (same property_type, similar sqft/beds, nearby city/subregion)
    pdict = dict(prop)
    target_sqft = pdict.get("square_footage") or 2000
    target_beds = pdict.get("bedrooms") or 3
    comps_rows = conn.execute(
        """
        SELECT *
        FROM v_listing_episodes_enriched
        WHERE property_id != ?
          AND property_type = ?
          AND current_price IS NOT NULL
        ORDER BY
            CASE WHEN city = ? THEN 0 WHEN subregion = ? THEN 1 ELSE 2 END,
            ABS(COALESCE(bedrooms, 3) - ?) * 500 + ABS(COALESCE(square_footage, 2000) - ?) ASC,
            last_seen_date DESC
        LIMIT 18
        """,
        (
            property_id,
            pdict.get("property_type"),
            pdict.get("city"),
            pdict.get("subregion"),
            target_beds,
            target_sqft,
        ),
    ).fetchall()
    comps = []
    seen_comp_ids: set[int] = set()
    for cr in comps_rows:
        cpid = int(cr["property_id"])
        if cpid in seen_comp_ids:
            continue
        seen_comp_ids.add(cpid)
        comps.append(dict(cr))
        if len(comps) >= 6:
            break

    return {
        "property": pdict,
        "episodes": episodes,
        "events": events,
        "price_history": price_history,
        "latest_snapshot": latest_snapshot,
        "comps": comps,
    }


def export_listings_csv(conn: sqlite3.Connection, filters: ListingFilter) -> str:
    """Serialize filtered deduplicated listings to CSV string."""
    items = fetch_deduped_episodes(conn, filters)
    buf = io.StringIO()
    cols = [
        "property_id",
        "formatted_address",
        "city",
        "state",
        "zip_code",
        "subregion",
        "property_type",
        "status",
        "current_price",
        "initial_price",
        "total_price_change",
        "price_drop_count",
        "rent_per_sqft",
        "bedrooms",
        "bathrooms",
        "square_footage",
        "lot_size",
        "year_built",
        "hoa_fee",
        "effective_start_date",
        "effective_end_date",
        "days_on_market",
        "latitude",
        "longitude",
        "source",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for row in items:
        writer.writerow(row)
    return buf.getvalue()
