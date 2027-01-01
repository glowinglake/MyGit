"""FastAPI backend serving the local Zillow-style rental explorer and analytics API."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import FileResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

from ..analytics import (
    ListingFilter,
    compute_breakdown,
    compute_rent_histogram,
    compute_summary,
    compute_time_series,
    export_listings_csv,
    fetch_deduped_episodes,
    get_property_detail,
    query_listings,
)
from ..db import ensure_db, get_monthly_api_usage
from ..demo_seed import clear_demo_data, seed_demo_data
from ..ingest import ingest_records
from ..sources.file_import import load_listings_from_csv, load_listings_from_json
from ..sources.zillow_zori import import_zori_csv

STATIC_DIR = Path(__file__).parent / "static"


def _split_csv_param(val: str | None) -> list[str]:
    if not val:
        return []
    return [tok.strip() for tok in val.split(",") if tok.strip()]


def _parse_filter(
    search: str | None = None,
    subregions: str | None = None,
    cities: str | None = None,
    zip_codes: str | None = None,
    mode: str = "all",
    active_from: str | None = None,
    active_to: str | None = None,
    min_price: float | None = None,
    max_price: float | None = None,
    min_beds: float | None = None,
    max_beds: float | None = None,
    min_baths: float | None = None,
    max_baths: float | None = None,
    property_types: str | None = None,
    min_sqft: int | None = None,
    max_sqft: int | None = None,
    min_lot: int | None = None,
    max_lot: int | None = None,
    min_year_built: int | None = None,
    max_year_built: int | None = None,
    min_dom: int | None = None,
    max_dom: int | None = None,
    status: str = "all",
    price_drop_only: bool = False,
    source: str | None = None,
    exclude_demo: bool = False,
    min_lat: float | None = None,
    max_lat: float | None = None,
    min_lon: float | None = None,
    max_lon: float | None = None,
) -> ListingFilter:
    return ListingFilter(
        search=search or None,
        subregions=_split_csv_param(subregions),
        cities=_split_csv_param(cities),
        zip_codes=_split_csv_param(zip_codes),
        mode=mode or "all",
        active_from=active_from or None,
        active_to=active_to or None,
        min_price=min_price,
        max_price=max_price,
        min_beds=min_beds,
        max_beds=max_beds,
        min_baths=min_baths,
        max_baths=max_baths,
        property_types=_split_csv_param(property_types),
        min_sqft=min_sqft,
        max_sqft=max_sqft,
        min_lot=min_lot,
        max_lot=max_lot,
        min_year_built=min_year_built,
        max_year_built=max_year_built,
        min_dom=min_dom,
        max_dom=max_dom,
        status=status or "all",
        price_drop_only=price_drop_only,
        source=source or None,
        exclude_demo=exclude_demo,
        min_lat=min_lat,
        max_lat=max_lat,
        min_lon=min_lon,
        max_lon=max_lon,
    )


def create_app(db_path: str | Path, monthly_cap: int = 950, rentcast_cap: int = 45) -> FastAPI:
    """Create FastAPI app bound to a local SQLite database file."""
    db_file = str(db_path)
    # Initialize schema up front
    conn0 = ensure_db(db_file)
    conn0.close()

    app = FastAPI(title="BayRent Archive", docs_url="/api/docs", redoc_url=None)
    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")

    @app.get("/", response_class=FileResponse)
    def serve_index() -> FileResponse:
        return FileResponse(str(STATIC_DIR / "index.html"))

    @app.get("/api/meta")
    def api_meta() -> dict[str, Any]:
        conn = ensure_db(db_file)
        try:
            date_row = conn.execute(
                """
                SELECT
                    MIN(effective_start_date) AS min_date,
                    MAX(effective_end_date) AS max_date,
                    COUNT(DISTINCT property_id) AS property_count,
                    COUNT(*) AS episode_count
                FROM v_listing_episodes_enriched
                """
            ).fetchone()
            event_count = conn.execute("SELECT COUNT(*) AS c FROM listing_events").fetchone()["c"]
            benchmark_count = conn.execute("SELECT COUNT(*) AS c FROM market_benchmarks").fetchone()["c"]
            subregions = [
                r["subregion"]
                for r in conn.execute(
                    "SELECT DISTINCT subregion FROM properties WHERE subregion IS NOT NULL ORDER BY subregion"
                ).fetchall()
            ]
            cities = [
                r["city"]
                for r in conn.execute(
                    "SELECT DISTINCT city FROM properties WHERE city IS NOT NULL ORDER BY city"
                ).fetchall()
            ]
            prop_types = [
                r["property_type"]
                for r in conn.execute(
                    "SELECT DISTINCT property_type FROM properties WHERE property_type IS NOT NULL ORDER BY property_type"
                ).fetchall()
            ]
            sources = [
                r["source"]
                for r in conn.execute(
                    "SELECT DISTINCT source FROM listing_episodes WHERE source IS NOT NULL ORDER BY source"
                ).fetchall()
            ]
            hd_used = get_monthly_api_usage(conn, source="housedata")
            rc_used = get_monthly_api_usage(conn, source="rentcast")
            hh_used = get_monthly_api_usage(conn, source="homeharvest")
            demo_count = conn.execute(
                "SELECT COUNT(*) AS c FROM listing_episodes WHERE source = 'demo_seed'"
            ).fetchone()["c"]
            hd_quota = {
                "source": "housedata",
                "used": hd_used,
                "cap": monthly_cap,
                "remaining": max(0, monthly_cap - hd_used),
            }
            rc_quota = {
                "source": "rentcast",
                "used": rc_used,
                "cap": rentcast_cap,
                "remaining": max(0, rentcast_cap - rc_used),
            }
            hh_quota = {
                "source": "homeharvest",
                "used": hh_used,
                "cap": None,
                "remaining": None,
            }
            return {
                "db_path": db_file,
                "property_count": int(date_row["property_count"] or 0),
                "episode_count": int(date_row["episode_count"] or 0),
                "event_count": int(event_count or 0),
                "benchmark_count": int(benchmark_count or 0),
                "min_date": date_row["min_date"],
                "max_date": date_row["max_date"],
                "subregions": subregions,
                "cities": cities,
                "property_types": prop_types,
                "sources": sources,
                "has_demo_data": demo_count > 0,
                "demo_episode_count": int(demo_count or 0),
                "default_focus": {
                    "subregions": ["Peninsula", "South Bay"],
                    "property_types": ["Single Family", "Townhouse"],
                    "map_center": [37.41, -122.08],
                    "map_zoom": 11,
                },
                "quota": hd_quota,
                "quotas": {
                    "housedata": hd_quota,
                    "rentcast": rc_quota,
                    "homeharvest": hh_quota,
                },
            }
        finally:
            conn.close()

    @app.get("/api/listings")
    def api_listings(
        search: str | None = None,
        subregions: str | None = None,
        cities: str | None = None,
        zip_codes: str | None = None,
        mode: str = "all",
        active_from: str | None = None,
        active_to: str | None = None,
        min_price: float | None = None,
        max_price: float | None = None,
        min_beds: float | None = None,
        max_beds: float | None = None,
        min_baths: float | None = None,
        max_baths: float | None = None,
        property_types: str | None = None,
        min_sqft: int | None = None,
        max_sqft: int | None = None,
        min_lot: int | None = None,
        max_lot: int | None = None,
        min_year_built: int | None = None,
        max_year_built: int | None = None,
        min_dom: int | None = None,
        max_dom: int | None = None,
        status: str = "all",
        price_drop_only: bool = False,
        source: str | None = None,
        exclude_demo: bool = False,
        min_lat: float | None = None,
        max_lat: float | None = None,
        min_lon: float | None = None,
        max_lon: float | None = None,
        sort_by: str = "last_seen",
        sort_dir: str = "desc",
        page: int = Query(1, ge=1),
        page_size: int = Query(24, ge=1, le=200),
    ) -> dict[str, Any]:
        flt = _parse_filter(
            search=search,
            subregions=subregions,
            cities=cities,
            zip_codes=zip_codes,
            mode=mode,
            active_from=active_from,
            active_to=active_to,
            min_price=min_price,
            max_price=max_price,
            min_beds=min_beds,
            max_beds=max_beds,
            min_baths=min_baths,
            max_baths=max_baths,
            property_types=property_types,
            min_sqft=min_sqft,
            max_sqft=max_sqft,
            min_lot=min_lot,
            max_lot=max_lot,
            min_year_built=min_year_built,
            max_year_built=max_year_built,
            min_dom=min_dom,
            max_dom=max_dom,
            status=status,
            price_drop_only=price_drop_only,
            source=source,
            exclude_demo=exclude_demo,
            min_lat=min_lat,
            max_lat=max_lat,
            min_lon=min_lon,
            max_lon=max_lon,
        )
        conn = ensure_db(db_file)
        try:
            res = query_listings(conn, flt, sort_by=sort_by, sort_dir=sort_dir, page=page, page_size=page_size)
            res["summary"] = compute_summary(conn, flt)
            return res
        finally:
            conn.close()

    @app.get("/api/aggregates")
    def api_aggregates(
        search: str | None = None,
        subregions: str | None = None,
        cities: str | None = None,
        zip_codes: str | None = None,
        mode: str = "all",
        active_from: str | None = None,
        active_to: str | None = None,
        min_price: float | None = None,
        max_price: float | None = None,
        min_beds: float | None = None,
        max_beds: float | None = None,
        min_baths: float | None = None,
        max_baths: float | None = None,
        property_types: str | None = None,
        min_sqft: int | None = None,
        max_sqft: int | None = None,
        min_lot: int | None = None,
        max_lot: int | None = None,
        min_year_built: int | None = None,
        max_year_built: int | None = None,
        min_dom: int | None = None,
        max_dom: int | None = None,
        status: str = "all",
        price_drop_only: bool = False,
        source: str | None = None,
        exclude_demo: bool = False,
        min_lat: float | None = None,
        max_lat: float | None = None,
        min_lon: float | None = None,
        max_lon: float | None = None,
        granularity: str = "month",
        group_by: str = "city",
    ) -> dict[str, Any]:
        flt = _parse_filter(
            search=search,
            subregions=subregions,
            cities=cities,
            zip_codes=zip_codes,
            mode=mode,
            active_from=active_from,
            active_to=active_to,
            min_price=min_price,
            max_price=max_price,
            min_beds=min_beds,
            max_beds=max_beds,
            min_baths=min_baths,
            max_baths=max_baths,
            property_types=property_types,
            min_sqft=min_sqft,
            max_sqft=max_sqft,
            min_lot=min_lot,
            max_lot=max_lot,
            min_year_built=min_year_built,
            max_year_built=max_year_built,
            min_dom=min_dom,
            max_dom=max_dom,
            status=status,
            price_drop_only=price_drop_only,
            source=source,
            exclude_demo=exclude_demo,
            min_lat=min_lat,
            max_lat=max_lat,
            min_lon=min_lon,
            max_lon=max_lon,
        )
        conn = ensure_db(db_file)
        try:
            items = fetch_deduped_episodes(conn, flt)
            return {
                "summary": compute_summary(conn, flt, items=items),
                "time_series": compute_time_series(conn, flt, granularity=granularity, items=items),
                "breakdown": compute_breakdown(conn, flt, group_by=group_by, items=items),
                "histogram": compute_rent_histogram(conn, flt, bins=10, items=items),
                "granularity": granularity,
                "group_by": group_by,
            }
        finally:
            conn.close()

    @app.get("/api/properties/{property_id}")
    def api_property_detail(property_id: int) -> dict[str, Any]:
        conn = ensure_db(db_file)
        try:
            detail = get_property_detail(conn, property_id)
            if detail is None:
                raise HTTPException(status_code=404, detail="Property not found")
            return detail
        finally:
            conn.close()

    @app.get("/api/runs")
    def api_runs() -> dict[str, Any]:
        conn = ensure_db(db_file)
        try:
            runs = [
                dict(r)
                for r in conn.execute(
                    """
                    SELECT run_id, source, query_scope, started_at, finished_at, status,
                           api_requests_used, records_fetched, new_properties, new_episodes,
                           updated_episodes, closed_episodes, error_message
                    FROM ingestion_runs
                    ORDER BY run_id DESC
                    LIMIT 30
                    """
                ).fetchall()
            ]
            hd_used = get_monthly_api_usage(conn, source="housedata")
            rc_used = get_monthly_api_usage(conn, source="rentcast")
            hh_used = get_monthly_api_usage(conn, source="homeharvest")
            hd_quota = {"source": "housedata", "used": hd_used, "cap": monthly_cap, "remaining": max(0, monthly_cap - hd_used)}
            rc_quota = {"source": "rentcast", "used": rc_used, "cap": rentcast_cap, "remaining": max(0, rentcast_cap - rc_used)}
            hh_quota = {"source": "homeharvest", "used": hh_used, "cap": None, "remaining": None}
            return {
                "runs": runs,
                "quota": hd_quota,
                "quotas": {"housedata": hd_quota, "rentcast": rc_quota, "homeharvest": hh_quota},
            }
        finally:
            conn.close()

    @app.get("/api/export.csv")
    def api_export_csv(
        search: str | None = None,
        subregions: str | None = None,
        cities: str | None = None,
        zip_codes: str | None = None,
        mode: str = "all",
        active_from: str | None = None,
        active_to: str | None = None,
        min_price: float | None = None,
        max_price: float | None = None,
        min_beds: float | None = None,
        max_beds: float | None = None,
        min_baths: float | None = None,
        max_baths: float | None = None,
        property_types: str | None = None,
        min_sqft: int | None = None,
        max_sqft: int | None = None,
        min_lot: int | None = None,
        max_lot: int | None = None,
        min_year_built: int | None = None,
        max_year_built: int | None = None,
        min_dom: int | None = None,
        max_dom: int | None = None,
        status: str = "all",
        price_drop_only: bool = False,
        source: str | None = None,
        exclude_demo: bool = False,
        min_lat: float | None = None,
        max_lat: float | None = None,
        min_lon: float | None = None,
        max_lon: float | None = None,
    ) -> PlainTextResponse:
        flt = _parse_filter(
            search=search,
            subregions=subregions,
            cities=cities,
            zip_codes=zip_codes,
            mode=mode,
            active_from=active_from,
            active_to=active_to,
            min_price=min_price,
            max_price=max_price,
            min_beds=min_beds,
            max_beds=max_beds,
            min_baths=min_baths,
            max_baths=max_baths,
            property_types=property_types,
            min_sqft=min_sqft,
            max_sqft=max_sqft,
            min_lot=min_lot,
            max_lot=max_lot,
            min_year_built=min_year_built,
            max_year_built=max_year_built,
            min_dom=min_dom,
            max_dom=max_dom,
            status=status,
            price_drop_only=price_drop_only,
            source=source,
            exclude_demo=exclude_demo,
            min_lat=min_lat,
            max_lat=max_lat,
            min_lon=min_lon,
            max_lon=max_lon,
        )
        conn = ensure_db(db_file)
        try:
            csv_text = export_listings_csv(conn, flt)
            return PlainTextResponse(
                content=csv_text,
                media_type="text/csv",
                headers={"Content-Disposition": 'attachment; filename="bayrent_archive_export.csv"'},
            )
        finally:
            conn.close()

    @app.post("/api/import/listings")
    async def api_import_listings(
        file: UploadFile = File(...),
        source: str = Form("csv_import"),
        scope: str = Form("manual_upload"),
        observed_date: str = Form(""),
        property_type_filter: str = Form(""),
    ) -> dict[str, Any]:
        raw_bytes = await file.read()
        try:
            text = raw_bytes.decode("utf-8-sig")
        except UnicodeDecodeError as exc:
            raise HTTPException(status_code=400, detail="File must be UTF-8 encoded CSV or JSON.") from exc

        fname = (file.filename or "").lower()
        try:
            if fname.endswith(".json") or text.lstrip().startswith(("[", "{")):
                records = load_listings_from_json(text, source=source, property_type_filter=property_type_filter or None)
            else:
                records = load_listings_from_csv(text, source=source, property_type_filter=property_type_filter or None)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"Parse error: {exc}") from exc

        obs_iso = None
        if observed_date.strip():
            obs_iso = observed_date.strip() if "T" in observed_date else f"{observed_date.strip()}T12:00:00Z"

        conn = ensure_db(db_file)
        try:
            summary = ingest_records(
                conn,
                records,
                source=source,
                query_scope=scope,
                params={"filename": file.filename},
                observed_at=obs_iso,
                reconcile_missing=False,
            )
            return summary.__dict__
        finally:
            conn.close()

    @app.post("/api/import/zori")
    async def api_import_zori(
        file: UploadFile = File(...),
        metric: str = Form("zori_sfr"),
        state: str = Form("CA"),
        bay_area_only: bool = Form(True),
    ) -> dict[str, Any]:
        raw_bytes = await file.read()
        try:
            text = raw_bytes.decode("utf-8-sig")
        except UnicodeDecodeError as exc:
            raise HTTPException(status_code=400, detail="ZORI CSV must be UTF-8 encoded.") from exc

        conn = ensure_db(db_file)
        try:
            result = import_zori_csv(
                conn,
                text,
                metric=metric,
                state_filter=state or None,
                bay_area_only=bay_area_only,
            )
            return result
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        finally:
            conn.close()

    @app.post("/api/demo/seed")
    def api_seed_demo() -> dict[str, Any]:
        conn = ensure_db(db_file)
        try:
            return seed_demo_data(conn, num_properties=160)
        finally:
            conn.close()

    @app.delete("/api/demo")
    def api_clear_demo() -> dict[str, Any]:
        conn = ensure_db(db_file)
        try:
            return clear_demo_data(conn)
        finally:
            conn.close()

    return app
