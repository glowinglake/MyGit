"""Click CLI for BayRent Archive (rental-tracker)."""

from __future__ import annotations

from datetime import datetime
import json
import sqlite3
import time
from pathlib import Path

import click

from .analytics import (
    ListingFilter,
    compute_breakdown,
    compute_summary,
    compute_time_series,
    export_listings_csv,
    get_property_detail,
    query_listings,
)
from .config import (
    BAY_AREA_PRESETS,
    DEFAULT_PROPERTY_TYPE,
    HOMEHARVEST_PRESETS,
    HOUSEDATA_PRESETS,
    PullCircle,
    load_config,
)
from .db import connect_db, ensure_db, get_monthly_api_usage
from .demo_seed import clear_demo_data, seed_demo_data
from .ingest import RunSummary, ingest_records
from .notify import (
    EmailConfigError,
    PullNotificationContext,
    collect_pull_highlights,
    send_email,
    send_pull_notification,
)
from .sources.base import FetchResult
from .sources.file_import import load_listings_from_csv, load_listings_from_json
from .sources.homeharvest import HomeHarvestAdapter
from .sources.housedata import HouseDataAdapter
from .sources.rentcast import RentCastAdapter
from .sources.zillow_zori import import_zori_csv


def _print_table(headers: list[str], rows: list[list[str]]) -> None:
    if not rows:
        click.echo("(no rows)")
        return
    widths = [len(h) for h in headers]
    for r in rows:
        for i, cell in enumerate(r):
            widths[i] = max(widths[i], len(cell))
    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    click.echo(fmt.format(*headers))
    click.echo(fmt.format(*["-" * w for w in widths]))
    for r in rows:
        click.echo(fmt.format(*r))


def _fmt_money(val: float | None) -> str:
    return f"${val:,.0f}" if val is not None else "—"


@click.group()
@click.option("--db", "db_path", default=None, help="Path to SQLite database file.")
@click.option("--config", "config_path", default=None, help="Path to TOML config file.")
@click.pass_context
def main(ctx: click.Context, db_path: str | None, config_path: str | None) -> None:
    """BayRent Archive: offline-first Peninsula & South Bay SFH/Townhouse rental tracker."""
    ctx.ensure_object(dict)
    cfg = load_config(config_path=config_path, db_override=db_path)
    ctx.obj["config"] = cfg


@main.command()
@click.option("--write-config", is_flag=True, help="Write starter config.toml if missing.")
@click.pass_context
def init(ctx: click.Context, write_config: bool) -> None:
    """Initialize SQLite schema, indexes, and views."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    conn.close()
    click.echo(f"Initialized database at {cfg.db_path}")
    if write_config:
        target = Path("config.toml")
        if target.exists():
            click.echo("config.toml already exists; leaving untouched.")
        else:
            example = Path(__file__).resolve().parents[2] / "config.example.toml"
            if example.is_file():
                target.write_text(example.read_text(encoding="utf-8"), encoding="utf-8")
                click.echo("Created config.toml from config.example.toml")


def _resolve_pull_target(
    source_name: str,
    *,
    preset: str | None,
    default_preset: str,
    city: str | None,
    state: str,
    zip_code: str | None,
    lat: float | None,
    lon: float | None,
    eff_radius: float,
    prop_type: str,
    property_type_override: str | None,
) -> tuple[tuple[PullCircle, ...], tuple[str, ...], str]:
    """Resolve CLI location/preset arguments into (circles, allowed_subregions, scope)."""
    if source_name == "housedata":
        presets_map = HOUSEDATA_PRESETS
    elif source_name == "homeharvest":
        presets_map = HOMEHARVEST_PRESETS
    else:
        presets_map = BAY_AREA_PRESETS

    custom_mode = any([city, zip_code, (lat is not None and lon is not None)])
    allowed_subregions: tuple[str, ...] = ()
    if custom_mode:
        if zip_code:
            circles = (PullCircle(label=zip_code, zip_code=zip_code),)
            scope = f"zip:{zip_code}:{prop_type}"
        elif lat is not None and lon is not None:
            circles = (PullCircle(label="custom", latitude=lat, longitude=lon, radius=eff_radius),)
            scope = f"circle:{lat:.3f},{lon:.3f},r{eff_radius}:{prop_type}"
        else:
            circles = (PullCircle(label=city or "custom", city=city, state=state),)
            scope = f"city:{city},{state}:{prop_type}"
    else:
        preset_key = preset or default_preset
        pobj = presets_map[preset_key]
        circles = pobj.circles
        allowed_subregions = pobj.allowed_subregions
        scope = pobj.scope if property_type_override is None else f"{pobj.name}:{prop_type}"
    return circles, allowed_subregions, scope


def _source_label(source_name: str) -> str:
    if source_name == "housedata":
        return "HouseData"
    if source_name == "homeharvest":
        return "HomeHarvest"
    return "RentCast"


def _run_homeharvest_pull(
    conn: sqlite3.Connection,
    *,
    cfg,
    preset: str | None,
    city: str | None,
    state: str,
    zip_code: str | None,
    lat: float | None,
    lon: float | None,
    eff_radius: float,
    prop_type: str,
    property_type_override: str | None,
    limit: int | None,
    extra_property_data: bool,
    fallback_for: str | None = None,
    primary_run_id: int | None = None,
):
    fb_circles, fb_allowed_subregions, fb_scope = _resolve_pull_target(
        "homeharvest",
        preset=preset,
        default_preset=cfg.default_preset,
        city=city,
        state=state,
        zip_code=zip_code,
        lat=lat,
        lon=lon,
        eff_radius=eff_radius,
        prop_type=prop_type,
        property_type_override=property_type_override,
    )
    hh_limit = limit if limit is not None else 1000
    hh_adapter = HomeHarvestAdapter(
        circles=fb_circles,
        property_type=prop_type,
        allowed_subregions=fb_allowed_subregions,
        limit=hh_limit,
        extra_property_data=extra_property_data,
        parallel=False,
    )
    try:
        res = hh_adapter.fetch()
    except Exception as exc:
        res = FetchResult(
            records=[],
            api_requests_used=0,
            partial=True,
            error_message=f"HomeHarvest unexpected error: {type(exc).__name__}: {exc}",
            params={"propertyType": prop_type},
        )

    if res.partial and not res.records:
        hh_status = "failed"
    elif res.partial:
        hh_status = "partial"
    else:
        hh_status = "success"

    params = dict(res.params)
    if fallback_for:
        params["fallback_for"] = fallback_for
    if primary_run_id is not None:
        params["primary_run_id"] = primary_run_id

    summary = ingest_records(
        conn,
        res.records,
        source="homeharvest",
        query_scope=fb_scope,
        params=params,
        reconcile_missing=(not res.partial),
        off_market_grace_runs=cfg.off_market_grace_runs,
        relist_gap_days=cfg.relist_gap_days,
        api_requests_used=res.api_requests_used,
        run_status=hh_status,
        error_message=res.error_message,
    )
    click.echo(
        f"Run #{summary.run_id} [homeharvest/{summary.status}] — queries: {summary.api_requests_used}, "
        f"fetched: {summary.records_fetched}, deduped: {summary.records_deduped}, "
        f"new props: {summary.new_properties}, new eps: {summary.new_episodes}, "
        f"price changes: {summary.price_changes}, closed: {summary.closed_episodes}"
    )
    if summary.error_message:
        click.echo(f"Note: {summary.error_message}", err=True)
    return summary


@main.command()
@click.option("--source", type=click.Choice(["housedata", "rentcast", "homeharvest"]), default=None, help="Primary source (default: housedata — free 1,000/mo, no credit card).")
@click.option("--fallback", type=click.Choice(["homeharvest", "none"]), default=None, help="Fallback source when primary fails or is partial (default: homeharvest).")
@click.option("--preset", type=click.Choice(sorted(HOUSEDATA_PRESETS.keys())), default=None, help="Built-in SF Bay Area preset (default: peninsula-south-bay).")
@click.option("--city", default=None, help="Custom city (overrides preset).")
@click.option("--state", default="CA", show_default=True, help="State abbreviation for custom city query.")
@click.option("--zip", "zip_code", default=None, help="Custom 5-digit ZIP code (overrides preset).")
@click.option("--lat", type=float, default=None, help="Custom center latitude.")
@click.option("--lon", type=float, default=None, help="Custom center longitude.")
@click.option("--radius", type=float, default=None, help="Radius in miles for --lat/--lon (default: 8.5 for housedata, 12 for rentcast).")
@click.option("--property-type", default=None, help=f"Pipe-delimited filter (default: {DEFAULT_PROPERTY_TYPE}).")
@click.option("--status", default="Active", show_default=True, help="Listing status filter (Active/Inactive; RentCast only).")
@click.option("--days-old", default=None, help="Optional RentCast daysOld range (e.g. *:30).")
@click.option("--housedata-site", type=click.Choice(["zillow", "redfin", "realtor"]), default=None, help="HouseData multi-source /v1/search site (use with --city, --zip, or --preset sf).")
@click.option("--enrich-facts", is_flag=True, help="HouseData only: batch-fetch /property/facts for missing lot_size / year_built (max 10/call).")
@click.option("--extra-property-data", is_flag=True, help="HomeHarvest only: fetch extra property details (slower, 1 extra req / 20 homes).")
@click.option("--limit", type=int, default=None, help="Records per request (default: 200 housedata, 500 rentcast, 1000 homeharvest).")
@click.option("--max-requests", type=int, default=20, show_default=True, help="Hard cap of API requests/lookups for this run.")
@click.option("--monthly-cap", type=int, default=None, help="Hard monthly cap (defaults: 950 housedata, 45 rentcast).")
@click.option("--dry-run", is_flag=True, help="Print planned request parameters and quota without calling API.")
@click.option("--notify/--no-notify", "notify_override", default=None, help="Send summary email after pull (default: auto when [email] is configured).")
@click.pass_context
def pull(
    ctx: click.Context,
    source: str | None,
    fallback: str | None,
    preset: str | None,
    city: str | None,
    state: str,
    zip_code: str | None,
    lat: float | None,
    lon: float | None,
    radius: float | None,
    property_type: str | None,
    status: str,
    days_old: str | None,
    housedata_site: str | None,
    enrich_facts: bool,
    extra_property_data: bool,
    limit: int | None,
    max_requests: int,
    monthly_cap: int | None,
    dry_run: bool,
    notify_override: bool | None,
) -> None:
    """Pull rental listings from HouseData (default), RentCast, or HomeHarvest with automatic fallback."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    chosen_source = (source or cfg.default_source or "housedata").lower()
    if fallback is not None:
        fallback_source = None if fallback == "none" else fallback.lower()
    else:
        fallback_source = cfg.fallback_source
    if chosen_source == "homeharvest":
        fallback_source = None

    prop_type = property_type if property_type is not None else cfg.default_property_type
    eff_radius = radius if radius is not None else (8.5 if chosen_source == "housedata" else 12.0)
    if chosen_source == "housedata":
        eff_limit = limit if limit is not None else 200
        cap = monthly_cap if monthly_cap is not None else cfg.housedata_monthly_cap
    elif chosen_source == "homeharvest":
        eff_limit = limit if limit is not None else 1000
        cap = None
    else:
        eff_limit = limit if limit is not None else 500
        cap = monthly_cap if monthly_cap is not None else cfg.rentcast_monthly_cap

    circles, allowed_subregions, scope = _resolve_pull_target(
        chosen_source,
        preset=preset,
        default_preset=cfg.default_preset,
        city=city,
        state=state,
        zip_code=zip_code,
        lat=lat,
        lon=lon,
        eff_radius=eff_radius,
        prop_type=prop_type,
        property_type_override=property_type,
    )

    if chosen_source == "housedata" and housedata_site:
        if all(c.city is None and c.zip_code is None for c in circles):
            conn.close()
            raise click.ClickException(
                "--housedata-site uses /v1/search by place name; pass --city, --zip, or --preset sf."
            )
        scope = f"{housedata_site}:{scope}"

    used = get_monthly_api_usage(conn, source=chosen_source)
    source_label = _source_label(chosen_source)
    fb_label = f"{_source_label(fallback_source)} (on failure)" if fallback_source else "none"
    click.echo(f"Source: {source_label} | Fallback: {fb_label} | Scope: {scope}")
    extras = ""
    if housedata_site and chosen_source == "housedata":
        extras += f" | Site: {housedata_site}"
    if chosen_source == "housedata" and enrich_facts:
        extras += " | Enrich facts: on"
    if extra_property_data and (chosen_source == "homeharvest" or fallback_source == "homeharvest"):
        extras += " | Extra property data: on"
    click.echo(f"Property type filter: {prop_type}{extras}")
    if cap is not None:
        click.echo(
            f"Circles: {len(circles)} | {source_label} monthly usage: {used}/{cap} | "
            f"Per-run cap: {max_requests} | Page size: {eff_limit}"
        )
    else:
        click.echo(f"Locations: {len(circles)} | {source_label} monthly queries: {used} (no monthly cap) | Limit: {eff_limit}")

    if dry_run:
        for c in circles:
            click.echo(f"  - {c}")
        if fallback_source == "homeharvest":
            fb_circles, _, fb_scope = _resolve_pull_target(
                "homeharvest",
                preset=preset,
                default_preset=cfg.default_preset,
                city=city,
                state=state,
                zip_code=zip_code,
                lat=lat,
                lon=lon,
                eff_radius=eff_radius,
                prop_type=prop_type,
                property_type_override=property_type,
            )
            click.echo(f"Fallback plan ({fb_scope}):")
            for c in fb_circles:
                click.echo(f"  - {c}")
        conn.close()
        return

    started_dt = datetime.now().astimezone()
    started_mono = time.monotonic()
    primary_summary: RunSummary | None = None
    fallback_summary: RunSummary | None = None
    top_error: str | None = None

    try:
        if chosen_source == "homeharvest":
            primary_summary = _run_homeharvest_pull(
                conn,
                cfg=cfg,
                preset=preset,
                city=city,
                state=state,
                zip_code=zip_code,
                lat=lat,
                lon=lon,
                eff_radius=eff_radius,
                prop_type=prop_type,
                property_type_override=property_type,
                limit=limit,
                extra_property_data=extra_property_data,
            )
            if primary_summary.status == "failed":
                raise click.ClickException(primary_summary.error_message or "HomeHarvest pull failed.")
            return

        # Primary API source (HouseData or RentCast)
        api_key = cfg.housedata_api_key if chosen_source == "housedata" else cfg.rentcast_api_key
        if not api_key:
            if chosen_source == "housedata":
                missing_msg = (
                    "HOUSEDATA_API_KEY not set. Get a free no-card key at https://housedata.dev "
                    "and export HOUSEDATA_API_KEY (or set housedata_api_key in config.toml)."
                )
            else:
                missing_msg = "RENTCAST_API_KEY not set. Export RENTCAST_API_KEY or set rentcast_api_key in config.toml."

            if fallback_source == "homeharvest":
                top_error = missing_msg
                click.echo(f"Warning: {missing_msg}", err=True)
                click.echo("Falling back to HomeHarvest...", err=True)
                fallback_summary = _run_homeharvest_pull(
                    conn,
                    cfg=cfg,
                    preset=preset,
                    city=city,
                    state=state,
                    zip_code=zip_code,
                    lat=lat,
                    lon=lon,
                    eff_radius=eff_radius,
                    prop_type=prop_type,
                    property_type_override=property_type,
                    limit=limit,
                    extra_property_data=extra_property_data,
                    fallback_for=chosen_source,
                )
                if fallback_summary.status == "failed":
                    raise click.ClickException(
                        f"Primary missing key ({missing_msg}); HomeHarvest fallback failed: {fallback_summary.error_message}"
                    )
                return

            raise click.ClickException(missing_msg)

        if chosen_source == "housedata":
            adapter = HouseDataAdapter(
                api_key=api_key,
                conn=conn,
                circles=circles,
                property_type=prop_type,
                allowed_subregions=allowed_subregions,
                site=housedata_site,
                enrich_facts=enrich_facts,
                limit=eff_limit,
                max_requests=max_requests,
                monthly_cap=cap if cap is not None else cfg.housedata_monthly_cap,
            )
            reconcile_ok = True
        else:
            adapter = RentCastAdapter(
                api_key=api_key,
                conn=conn,
                circles=circles,
                property_type=prop_type,
                status=status,
                days_old=days_old,
                limit=eff_limit,
                max_requests=max_requests,
                monthly_cap=cap if cap is not None else cfg.rentcast_monthly_cap,
            )
            reconcile_ok = status.lower() == "active"

        try:
            res = adapter.fetch()
        except Exception as exc:
            res = FetchResult(
                records=[],
                api_requests_used=0,
                partial=True,
                error_message=f"{source_label} unexpected error: {type(exc).__name__}: {exc}",
                params={"propertyType": prop_type},
            )

        if res.partial and not res.records:
            run_status = "failed"
        elif res.partial:
            run_status = "partial"
        else:
            run_status = "success"

        primary_summary = ingest_records(
            conn,
            res.records,
            source=chosen_source,
            query_scope=scope,
            params=res.params,
            reconcile_missing=(not res.partial and reconcile_ok),
            off_market_grace_runs=cfg.off_market_grace_runs,
            relist_gap_days=cfg.relist_gap_days,
            api_requests_used=res.api_requests_used,
            run_status=run_status,
            error_message=res.error_message,
        )

        click.echo(
            f"Run #{primary_summary.run_id} [{primary_summary.status}] — API reqs: {primary_summary.api_requests_used}, "
            f"fetched: {primary_summary.records_fetched}, deduped: {primary_summary.records_deduped}, "
            f"new props: {primary_summary.new_properties}, new eps: {primary_summary.new_episodes}, "
            f"price changes: {primary_summary.price_changes}, closed: {primary_summary.closed_episodes}"
        )
        if primary_summary.error_message:
            click.echo(f"Note: {primary_summary.error_message}", err=True)

        if run_status in {"failed", "partial"} and fallback_source == "homeharvest":
            click.echo(
                f"Primary source {source_label} ended with status '{run_status}' "
                f"({primary_summary.error_message or 'incomplete'}). Falling back to HomeHarvest...",
                err=True,
            )
            fallback_summary = _run_homeharvest_pull(
                conn,
                cfg=cfg,
                preset=preset,
                city=city,
                state=state,
                zip_code=zip_code,
                lat=lat,
                lon=lon,
                eff_radius=eff_radius,
                prop_type=prop_type,
                property_type_override=property_type,
                limit=limit,
                extra_property_data=extra_property_data,
                fallback_for=chosen_source,
                primary_run_id=primary_summary.run_id,
            )
            if run_status == "failed" and fallback_summary.status == "failed":
                raise click.ClickException(
                    f"{source_label} failed ({primary_summary.error_message}); "
                    f"HomeHarvest fallback failed ({fallback_summary.error_message})."
                )
            return

        if run_status == "failed":
            raise click.ClickException(primary_summary.error_message or f"{source_label} pull failed.")
    except click.ClickException as exc:
        top_error = exc.message
        raise
    except Exception as exc:
        top_error = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        finished_dt = datetime.now().astimezone()
        duration_seconds = max(0.0, time.monotonic() - started_mono)
        monthly_usage: int | None = None
        active_total: int | None = None
        highlights: dict = {}
        try:
            monthly_usage = get_monthly_api_usage(conn, source=chosen_source)
            row = conn.execute("SELECT COUNT(*) FROM listing_episodes WHERE status = 'active'").fetchone()
            active_total = int(row[0]) if row else 0
            run_ids = [s.run_id for s in (primary_summary, fallback_summary) if s is not None]
            highlights = collect_pull_highlights(conn, run_ids)
        except Exception:
            pass
        finally:
            conn.close()

        if notify_override is not False:
            notif_ctx = PullNotificationContext(
                primary_source=chosen_source,
                scope=scope,
                started_at=started_dt.strftime("%Y-%m-%d %H:%M:%S %Z"),
                finished_at=finished_dt.strftime("%Y-%m-%d %H:%M:%S %Z"),
                duration_seconds=duration_seconds,
                primary_summary=primary_summary,
                fallback_summary=fallback_summary,
                monthly_usage=monthly_usage,
                monthly_cap=cap,
                active_listings_total=active_total,
                error_message=top_error,
                new_samples=highlights.get("new_samples", []),
                new_total_unique=highlights.get("new_total_unique", 0),
                price_change_samples=highlights.get("price_change_samples", []),
                price_change_total_unique=highlights.get("price_change_total_unique", 0),
                closed_samples=highlights.get("closed_samples", []),
                closed_total_unique=highlights.get("closed_total_unique", 0),
                active_samples=highlights.get("active_samples", []),
                market_snapshot=highlights.get("market_snapshot"),
            )
            sent, mail_err = send_pull_notification(
                cfg.email,
                notif_ctx,
                force=(notify_override is True),
            )
            if sent:
                click.echo(f"Email summary sent to {', '.join(cfg.email.to_addresses)}.")
            elif mail_err:
                click.echo(f"Warning: failed to send summary email: {mail_err}", err=True)


@main.command("import-file")
@click.argument("file_path", type=click.Path(exists=True, dir_okay=False))
@click.option("--source", default="csv_import", show_default=True, help="Source tag stored in DB.")
@click.option("--scope", default="manual_import", show_default=True, help="Query scope label for reconciliation.")
@click.option("--observed-date", default=None, help="Override observation date (YYYY-MM-DD or ISO timestamp).")
@click.option("--reconcile/--no-reconcile", default=False, show_default=True, help="Reconcile unseen active listings in this scope.")
@click.option("--property-type-filter", default=None, help="Optional pipe-delimited filter (e.g. 'Single Family|Townhouse').")
@click.pass_context
def import_file(
    ctx: click.Context,
    file_path: str,
    source: str,
    scope: str,
    observed_date: str | None,
    reconcile: bool,
    property_type_filter: str | None,
) -> None:
    """Import rental listings from a local CSV or JSON file."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    p = Path(file_path)
    if p.suffix.lower() == ".json":
        records = load_listings_from_json(p, source=source, property_type_filter=property_type_filter)
    else:
        records = load_listings_from_csv(p, source=source, property_type_filter=property_type_filter)

    obs_iso = None
    if observed_date:
        obs_iso = observed_date if "T" in observed_date else f"{observed_date}T12:00:00Z"

    summary = ingest_records(
        conn,
        records,
        source=source,
        query_scope=scope,
        params={"file": p.name, "property_type_filter": property_type_filter},
        observed_at=obs_iso,
        reconcile_missing=reconcile,
        off_market_grace_runs=cfg.off_market_grace_runs,
        relist_gap_days=cfg.relist_gap_days,
    )
    conn.close()
    click.echo(
        f"Imported {p.name} as run #{summary.run_id} — fetched: {summary.records_fetched}, "
        f"new props: {summary.new_properties}, new eps: {summary.new_episodes}, "
        f"updated: {summary.updated_episodes}, price changes: {summary.price_changes}, "
        f"closed: {summary.closed_episodes}"
    )


@main.command("import-zori")
@click.argument("file_path", type=str)
@click.option("--metric", default="zori_sfr", show_default=True, help="Benchmark metric label (e.g. zori_sfr, zori_all).")
@click.option("--state", default="CA", show_default=True, help="Filter by 2-letter state code.")
@click.option("--bay-area-only", is_flag=True, help="Keep only SF Bay Area regions.")
@click.pass_context
def import_zori(ctx: click.Context, file_path: str, metric: str, state: str, bay_area_only: bool) -> None:
    """Import Zillow Research Data ZORI CSV (local file path or HTTPS URL) into market_benchmarks."""
    if not file_path.startswith(("https://", "http://")) and not Path(file_path).is_file():
        raise click.ClickException(f"File not found and not an HTTP(S) URL: {file_path}")
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    stats = import_zori_csv(
        conn,
        file_path,
        metric=metric,
        state_filter=state or None,
        bay_area_only=bay_area_only,
    )
    conn.close()
    click.echo(
        f"Imported ZORI [{metric}]: {stats['regions_imported']} regions, {stats['points_upserted']} monthly points."
    )


@main.command("seed-demo")
@click.option("--count", type=int, default=160, show_default=True, help="Number of Peninsula & South Bay SFH/Townhouse homes.")
@click.pass_context
def seed_demo(ctx: click.Context, count: int) -> None:
    """Seed realistic opt-in Peninsula & South Bay SFH/Townhouse 2026 demo data."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    result = seed_demo_data(conn, num_properties=count)
    conn.close()
    click.echo(
        f"Seeded demo data: {result['properties_seeded']} homes across {result['weekly_runs']} weekly runs "
        f"({result['events_recorded']} events, {result['zori_points']} ZORI points)."
    )


@main.command("clear-demo")
@click.pass_context
def clear_demo(ctx: click.Context) -> None:
    """Delete all demo_seed listings, runs, and orphaned properties."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    result = clear_demo_data(conn)
    conn.close()
    click.echo(
        f"Cleared demo data: {result['episodes_deleted']} episodes, {result['properties_deleted']} properties removed."
    )


def _build_filter_from_opts(**kw) -> ListingFilter:
    mode = "all"
    if kw.get("active_from") or kw.get("active_to"):
        mode = "period"
    elif kw.get("status") == "active" and not kw.get("all_history"):
        mode = "current"

    return ListingFilter(
        search=kw.get("search"),
        subregions=list(kw.get("subregion") or []),
        cities=list(kw.get("city") or []),
        zip_codes=list(kw.get("zip_code") or []),
        mode=mode,
        active_from=kw.get("active_from"),
        active_to=kw.get("active_to"),
        min_price=kw.get("min_price"),
        max_price=kw.get("max_price"),
        min_beds=kw.get("beds"),
        min_baths=kw.get("baths"),
        property_types=list(kw.get("property_type") or []),
        min_sqft=kw.get("min_sqft"),
        max_sqft=kw.get("max_sqft"),
        min_lot=kw.get("min_lot"),
        max_lot=kw.get("max_lot"),
        status=kw.get("status") or "all",
        price_drop_only=bool(kw.get("price_drop_only")),
    )


@main.command()
@click.option("--search", default=None)
@click.option("--subregion", multiple=True)
@click.option("--city", multiple=True)
@click.option("--zip", "zip_code", multiple=True)
@click.option("--property-type", multiple=True)
@click.option("--active-from", default=None, help="YYYY-MM-DD start of overlap window.")
@click.option("--active-to", default=None, help="YYYY-MM-DD end of overlap window.")
@click.option("--min-sqft", type=int, default=None)
@click.option("--max-sqft", type=int, default=None)
@click.option("--min-lot", type=int, default=None)
@click.option("--max-lot", type=int, default=None)
@click.option("--beds", type=float, default=None)
@click.option("--baths", type=float, default=None)
@click.option("--min-price", type=float, default=None)
@click.option("--max-price", type=float, default=None)
@click.option("--status", type=click.Choice(["all", "active", "closed"]), default="all")
@click.option("--price-drop-only", is_flag=True)
@click.option("--limit", type=int, default=30, show_default=True)
@click.option("--format", "fmt", type=click.Choice(["table", "csv", "json"]), default="table", show_default=True)
@click.pass_context
def query(ctx: click.Context, limit: int, fmt: str, **opts) -> None:
    """Query historical or active rentals with rich attribute and date filters."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    flt = _build_filter_from_opts(**opts, all_history=True)

    if fmt == "csv":
        click.echo(export_listings_csv(conn, flt), nl=False)
        conn.close()
        return

    res = query_listings(conn, flt, page=1, page_size=limit, include_pins=False)
    conn.close()
    if fmt == "json":
        click.echo(json.dumps(res["items"], indent=2))
        return

    click.echo(f"Matched {res['total']} properties (showing {len(res['items'])}):")
    headers = ["ID", "Rent", "BD/BA", "SqFt", "Lot", "Type", "Status", "City", "ZIP", "Active Window"]
    rows = []
    for it in res["items"]:
        rows.append([
            str(it["property_id"]),
            _fmt_money(it["current_price"]),
            f"{it['bedrooms'] or '-'}/{it['bathrooms'] or '-'}",
            f"{it['square_footage']:,}" if it["square_footage"] else "—",
            f"{it['lot_size']:,}" if it["lot_size"] else "—",
            str(it["property_type"] or "—")[:13],
            it["status"],
            str(it["city"] or "—"),
            str(it["zip_code"] or "—"),
            f"{it['effective_start_date']}..{it['effective_end_date']}",
        ])
    _print_table(headers, rows)


@main.command()
@click.option("--search", default=None)
@click.option("--subregion", multiple=True)
@click.option("--city", multiple=True)
@click.option("--zip", "zip_code", multiple=True)
@click.option("--property-type", multiple=True)
@click.option("--active-from", default=None)
@click.option("--active-to", default=None)
@click.option("--min-sqft", type=int, default=None)
@click.option("--max-sqft", type=int, default=None)
@click.option("--min-lot", type=int, default=None)
@click.option("--max-lot", type=int, default=None)
@click.option("--beds", type=float, default=None)
@click.option("--baths", type=float, default=None)
@click.option("--min-price", type=float, default=None)
@click.option("--max-price", type=float, default=None)
@click.option("--status", type=click.Choice(["all", "active", "closed"]), default="all")
@click.option("--price-drop-only", is_flag=True)
@click.option("--group-by", type=click.Choice(["none", "month", "week", "subregion", "city", "zip_code", "bedrooms", "property_type", "sqft_bucket", "lot_bucket"]), default="city", show_default=True)
@click.pass_context
def stats(ctx: click.Context, group_by: str, **opts) -> None:
    """Compute aggregated statistics and trends for matching rentals."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    flt = _build_filter_from_opts(**opts, all_history=True)
    s = compute_summary(conn, flt)

    rpsf_str = f"${s['median_rent_per_sqft']:.2f}" if s["median_rent_per_sqft"] else "—"
    dom_str = f"{s['median_dom']:.0f}d" if s["median_dom"] is not None else "—"
    click.echo(
        f"Total: {s['total_count']} ({s['active_count']} active, {s['closed_count']} closed) | "
        f"Median Rent: {_fmt_money(s['median_rent'])} (P25 {_fmt_money(s['p25_rent'])} – P75 {_fmt_money(s['p75_rent'])}) | "
        f"Median $/sqft: {rpsf_str} | "
        f"Median DOM: {dom_str} | "
        f"Price Drops: {s['price_drop_count']} ({s['price_drop_pct']}%)"
    )

    if group_by in {"month", "week"}:
        ts = compute_time_series(conn, flt, granularity=group_by)
        headers = ["Period", "Active", "New", "Closed", "Med Rent", "$/sqft", "Drops", "ZORI"]
        rows = [
            [
                t["period"],
                str(t["active_count"]),
                str(t["new_listings"]),
                str(t["closed_listings"]),
                _fmt_money(t["median_rent"]),
                f"${t['median_rent_per_sqft']:.2f}" if t["median_rent_per_sqft"] else "—",
                str(t["price_drop_events"]),
                _fmt_money(t["zori_benchmark"]),
            ]
            for t in ts
        ]
        click.echo("")
        _print_table(headers, rows)
    elif group_by != "none":
        bd = compute_breakdown(conn, flt, group_by=group_by)
        headers = [group_by, "Total", "Active", "Closed", "Med Rent", "$/sqft", "Med Lot", "DOM", "Drop %"]
        rows = [
            [
                b["group"],
                str(b["total_count"]),
                str(b["active_count"]),
                str(b["closed_count"]),
                _fmt_money(b["median_rent"]),
                f"${b['median_rent_per_sqft']:.2f}" if b["median_rent_per_sqft"] else "—",
                f"{b['median_lot_size']:,.0f}" if b["median_lot_size"] else "—",
                f"{b['median_dom']:.0f}d" if b["median_dom"] is not None else "—",
                f"{b['price_drop_pct']}%",
            ]
            for b in bd
        ]
        click.echo("")
        _print_table(headers, rows)
    conn.close()


@main.command()
@click.argument("target")
@click.pass_context
def history(ctx: click.Context, target: str) -> None:
    """Show full listing history and events for a property ID or address query."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)

    pid = None
    if target.isdigit():
        pid = int(target)
    else:
        row = conn.execute(
            "SELECT property_id FROM properties WHERE formatted_address LIKE ? ORDER BY last_seen_at DESC LIMIT 1",
            (f"%{target}%",),
        ).fetchone()
        if row:
            pid = int(row["property_id"])

    if pid is None:
        conn.close()
        raise click.ClickException(f"No property found matching '{target}'.")

    detail = get_property_detail(conn, pid)
    conn.close()
    if detail is None:
        raise click.ClickException(f"Property #{pid} not found.")

    p = detail["property"]
    click.echo(f"#{p['property_id']} — {p['formatted_address']} ({p['subregion']})")
    click.echo(
        f"Type: {p['property_type']} | {p['bedrooms']} BD / {p['bathrooms']} BA | "
        f"{p['square_footage']:,} sqft" if p["square_footage"] else f"Type: {p['property_type']} | {p['bedrooms']} BD / {p['bathrooms']} BA"
    )
    lot_str = f"{p['lot_size']:,} sqft" if p["lot_size"] else "—"
    click.echo(f"Lot: {lot_str} | Built: {p['year_built'] or '—'} | HOA: {_fmt_money(p['hoa_fee'])}")

    click.echo("\nEpisodes:")
    ep_rows = [
        [
            str(e["episode_id"]),
            e["source"],
            e["status"],
            e["effective_start_date"],
            e["effective_end_date"],
            _fmt_money(e["initial_price"]),
            _fmt_money(e["current_price"]),
            str(e["price_drop_count"]),
        ]
        for e in detail["episodes"]
    ]
    _print_table(["EpID", "Source", "Status", "Start", "End", "Initial", "Final", "Drops"], ep_rows)

    click.echo("\nTimeline Events:")
    ev_rows = [
        [
            ev["observed_date"],
            f"Ep#{ev['episode_id']}",
            ev["event_type"],
            _fmt_money(ev["prev_price"]),
            _fmt_money(ev["price"]),
            ev["status"] or "",
        ]
        for ev in detail["events"]
    ]
    _print_table(["Date", "Episode", "Event", "Prev", "Price", "Status"], ev_rows)


@main.command()
@click.pass_context
def quota(ctx: click.Context) -> None:
    """Display monthly API usage (HouseData, RentCast & HomeHarvest) vs. hard caps and recent ingestion runs."""
    cfg = ctx.obj["config"]
    conn = ensure_db(cfg.db_path)
    hd_used = get_monthly_api_usage(conn, source="housedata")
    rc_used = get_monthly_api_usage(conn, source="rentcast")
    hh_used = get_monthly_api_usage(conn, source="homeharvest")
    click.echo(f"HouseData   API usage (current UTC month, free/no-card):   {hd_used} / {cfg.housedata_monthly_cap} (remaining: {max(0, cfg.housedata_monthly_cap - hd_used)})")
    click.echo(f"RentCast    API usage (current UTC month, optional):       {rc_used} / {cfg.rentcast_monthly_cap} (remaining: {max(0, cfg.rentcast_monthly_cap - rc_used)})")
    click.echo(f"HomeHarvest queries   (current UTC month, free fallback):  {hh_used} (no monthly cap)")

    runs = conn.execute(
        """
        SELECT run_id, source, query_scope, substr(started_at, 1, 10) AS day, status,
               api_requests_used, records_fetched, new_episodes, closed_episodes
        FROM ingestion_runs
        ORDER BY run_id DESC
        LIMIT 12
        """
    ).fetchall()
    conn.close()
    rows = [
        [
            str(r["run_id"]),
            r["day"],
            r["source"],
            r["status"],
            str(r["api_requests_used"]),
            str(r["records_fetched"]),
            str(r["new_episodes"]),
            str(r["closed_episodes"]),
            r["query_scope"],
        ]
        for r in runs
    ]
    click.echo("\nRecent runs:")
    _print_table(["ID", "Date", "Source", "Status", "API", "Fetched", "NewEp", "Closed", "Scope"], rows)


@main.command()
@click.argument("sql_query")
@click.pass_context
def sql(ctx: click.Context, sql_query: str) -> None:
    """Execute a read-only SQL query against the SQLite database."""
    cfg = ctx.obj["config"]
    db_file = Path(cfg.db_path)
    if not db_file.exists():
        raise click.ClickException(f"Database does not exist: {db_file}. Run 'rental-tracker init' first.")
    conn = connect_db(db_file, read_only=True)
    try:
        cur = conn.execute(sql_query)
        cols = [d[0] for d in cur.description] if cur.description else []
        fetched = cur.fetchall()
    except sqlite3.Error as exc:
        conn.close()
        raise click.ClickException(f"SQL error: {exc}") from exc
    conn.close()
    if not cols:
        click.echo("(no result set)")
        return
    rows = [["" if r[c] is None else str(r[c]) for c in cols] for r in fetched]
    _print_table(cols, rows)


@main.command("test-email")
@click.pass_context
def test_email(ctx: click.Context) -> None:
    """Send a test summary email using [email] settings from config.toml or env vars."""
    cfg = ctx.obj["config"]
    now_str = datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")
    subject = f"{cfg.email.subject_prefix.strip()} Test email".strip()
    body = (
        "This is a test email from BayRent Archive (rental-tracker).\n\n"
        f"Sent at: {now_str}\n"
        f"SMTP server: {cfg.email.smtp_host}:{cfg.email.smtp_port}\n"
        "If you received this message, pull summary emails are configured correctly.\n"
    )
    try:
        send_email(cfg.email, subject=subject, body=body)
    except EmailConfigError as exc:
        raise click.ClickException(
            f"{exc}. Configure the [email] section in config.toml or RENTAL_TRACKER_SMTP_* / RENTAL_TRACKER_EMAIL_* env vars."
        ) from exc
    except Exception as exc:
        raise click.ClickException(f"Failed to send test email: {type(exc).__name__}: {exc}") from exc

    click.echo(
        f"Test email sent to {', '.join(cfg.email.to_addresses)} "
        f"via {cfg.email.smtp_host}:{cfg.email.smtp_port}."
    )


@main.command()
@click.option("--host", default="127.0.0.1", show_default=True, help="Bind address.")
@click.option("--port", type=int, default=8765, show_default=True, help="Port to serve web UI.")
@click.pass_context
def ui(ctx: click.Context, host: str, port: int) -> None:
    """Launch the local Zillow-style web interface (map + filters + aggregated analytics)."""
    import uvicorn

    from .web.app import create_app

    cfg = ctx.obj["config"]
    app = create_app(
        db_path=cfg.db_path,
        monthly_cap=cfg.housedata_monthly_cap,
        rentcast_cap=cfg.rentcast_monthly_cap,
    )
    click.echo(f"Starting BayRent Archive at http://{host}:{port}  (DB: {cfg.db_path})")
    uvicorn.run(app, host=host, port=port, log_level="info")


if __name__ == "__main__":
    main()
