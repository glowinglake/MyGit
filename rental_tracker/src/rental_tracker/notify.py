"""Rich multipart HTML + plain-text SMTP email notifications for rental_tracker pull summaries."""

from __future__ import annotations

import html
import smtplib
import socket
import sqlite3
import ssl
from dataclasses import dataclass, field
from email.message import EmailMessage
from typing import Any

from .analytics import ListingFilter, compute_breakdown, compute_summary
from .config import EmailConfig
from .ingest import RunSummary


class EmailConfigError(ValueError):
    """Raised when required email notification settings are missing or invalid."""


@dataclass
class SampleListing:
    """Compact property row rendered in email sample tables."""

    address: str
    city: str | None = None
    subregion: str | None = None
    property_type: str | None = None
    bedrooms: float | None = None
    bathrooms: float | None = None
    square_footage: int | None = None
    price: float | None = None
    prev_price: float | None = None
    days_on_market: int | None = None
    url: str | None = None
    source: str | None = None


@dataclass
class SubregionStat:
    """Aggregated active market snapshot for one subregion."""

    subregion: str
    active_count: int
    median_rent: float | None
    median_rent_per_sqft: float | None
    median_dom: float | None
    price_drop_pct: float


@dataclass
class MarketSnapshot:
    """Overall active market metrics + subregion breakdown."""

    active_count: int
    median_rent: float | None = None
    p25_rent: float | None = None
    p75_rent: float | None = None
    median_rent_per_sqft: float | None = None
    median_dom: float | None = None
    subregions: list[SubregionStat] = field(default_factory=list)


@dataclass
class PullNotificationContext:
    """Structured summary of one CLI pull invocation (primary + optional fallback)."""

    primary_source: str
    scope: str
    started_at: str
    finished_at: str
    duration_seconds: float
    primary_summary: RunSummary | None = None
    fallback_summary: RunSummary | None = None
    monthly_usage: int | None = None
    monthly_cap: int | None = None
    active_listings_total: int | None = None
    error_message: str | None = None
    new_samples: list[SampleListing] = field(default_factory=list)
    new_total_unique: int = 0
    price_change_samples: list[SampleListing] = field(default_factory=list)
    price_change_total_unique: int = 0
    closed_samples: list[SampleListing] = field(default_factory=list)
    closed_total_unique: int = 0
    active_samples: list[SampleListing] = field(default_factory=list)
    market_snapshot: MarketSnapshot | None = None


def _source_label(source_name: str) -> str:
    val = source_name.lower()
    if val == "housedata":
        return "HouseData"
    if val == "homeharvest":
        return "HomeHarvest"
    if val == "rentcast":
        return "RentCast"
    return source_name


def _truncate(text: str, max_len: int = 80) -> str:
    cleaned = " ".join(text.split())
    if len(cleaned) <= max_len:
        return cleaned
    return cleaned[: max_len - 1].rstrip() + "…"


def _fmt_money(val: float | None) -> str:
    return f"${val:,.0f}" if val is not None else "—"


def _fmt_num(val: float | None) -> str:
    if val is None:
        return "—"
    return str(int(val)) if float(val).is_integer() else f"{val:g}"


def _fmt_bd_ba(beds: float | None, baths: float | None) -> str:
    return f"{_fmt_num(beds)}/{_fmt_num(baths)}"


def _fmt_sqft(sqft: int | None) -> str:
    return f"{sqft:,}" if sqft is not None else "—"


def _fmt_type_short(prop_type: str | None) -> str:
    if not prop_type:
        return "—"
    if prop_type == "Single Family":
        return "SFH"
    if prop_type == "Townhouse":
        return "TH"
    return prop_type


def _fmt_delta(prev_price: float | None, price: float | None) -> tuple[str, str]:
    """Return (formatted delta text, color hex)."""
    if prev_price is None or price is None:
        return "—", "#4b5563"
    diff = price - prev_price
    sign = "+" if diff > 0 else ("-" if diff < 0 else "")
    pct_str = ""
    if prev_price > 0:
        pct = (diff / prev_price) * 100.0
        pct_sign = "+" if pct > 0 else ""
        pct_str = f" ({pct_sign}{pct:.1f}%)"
    color = "#15803d" if diff < 0 else ("#b91c1c" if diff > 0 else "#4b5563")
    return f"{sign}${abs(diff):,.0f}{pct_str}", color


def _safe_http_url(url: str | None) -> str | None:
    if not url:
        return None
    stripped = url.strip()
    if stripped.startswith(("https://", "http://")):
        return stripped
    return None


def _row_to_sample(row: sqlite3.Row, *, price_key: str = "price", prev_price_key: str | None = None) -> SampleListing:
    addr = row["address_line1"] or row["formatted_address"] or "Unknown address"
    line2 = row["address_line2"]
    if line2 and line2.strip() and line2.strip().lower() not in addr.lower():
        addr = f"{addr} {line2.strip()}"
    return SampleListing(
        address=str(addr),
        city=row["city"],
        subregion=row["subregion"],
        property_type=row["property_type"],
        bedrooms=row["bedrooms"],
        bathrooms=row["bathrooms"],
        square_footage=row["square_footage"],
        price=float(row[price_key]) if row[price_key] is not None else None,
        prev_price=float(row[prev_price_key]) if (prev_price_key and row[prev_price_key] is not None) else None,
        days_on_market=int(row["days_on_market"]) if row["days_on_market"] is not None else None,
        url=row["url"],
        source=row["source"],
    )


def _fetch_event_samples(
    conn: sqlite3.Connection,
    run_ids: list[int],
    event_types: tuple[str, ...],
    *,
    order_sql: str,
    limit: int,
) -> tuple[list[SampleListing], int]:
    if not run_ids:
        return [], 0
    rid_ph = ",".join("?" for _ in run_ids)
    ev_ph = ",".join("?" for _ in event_types)
    rows = conn.execute(
        f"""
        SELECT
            ev.property_id,
            p.formatted_address,
            p.address_line1,
            p.address_line2,
            p.city,
            p.subregion,
            p.property_type,
            p.bedrooms,
            p.bathrooms,
            p.square_footage,
            COALESCE(ev.price, e.current_price) AS price,
            ev.prev_price,
            ev.days_on_market,
            e.url,
            e.source
        FROM listing_events ev
        JOIN properties p ON p.property_id = ev.property_id
        JOIN listing_episodes e ON e.episode_id = ev.episode_id
        WHERE ev.run_id IN ({rid_ph})
          AND ev.event_type IN ({ev_ph})
        ORDER BY {order_sql}
        """,
        [*run_ids, *event_types],
    ).fetchall()

    seen_props: set[int] = set()
    samples: list[SampleListing] = []
    for row in rows:
        pid = int(row["property_id"])
        if pid in seen_props:
            continue
        seen_props.add(pid)
        if len(samples) < limit:
            samples.append(
                _row_to_sample(
                    row,
                    price_key="price",
                    prev_price_key="prev_price" if "price_change" in event_types else None,
                )
            )
    return samples, len(seen_props)


def collect_pull_highlights(
    conn: sqlite3.Connection,
    run_ids: list[int],
    *,
    max_samples: int = 6,
) -> dict[str, Any]:
    """Query active market snapshot and concrete sample listings for a completed pull."""
    market_snapshot: MarketSnapshot | None = None
    active_flt = ListingFilter(status="active", exclude_demo=True)
    summary = compute_summary(conn, active_flt)
    if summary["active_count"] > 0:
        bd = compute_breakdown(conn, active_flt, group_by="subregion")
        subregions = [
            SubregionStat(
                subregion=str(item["group"]),
                active_count=int(item["active_count"]),
                median_rent=item["median_rent"],
                median_rent_per_sqft=item["median_rent_per_sqft"],
                median_dom=item["median_dom"],
                price_drop_pct=float(item["price_drop_pct"]),
            )
            for item in bd
        ]
        market_snapshot = MarketSnapshot(
            active_count=int(summary["active_count"]),
            median_rent=summary["median_rent"],
            p25_rent=summary["p25_rent"],
            p75_rent=summary["p75_rent"],
            median_rent_per_sqft=summary["median_rent_per_sqft"],
            median_dom=summary["median_dom"],
            subregions=subregions,
        )

    new_samples, new_total = _fetch_event_samples(
        conn,
        run_ids,
        ("first_seen", "relisted"),
        order_sql="COALESCE(ev.price, e.current_price, 0) DESC, p.city ASC, p.address_line1 ASC",
        limit=max_samples,
    )
    price_samples, price_total = _fetch_event_samples(
        conn,
        run_ids,
        ("price_change",),
        order_sql="ABS(COALESCE(ev.price, 0) - COALESCE(ev.prev_price, 0)) DESC, p.city ASC",
        limit=max_samples,
    )
    closed_samples, closed_total = _fetch_event_samples(
        conn,
        run_ids,
        ("closed",),
        order_sql="COALESCE(ev.price, e.current_price, 0) DESC, p.city ASC",
        limit=min(5, max_samples),
    )

    active_samples: list[SampleListing] = []
    if not new_samples and not price_samples:
        rows = conn.execute(
            """
            SELECT
                property_id,
                formatted_address,
                address_line1,
                address_line2,
                city,
                subregion,
                property_type,
                bedrooms,
                bathrooms,
                square_footage,
                current_price AS price,
                days_on_market,
                url,
                source
            FROM v_listing_episodes_enriched
            WHERE status = 'active'
              AND source != 'demo_seed'
            ORDER BY effective_start_date DESC, COALESCE(current_price, 0) DESC
            LIMIT 25
            """
        ).fetchall()
        seen: set[int] = set()
        for row in rows:
            pid = int(row["property_id"])
            if pid in seen:
                continue
            seen.add(pid)
            active_samples.append(_row_to_sample(row, price_key="price"))
            if len(active_samples) >= min(5, max_samples):
                break

    return {
        "new_samples": new_samples,
        "new_total_unique": new_total,
        "price_change_samples": price_samples,
        "price_change_total_unique": price_total,
        "closed_samples": closed_samples,
        "closed_total_unique": closed_total,
        "active_samples": active_samples,
        "market_snapshot": market_snapshot,
    }


def determine_overall_status(ctx: PullNotificationContext) -> str:
    """Collapse primary/fallback run states into one human-readable overall status."""
    if ctx.primary_summary and ctx.primary_summary.status == "success":
        return "SUCCESS"
    if ctx.fallback_summary and ctx.fallback_summary.status == "success":
        return "SUCCESS (fallback)"
    if (ctx.primary_summary and ctx.primary_summary.status == "partial") or (
        ctx.fallback_summary and ctx.fallback_summary.status == "partial"
    ):
        return "PARTIAL"
    return "FAILED"


def _status_badge_style(overall: str) -> tuple[str, str]:
    """Return (background_color, text_color) for status badge."""
    if overall == "SUCCESS":
        return "#dcfce7", "#166534"
    if overall == "SUCCESS (fallback)" or overall == "PARTIAL":
        return "#fef3c7", "#92400e"
    return "#fee2e2", "#991b1b"


def _build_subject(ctx: PullNotificationContext, subject_prefix: str = "[BayRent]") -> str:
    overall = determine_overall_status(ctx)
    primary_label = _source_label(ctx.primary_source)
    prefix = subject_prefix.strip()
    head = f"{prefix} Pull {overall}" if prefix else f"Pull {overall}"

    if overall == "SUCCESS" and ctx.primary_summary is not None:
        s = ctx.primary_summary
        return (
            f"{head} ({primary_label}) — "
            f"{s.records_fetched} fetched, {s.new_episodes} new, {s.price_changes} price changes"
        )
    if overall == "SUCCESS (fallback)" and ctx.fallback_summary is not None:
        fb = ctx.fallback_summary
        return (
            f"{head} ({primary_label} -> {_source_label(fb.source)}) — "
            f"{fb.records_fetched} fetched, {fb.new_episodes} new, {fb.price_changes} price changes"
        )
    if overall == "PARTIAL":
        parts: list[str] = []
        if ctx.primary_summary is not None:
            parts.append(f"{primary_label} {ctx.primary_summary.records_fetched} fetched")
        if ctx.fallback_summary is not None:
            parts.append(f"{_source_label(ctx.fallback_summary.source)} {ctx.fallback_summary.records_fetched} fetched")
        detail = ", ".join(parts) if parts else _truncate(ctx.error_message or "incomplete pull")
        return f"{head} ({detail})"

    err = ctx.error_message
    if not err and ctx.fallback_summary and ctx.fallback_summary.error_message:
        err = ctx.fallback_summary.error_message
    if not err and ctx.primary_summary and ctx.primary_summary.error_message:
        err = ctx.primary_summary.error_message
    err_snip = _truncate(err) if err else "see logs"
    return f"{head} ({primary_label}) — {err_snip}"


def _format_text_table(headers: list[str], rows: list[list[str]]) -> list[str]:
    if not rows:
        return []
    widths = [len(h) for h in headers]
    for r in rows:
        for i, cell in enumerate(r):
            widths[i] = max(widths[i], len(cell))
    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    return [fmt.format(*headers), fmt.format(*["-" * w for w in widths]), *[fmt.format(*r) for r in rows]]


def _collect_run_rows(ctx: PullNotificationContext) -> list[tuple[str, RunSummary]]:
    runs: list[tuple[str, RunSummary]] = []
    if ctx.primary_summary is not None:
        runs.append(("Primary", ctx.primary_summary))
    if ctx.fallback_summary is not None:
        runs.append(("Fallback", ctx.fallback_summary))
    return runs


def _collect_error_notes(ctx: PullNotificationContext) -> list[str]:
    notes: list[str] = []
    seen: set[str] = set()
    for role, summary in _collect_run_rows(ctx):
        if summary.error_message:
            cleaned = summary.error_message.strip()
            if cleaned and cleaned not in seen:
                notes.append(f"{role} ({_source_label(summary.source)}): {cleaned}")
                seen.add(cleaned)
    if ctx.error_message:
        cleaned = ctx.error_message.strip()
        if cleaned and cleaned not in seen:
            notes.append(cleaned)
    return notes


def _kpi_values(ctx: PullNotificationContext) -> dict[str, tuple[str, str]]:
    active_val = (
        str(ctx.market_snapshot.active_count)
        if ctx.market_snapshot is not None
        else (str(ctx.active_listings_total) if ctx.active_listings_total is not None else "—")
    )
    if ctx.market_snapshot is not None and ctx.market_snapshot.median_rent is not None:
        med_rent = _fmt_money(ctx.market_snapshot.median_rent)
        p25 = _fmt_money(ctx.market_snapshot.p25_rent)
        p75 = _fmt_money(ctx.market_snapshot.p75_rent)
        med_sub = f"IQR {p25}–{p75}"
    else:
        med_rent = "—"
        med_sub = "No active data"

    new_count = (
        ctx.new_total_unique
        if ctx.new_total_unique > 0
        else sum(s.new_episodes for _, s in _collect_run_rows(ctx))
    )
    price_count = (
        ctx.price_change_total_unique
        if ctx.price_change_total_unique > 0
        else sum(s.price_changes for _, s in _collect_run_rows(ctx))
    )

    if ctx.monthly_usage is not None and ctx.monthly_cap is not None:
        quota_val = f"{ctx.monthly_usage}/{ctx.monthly_cap}"
        quota_sub = f"{max(0, ctx.monthly_cap - ctx.monthly_usage)} left"
    elif ctx.monthly_usage is not None:
        quota_val = str(ctx.monthly_usage)
        quota_sub = "used this month"
    else:
        quota_val = "—"
        quota_sub = ""

    return {
        "active": (active_val, "in database"),
        "median_rent": (med_rent, med_sub),
        "new": (str(new_count), "new listings"),
        "price_changes": (str(price_count), "price changes"),
        "quota": (quota_val, quota_sub),
    }


def format_pull_email(
    ctx: PullNotificationContext,
    subject_prefix: str = "[BayRent]",
) -> tuple[str, str]:
    """Return (subject, plain_text_body) for a pull notification."""
    overall = determine_overall_status(ctx)
    subject = _build_subject(ctx, subject_prefix=subject_prefix)
    hostname = socket.gethostname()
    kpis = _kpi_values(ctx)

    lines = [
        f"BayRent Archive — Data Pull {overall}",
        "=" * 48,
        f"Scope:    {ctx.scope}",
        f"Started:  {ctx.started_at}",
        f"Finished: {ctx.finished_at} ({ctx.duration_seconds:.1f}s)",
        f"Host:     {hostname}",
        f"Active:   {kpis['active'][0]} | Median Rent: {kpis['median_rent'][0]} ({kpis['median_rent'][1]}) | "
        f"New: {kpis['new'][0]} | Price Changes: {kpis['price_changes'][0]} | Quota: {kpis['quota'][0]}",
    ]

    notes = _collect_error_notes(ctx)
    if notes:
        lines.append("")
        lines.append("Notes / Errors:")
        for n in notes:
            lines.append(f"  - {n}")

    runs = _collect_run_rows(ctx)
    if runs:
        lines.append("")
        lines.append("Run Breakdown:")
        run_rows = [
            [
                role,
                _source_label(s.source),
                s.status.upper(),
                f"#{s.run_id}",
                str(s.api_requests_used),
                str(s.records_fetched),
                str(s.records_deduped),
                str(s.new_episodes),
                str(s.price_changes),
                str(s.closed_episodes),
            ]
            for role, s in runs
        ]
        lines.extend(
            _format_text_table(
                ["Role", "Source", "Status", "Run", "API", "Fetched", "Deduped", "New", "Price Δ", "Closed"],
                run_rows,
            )
        )

    if ctx.market_snapshot and ctx.market_snapshot.subregions:
        lines.append("")
        lines.append("Active Market Snapshot by Subregion:")
        sub_rows = [
            [
                sr.subregion,
                str(sr.active_count),
                _fmt_money(sr.median_rent),
                f"${sr.median_rent_per_sqft:.2f}" if sr.median_rent_per_sqft is not None else "—",
                f"{sr.median_dom:.0f}d" if sr.median_dom is not None else "—",
                f"{sr.price_drop_pct:.0f}%",
            ]
            for sr in ctx.market_snapshot.subregions
        ]
        lines.extend(
            _format_text_table(
                ["Subregion", "Active", "Med Rent", "$/sqft", "Med DOM", "Drops"],
                sub_rows,
            )
        )

    if ctx.new_samples:
        total = ctx.new_total_unique or len(ctx.new_samples)
        lines.append("")
        lines.append(f"New Listings (showing {len(ctx.new_samples)} of {total}):")
        new_rows = [
            [
                it.address,
                it.city or "—",
                _fmt_type_short(it.property_type),
                _fmt_bd_ba(it.bedrooms, it.bathrooms),
                _fmt_sqft(it.square_footage),
                _fmt_money(it.price),
            ]
            for it in ctx.new_samples
        ]
        lines.extend(_format_text_table(["Address", "City", "Type", "BD/BA", "SqFt", "Rent"], new_rows))

    if ctx.price_change_samples:
        total = ctx.price_change_total_unique or len(ctx.price_change_samples)
        lines.append("")
        lines.append(f"Price Changes (showing {len(ctx.price_change_samples)} of {total}):")
        pc_rows = [
            [
                it.address,
                it.city or "—",
                f"{_fmt_money(it.prev_price)} -> {_fmt_money(it.price)}",
                _fmt_delta(it.prev_price, it.price)[0],
                _fmt_bd_ba(it.bedrooms, it.bathrooms),
                _fmt_sqft(it.square_footage),
            ]
            for it in ctx.price_change_samples
        ]
        lines.extend(_format_text_table(["Address", "City", "Old -> New", "Delta", "BD/BA", "SqFt"], pc_rows))

    if ctx.closed_samples:
        total = ctx.closed_total_unique or len(ctx.closed_samples)
        lines.append("")
        lines.append(f"Closed / Off-Market (showing {len(ctx.closed_samples)} of {total}):")
        cl_rows = [
            [
                it.address,
                it.city or "—",
                _fmt_money(it.price),
                f"{it.days_on_market}d" if it.days_on_market is not None else "—",
                _fmt_bd_ba(it.bedrooms, it.bathrooms),
            ]
            for it in ctx.closed_samples
        ]
        lines.extend(_format_text_table(["Address", "City", "Last Rent", "DOM", "BD/BA"], cl_rows))

    if ctx.active_samples and not ctx.new_samples and not ctx.price_change_samples:
        lines.append("")
        lines.append(f"Recent Active Listings (sample of {len(ctx.active_samples)}):")
        act_rows = [
            [
                it.address,
                it.city or "—",
                _fmt_type_short(it.property_type),
                _fmt_bd_ba(it.bedrooms, it.bathrooms),
                _fmt_sqft(it.square_footage),
                _fmt_money(it.price),
            ]
            for it in ctx.active_samples
        ]
        lines.extend(_format_text_table(["Address", "City", "Type", "BD/BA", "SqFt", "Rent"], act_rows))

    body = "\n".join(lines) + "\n"
    return subject, body


def _html_address_cell(item: SampleListing) -> str:
    label = html.escape(item.address)
    safe_url = _safe_http_url(item.url)
    if safe_url:
        return (
            f'<a href="{html.escape(safe_url, quote=True)}" '
            f'style="color:#1d4ed8;text-decoration:none;font-weight:500;">{label}</a>'
        )
    return f'<span style="color:#111827;font-weight:500;">{label}</span>'


def _html_table(headers: list[tuple[str, str]], rows_html: list[str]) -> str:
    th_cells = "".join(
        f'<th align="{align}" style="padding:8px 10px;font-size:11px;text-transform:uppercase;'
        f'letter-spacing:0.04em;color:#6b7280;border-bottom:1px solid #e5e7eb;background:#f9fafb;white-space:nowrap;">'
        f"{html.escape(label)}</th>"
        for label, align in headers
    )
    return (
        '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" '
        'style="border-collapse:collapse;border:1px solid #e5e7eb;border-radius:6px;overflow:hidden;font-size:13px;">'
        f"<thead><tr>{th_cells}</tr></thead>"
        f"<tbody>{''.join(rows_html)}</tbody>"
        "</table>"
    )


def _html_section(title: str, subtitle: str | None, table_html: str) -> str:
    sub_html = (
        f' <span style="font-size:12px;font-weight:400;color:#6b7280;">{html.escape(subtitle)}</span>'
        if subtitle
        else ""
    )
    return (
        '<div style="margin-top:20px;">'
        f'<h2 style="margin:0 0 8px 0;font-size:14px;font-weight:600;color:#111827;">{html.escape(title)}{sub_html}</h2>'
        f"{table_html}"
        "</div>"
    )


def format_pull_email_html(
    ctx: PullNotificationContext,
    subject_prefix: str = "[BayRent]",
) -> str:
    """Render a clean, mobile-friendly inline-CSS HTML email for a pull notification."""
    overall = determine_overall_status(ctx)
    badge_bg, badge_fg = _status_badge_style(overall)
    hostname = socket.gethostname()
    kpis = _kpi_values(ctx)
    prefix_clean = subject_prefix.strip()
    brand_title = f"{prefix_clean} Weekly Pull Summary" if prefix_clean else "Weekly Pull Summary"

    td_style = "padding:8px 10px;border-bottom:1px solid #f3f4f6;color:#1f2937;vertical-align:top;"

    # KPI cards
    kpi_items = [
        ("Active", kpis["active"][0], kpis["active"][1]),
        ("Median Rent", kpis["median_rent"][0], kpis["median_rent"][1]),
        ("New", kpis["new"][0], kpis["new"][1]),
        ("Price Changes", kpis["price_changes"][0], kpis["price_changes"][1]),
        ("Quota", kpis["quota"][0], kpis["quota"][1]),
    ]
    kpi_cells = []
    for label, value, sub in kpi_items:
        sub_html = f'<div style="font-size:11px;color:#6b7280;margin-top:2px;">{html.escape(sub)}</div>' if sub else ""
        kpi_cells.append(
            '<td width="20%" style="padding:0 4px;vertical-align:top;">'
            '<div style="border:1px solid #e5e7eb;border-radius:8px;padding:10px 8px;background:#ffffff;text-align:center;">'
            f'<div style="font-size:11px;color:#6b7280;text-transform:uppercase;letter-spacing:0.03em;">{html.escape(label)}</div>'
            f'<div style="font-size:17px;font-weight:700;color:#111827;margin-top:3px;">{html.escape(value)}</div>'
            f"{sub_html}</div></td>"
        )
    kpi_html = (
        '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" '
        'style="border-collapse:collapse;margin:16px -4px 4px -4px;"><tr>'
        + "".join(kpi_cells)
        + "</tr></table>"
    )

    # Error / Warning box
    notes = _collect_error_notes(ctx)
    notes_html = ""
    if notes:
        items_li = "".join(f'<li style="margin:2px 0;">{html.escape(n)}</li>' for n in notes)
        box_bg, box_border, box_fg = (
            ("#fef2f2", "#fecaca", "#991b1b") if overall == "FAILED" else ("#fffbeb", "#fde68a", "#92400e")
        )
        notes_html = (
            f'<div style="margin-top:16px;padding:10px 14px;background:{box_bg};border:1px solid {box_border};'
            f'border-radius:6px;color:{box_fg};font-size:13px;">'
            '<div style="font-weight:600;margin-bottom:4px;">Notes / Errors</div>'
            f'<ul style="margin:0;padding-left:18px;">{items_li}</ul></div>'
        )

    sections: list[str] = []

    # Run breakdown table
    runs = _collect_run_rows(ctx)
    if runs:
        run_rows_html = []
        for idx, (role, s) in enumerate(runs):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            st_bg, st_fg = _status_badge_style(s.status.upper())
            run_rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}">{html.escape(role)}</td>'
                f'<td style="{td_style}">{html.escape(_source_label(s.source))}</td>'
                f'<td style="{td_style}"><span style="display:inline-block;padding:2px 7px;border-radius:999px;'
                f'font-size:11px;font-weight:600;background:{st_bg};color:{st_fg};">{html.escape(s.status.upper())}</span></td>'
                f'<td align="right" style="{td_style}">#{s.run_id}</td>'
                f'<td align="right" style="{td_style}">{s.api_requests_used}</td>'
                f'<td align="right" style="{td_style}">{s.records_fetched}</td>'
                f'<td align="right" style="{td_style}">{s.records_deduped}</td>'
                f'<td align="right" style="{td_style}">{s.new_episodes}</td>'
                f'<td align="right" style="{td_style}">{s.price_changes}</td>'
                f'<td align="right" style="{td_style}">{s.closed_episodes}</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "Run Breakdown",
                None,
                _html_table(
                    [
                        ("Role", "left"),
                        ("Source", "left"),
                        ("Status", "left"),
                        ("Run", "right"),
                        ("API", "right"),
                        ("Fetched", "right"),
                        ("Deduped", "right"),
                        ("New", "right"),
                        ("Price Δ", "right"),
                        ("Closed", "right"),
                    ],
                    run_rows_html,
                ),
            )
        )

    # Market snapshot by subregion
    if ctx.market_snapshot and ctx.market_snapshot.subregions:
        sub_rows_html = []
        for idx, sr in enumerate(ctx.market_snapshot.subregions):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            rpsf = f"${sr.median_rent_per_sqft:.2f}" if sr.median_rent_per_sqft is not None else "—"
            dom = f"{sr.median_dom:.0f}d" if sr.median_dom is not None else "—"
            sub_rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}font-weight:500;">{html.escape(sr.subregion)}</td>'
                f'<td align="right" style="{td_style}">{sr.active_count}</td>'
                f'<td align="right" style="{td_style}">{html.escape(_fmt_money(sr.median_rent))}</td>'
                f'<td align="right" style="{td_style}">{html.escape(rpsf)}</td>'
                f'<td align="right" style="{td_style}">{html.escape(dom)}</td>'
                f'<td align="right" style="{td_style}">{sr.price_drop_pct:.0f}%</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "Active Market Snapshot by Subregion",
                None,
                _html_table(
                    [
                        ("Subregion", "left"),
                        ("Active", "right"),
                        ("Med Rent", "right"),
                        ("$/sqft", "right"),
                        ("Med DOM", "right"),
                        ("Price Drops", "right"),
                    ],
                    sub_rows_html,
                ),
            )
        )

    # New listings sample table
    if ctx.new_samples:
        total = ctx.new_total_unique or len(ctx.new_samples)
        rows_html = []
        for idx, it in enumerate(ctx.new_samples):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}">{_html_address_cell(it)}</td>'
                f'<td style="{td_style}">{html.escape(it.city or "—")}</td>'
                f'<td style="{td_style}white-space:nowrap;">{html.escape(_fmt_type_short(it.property_type))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_bd_ba(it.bedrooms, it.bathrooms))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_sqft(it.square_footage))}</td>'
                f'<td align="right" style="{td_style}font-weight:600;white-space:nowrap;">{html.escape(_fmt_money(it.price))}</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "New Listings",
                f"Showing {len(ctx.new_samples)} of {total}",
                _html_table(
                    [
                        ("Address", "left"),
                        ("City", "left"),
                        ("Type", "left"),
                        ("BD/BA", "right"),
                        ("SqFt", "right"),
                        ("Rent", "right"),
                    ],
                    rows_html,
                ),
            )
        )

    # Price changes sample table
    if ctx.price_change_samples:
        total = ctx.price_change_total_unique or len(ctx.price_change_samples)
        rows_html = []
        for idx, it in enumerate(ctx.price_change_samples):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            delta_text, delta_color = _fmt_delta(it.prev_price, it.price)
            rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}">{_html_address_cell(it)}</td>'
                f'<td style="{td_style}">{html.escape(it.city or "—")}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_money(it.prev_price))} &rarr; '
                f'<strong>{html.escape(_fmt_money(it.price))}</strong></td>'
                f'<td align="right" style="padding:8px 10px;border-bottom:1px solid #f3f4f6;vertical-align:top;'
                f'font-weight:600;color:{delta_color};white-space:nowrap;">'
                f"{html.escape(delta_text)}</td>"
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_bd_ba(it.bedrooms, it.bathrooms))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_sqft(it.square_footage))}</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "Price Changes",
                f"Showing {len(ctx.price_change_samples)} of {total}",
                _html_table(
                    [
                        ("Address", "left"),
                        ("City", "left"),
                        ("Old → New", "right"),
                        ("Delta", "right"),
                        ("BD/BA", "right"),
                        ("SqFt", "right"),
                    ],
                    rows_html,
                ),
            )
        )

    # Closed listings sample table
    if ctx.closed_samples:
        total = ctx.closed_total_unique or len(ctx.closed_samples)
        rows_html = []
        for idx, it in enumerate(ctx.closed_samples):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            dom = f"{it.days_on_market}d" if it.days_on_market is not None else "—"
            rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}">{_html_address_cell(it)}</td>'
                f'<td style="{td_style}">{html.escape(it.city or "—")}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_money(it.price))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(dom)}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_bd_ba(it.bedrooms, it.bathrooms))}</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "Closed / Off-Market",
                f"Showing {len(ctx.closed_samples)} of {total}",
                _html_table(
                    [
                        ("Address", "left"),
                        ("City", "left"),
                        ("Last Rent", "right"),
                        ("DOM", "right"),
                        ("BD/BA", "right"),
                    ],
                    rows_html,
                ),
            )
        )

    # Fallback sample of recent active listings when no new/changed events occurred
    if ctx.active_samples and not ctx.new_samples and not ctx.price_change_samples:
        rows_html = []
        for idx, it in enumerate(ctx.active_samples):
            bg = "#ffffff" if idx % 2 == 0 else "#f9fafb"
            rows_html.append(
                f'<tr style="background:{bg};">'
                f'<td style="{td_style}">{_html_address_cell(it)}</td>'
                f'<td style="{td_style}">{html.escape(it.city or "—")}</td>'
                f'<td style="{td_style}white-space:nowrap;">{html.escape(_fmt_type_short(it.property_type))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_bd_ba(it.bedrooms, it.bathrooms))}</td>'
                f'<td align="right" style="{td_style}white-space:nowrap;">{html.escape(_fmt_sqft(it.square_footage))}</td>'
                f'<td align="right" style="{td_style}font-weight:600;white-space:nowrap;">{html.escape(_fmt_money(it.price))}</td>'
                "</tr>"
            )
        sections.append(
            _html_section(
                "Recent Active Listings",
                f"Sample of {len(ctx.active_samples)} (no new listings or price changes this run)",
                _html_table(
                    [
                        ("Address", "left"),
                        ("City", "left"),
                        ("Type", "left"),
                        ("BD/BA", "right"),
                        ("SqFt", "right"),
                        ("Rent", "right"),
                    ],
                    rows_html,
                ),
            )
        )

    return (
        "<!doctype html><html><body style=\"margin:0;padding:16px;background:#f3f4f6;"
        "font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif;\">"
        '<div style="max-width:680px;margin:0 auto;background:#ffffff;border:1px solid #e5e7eb;'
        'border-radius:10px;padding:20px 22px;">'
        '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" style="border-collapse:collapse;">'
        "<tr>"
        f'<td style="vertical-align:middle;"><h1 style="margin:0;font-size:18px;font-weight:700;color:#111827;">'
        f"{html.escape(brand_title)}</h1>"
        f'<div style="font-size:12px;color:#6b7280;margin-top:4px;">Scope: {html.escape(ctx.scope)}</div></td>'
        '<td align="right" style="vertical-align:middle;white-space:nowrap;">'
        f'<span style="display:inline-block;padding:5px 12px;border-radius:999px;font-size:12px;font-weight:700;'
        f'background:{badge_bg};color:{badge_fg};">{html.escape(overall)}</span>'
        "</td></tr></table>"
        f"{kpi_html}"
        f"{notes_html}"
        f"{''.join(sections)}"
        '<div style="margin-top:22px;padding-top:12px;border-top:1px solid #e5e7eb;font-size:11px;color:#6b7280;">'
        f"Started: {html.escape(ctx.started_at)} &nbsp;|&nbsp; "
        f"Finished: {html.escape(ctx.finished_at)} ({ctx.duration_seconds:.1f}s) &nbsp;|&nbsp; "
        f"Host: {html.escape(hostname)}"
        "</div></div></body></html>"
    )


def send_email(
    email_cfg: EmailConfig,
    *,
    subject: str,
    body: str,
    html_body: str | None = None,
) -> None:
    """Send a plain-text (or multipart HTML + plain-text) email using SMTP (STARTTLS or SSL)."""
    missing = email_cfg.missing_fields()
    if missing:
        raise EmailConfigError(f"Incomplete email config; missing: {', '.join(missing)}")

    assert email_cfg.smtp_host is not None
    sender = email_cfg.resolved_from
    assert sender is not None

    msg = EmailMessage()
    msg["From"] = sender
    msg["To"] = ", ".join(email_cfg.to_addresses)
    msg["Subject"] = subject
    msg.set_content(body, charset="utf-8")
    if html_body:
        msg.add_alternative(html_body, subtype="html", charset="utf-8")

    ssl_context = ssl.create_default_context()
    use_ssl = email_cfg.use_ssl or email_cfg.smtp_port == 465

    if use_ssl:
        with smtplib.SMTP_SSL(
            email_cfg.smtp_host,
            email_cfg.smtp_port,
            timeout=email_cfg.timeout_seconds,
            context=ssl_context,
        ) as server:
            server.ehlo()
            if email_cfg.smtp_username:
                server.login(email_cfg.smtp_username, email_cfg.smtp_password or "")
            server.send_message(msg)
    else:
        with smtplib.SMTP(
            email_cfg.smtp_host,
            email_cfg.smtp_port,
            timeout=email_cfg.timeout_seconds,
        ) as server:
            server.ehlo()
            server.starttls(context=ssl_context)
            server.ehlo()
            if email_cfg.smtp_username:
                server.login(email_cfg.smtp_username, email_cfg.smtp_password or "")
            server.send_message(msg)


def send_pull_notification(
    email_cfg: EmailConfig,
    ctx: PullNotificationContext,
    *,
    force: bool = False,
) -> tuple[bool, str | None]:
    """Send multipart HTML + plain-text pull summary email if enabled/configured; never raises."""
    if not force and not email_cfg.should_send:
        return False, None

    try:
        subject, text_body = format_pull_email(ctx, subject_prefix=email_cfg.subject_prefix)
        html_body = format_pull_email_html(ctx, subject_prefix=email_cfg.subject_prefix)
        send_email(email_cfg, subject=subject, body=text_body, html_body=html_body)
        return True, None
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"
