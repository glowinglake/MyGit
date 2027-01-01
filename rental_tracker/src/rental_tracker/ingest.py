"""Temporal deduplication, SCD-Type-2 event tracking, and off-market reconciliation."""

from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass
from datetime import date, datetime, timezone
from typing import Any, Iterable

from .normalize import (
    build_canonical_address_key,
    classify_bay_area_subregion,
    compute_payload_hash,
    extract_and_normalize_address,
    format_display_address,
    normalize_iso_date,
    normalize_property_type,
    normalize_zip,
)
from .sources.base import ListingRecord


@dataclass
class RunSummary:
    """Outcome statistics from one ingestion run."""

    run_id: int
    source: str
    query_scope: str
    status: str
    api_requests_used: int
    records_fetched: int
    records_deduped: int
    new_properties: int
    new_episodes: int
    updated_episodes: int
    price_changes: int
    closed_episodes: int
    snapshots_saved: int
    error_message: str | None = None


_TRACKED_ATTRS = (
    "bedrooms",
    "bathrooms",
    "square_footage",
    "lot_size",
    "year_built",
    "hoa_fee",
    "property_type",
)


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _parse_date(date_str: str | None) -> date | None:
    if not date_str:
        return None
    try:
        return date.fromisoformat(date_str[:10])
    except ValueError:
        return None


def _normalize_status(raw: str | None, removed_date: str | None) -> str:
    if removed_date:
        return "closed"
    val = (raw or "active").strip().lower()
    if val in {"inactive", "closed", "off market", "off-market", "leased", "rented", "removed", "expired"}:
        return "closed"
    return "active"


def _compute_dom(listed_date: str | None, first_seen: str, end_date: str) -> int:
    start = _parse_date(listed_date) or _parse_date(first_seen)
    end = _parse_date(end_date)
    if start and end:
        return max(0, (end - start).days)
    return 0


def _dedupe_incoming_records(records: Iterable[ListingRecord]) -> list[tuple[str, ListingRecord]]:
    """Deduplicate incoming batch in-memory by canonical address key (handles overlapping pull circles)."""
    deduped: dict[str, ListingRecord] = {}
    order: list[str] = []

    for rec in records:
        if not rec.address_line1:
            continue
        key = build_canonical_address_key(
            rec.address_line1,
            rec.address_line2,
            rec.city,
            rec.state,
            rec.zip_code,
        )
        if not key:
            continue

        existing = deduped.get(key)
        if existing is None:
            deduped[key] = rec
            order.append(key)
        else:
            # Prefer record with newer last_seen_date, or active status, or more non-null fields
            existing_seen = normalize_iso_date(existing.last_seen_date) or ""
            rec_seen = normalize_iso_date(rec.last_seen_date) or ""
            existing_score = (
                existing_seen,
                1 if _normalize_status(existing.status, existing.removed_date) == "active" else 0,
                sum(1 for f in (existing.price, existing.square_footage, existing.lot_size, existing.latitude, existing.source_listing_id) if f is not None),
            )
            rec_score = (
                rec_seen,
                1 if _normalize_status(rec.status, rec.removed_date) == "active" else 0,
                sum(1 for f in (rec.price, rec.square_footage, rec.lot_size, rec.latitude, rec.source_listing_id) if f is not None),
            )
            if rec_score > existing_score:
                deduped[key] = rec

    return [(k, deduped[k]) for k in order]


def ingest_records(
    conn: sqlite3.Connection,
    records: Iterable[ListingRecord],
    source: str,
    query_scope: str,
    params: dict[str, Any] | None = None,
    observed_at: str | None = None,
    reconcile_missing: bool = True,
    off_market_grace_runs: int = 2,
    relist_gap_days: int = 30,
    api_requests_used: int = 0,
    run_status: str = "success",
    error_message: str | None = None,
) -> RunSummary:
    """Ingest a batch of ListingRecord objects with temporal deduplication and event logging."""
    obs_iso = observed_at or _utc_now_iso()
    obs_date = normalize_iso_date(obs_iso) or datetime.now(timezone.utc).strftime("%Y-%m-%d")
    raw_list = list(records)
    deduped = _dedupe_incoming_records(raw_list)

    cur = conn.execute(
        """
        INSERT INTO ingestion_runs (
            source, query_scope, params_json, started_at, status,
            api_requests_used, records_fetched, error_message
        ) VALUES (?, ?, ?, ?, 'running', ?, ?, ?)
        """,
        (
            source,
            query_scope,
            json.dumps(params or {}, sort_keys=True),
            obs_iso,
            int(api_requests_used),
            len(raw_list),
            error_message,
        ),
    )
    run_id = int(cur.lastrowid)

    new_properties = 0
    new_episodes = 0
    updated_episodes = 0
    price_changes = 0
    closed_episodes = 0
    snapshots_saved = 0
    seen_active_episode_ids: set[int] = set()

    for canonical_key, rec in deduped:
        norm_line1, norm_unit = extract_and_normalize_address(rec.address_line1, rec.address_line2)
        clean_zip = normalize_zip(rec.zip_code)
        prop_type = normalize_property_type(rec.property_type)
        subregion = classify_bay_area_subregion(rec.city, rec.county, clean_zip)
        display_addr = format_display_address(
            rec.address_line1,
            rec.address_line2 or (norm_unit if norm_unit else None),
            rec.city,
            rec.state,
            clean_zip,
            fallback=rec.formatted_address,
        )
        line2_store = rec.address_line2.strip() if rec.address_line2 and rec.address_line2.strip() else (norm_unit or None)

        # Upsert canonical property without clobbering existing non-null values with None
        prop_row = conn.execute(
            "SELECT * FROM properties WHERE canonical_address_key = ?",
            (canonical_key,),
        ).fetchone()

        if prop_row is None:
            pcur = conn.execute(
                """
                INSERT INTO properties (
                    canonical_address_key, formatted_address, address_line1, address_line2,
                    city, state, zip_code, county, subregion, neighborhood,
                    latitude, longitude, property_type, bedrooms, bathrooms,
                    square_footage, lot_size, year_built, hoa_fee, first_seen_at, last_seen_at
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    canonical_key,
                    display_addr,
                    rec.address_line1.strip() or norm_line1,
                    line2_store,
                    rec.city.strip() if rec.city else None,
                    rec.state.strip().upper()[:2] if rec.state else None,
                    clean_zip or None,
                    rec.county.strip() if rec.county else None,
                    subregion,
                    rec.neighborhood.strip() if rec.neighborhood else None,
                    rec.latitude,
                    rec.longitude,
                    prop_type,
                    rec.bedrooms,
                    rec.bathrooms,
                    rec.square_footage,
                    rec.lot_size,
                    rec.year_built,
                    rec.hoa_fee,
                    obs_iso,
                    obs_iso,
                ),
            )
            property_id = int(pcur.lastrowid)
            new_properties += 1
        else:
            property_id = int(prop_row["property_id"])
            attr_diff: dict[str, Any] = {}
            for attr in _TRACKED_ATTRS:
                incoming_val = prop_type if attr == "property_type" else getattr(rec, attr)
                if incoming_val is not None and prop_row[attr] is not None and incoming_val != prop_row[attr]:
                    attr_diff[attr] = {"old": prop_row[attr], "new": incoming_val}

            conn.execute(
                """
                UPDATE properties SET
                    formatted_address = COALESCE(?, formatted_address),
                    address_line2 = COALESCE(?, address_line2),
                    city = COALESCE(?, city),
                    state = COALESCE(?, state),
                    zip_code = COALESCE(?, zip_code),
                    county = COALESCE(?, county),
                    subregion = CASE WHEN ? != 'Other' THEN ? ELSE subregion END,
                    neighborhood = COALESCE(?, neighborhood),
                    latitude = COALESCE(?, latitude),
                    longitude = COALESCE(?, longitude),
                    property_type = CASE WHEN ? IS NOT NULL AND ? != 'Other' THEN ? ELSE property_type END,
                    bedrooms = COALESCE(?, bedrooms),
                    bathrooms = COALESCE(?, bathrooms),
                    square_footage = COALESCE(?, square_footage),
                    lot_size = COALESCE(?, lot_size),
                    year_built = COALESCE(?, year_built),
                    hoa_fee = COALESCE(?, hoa_fee),
                    last_seen_at = ?
                WHERE property_id = ?
                """,
                (
                    display_addr or None,
                    line2_store,
                    rec.city.strip() if rec.city else None,
                    rec.state.strip().upper()[:2] if rec.state else None,
                    clean_zip or None,
                    rec.county.strip() if rec.county else None,
                    subregion,
                    subregion,
                    rec.neighborhood.strip() if rec.neighborhood else None,
                    rec.latitude,
                    rec.longitude,
                    prop_type if rec.property_type else None,
                    prop_type,
                    prop_type,
                    rec.bedrooms,
                    rec.bathrooms,
                    rec.square_footage,
                    rec.lot_size,
                    rec.year_built,
                    rec.hoa_fee,
                    obs_iso,
                    property_id,
                ),
            )
            # Save attribute_change later once episode_id is resolved
            rec_attr_diff = attr_diff
        if prop_row is None:
            rec_attr_diff = {}

        listed_date = normalize_iso_date(rec.listed_date)
        removed_date = normalize_iso_date(rec.removed_date)
        rec_last_seen = normalize_iso_date(rec.last_seen_date) or obs_date
        rec_status = _normalize_status(rec.status, removed_date)

        payload_dict = rec.raw_payload if rec.raw_payload else {
            "source_listing_id": rec.source_listing_id,
            "address": display_addr,
            "price": rec.price,
            "status": rec_status,
            "bedrooms": rec.bedrooms,
            "bathrooms": rec.bathrooms,
            "square_footage": rec.square_footage,
            "lot_size": rec.lot_size,
        }
        payload_hash = compute_payload_hash(payload_dict)

        # Tier 1 match: (source, source_listing_id)
        episode = None
        if rec.source_listing_id:
            episode = conn.execute(
                """
                SELECT * FROM listing_episodes
                WHERE source = ? AND source_listing_id = ?
                ORDER BY CASE WHEN status = 'active' THEN 0 ELSE 1 END, last_seen_date DESC, episode_id DESC
                LIMIT 1
                """,
                (source, rec.source_listing_id),
            ).fetchone()

        # Tier 2 match: active episode for same (property_id, source)
        if episode is None:
            episode = conn.execute(
                """
                SELECT * FROM listing_episodes
                WHERE property_id = ? AND source = ? AND status = 'active'
                ORDER BY last_seen_date DESC, episode_id DESC
                LIMIT 1
                """,
                (property_id, source),
            ).fetchone()

        # Check closed episode for relist-gap decision
        is_relist = False
        if episode is None:
            last_closed = conn.execute(
                """
                SELECT * FROM listing_episodes
                WHERE property_id = ? AND source = ? AND status = 'closed'
                ORDER BY COALESCE(closed_date, last_seen_date) DESC, episode_id DESC
                LIMIT 1
                """,
                (property_id, source),
            ).fetchone()
            if last_closed is not None:
                prev_end = _parse_date(last_closed["closed_date"] or last_closed["last_seen_date"])
                cur_obs = _parse_date(obs_date)
                gap = (cur_obs - prev_end).days if (prev_end and cur_obs) else 9999
                if gap <= relist_gap_days:
                    episode = last_closed
                else:
                    is_relist = True
        elif episode["status"] == "closed" and rec_status == "active":
            prev_end = _parse_date(episode["closed_date"] or episode["last_seen_date"])
            cur_obs = _parse_date(obs_date)
            gap = (cur_obs - prev_end).days if (prev_end and cur_obs) else 9999
            if gap > relist_gap_days:
                episode = None
                is_relist = True

        effective_last_seen = max(obs_date, rec_last_seen) if rec_status == "active" else (removed_date or rec_last_seen)
        dom_val = rec.days_on_market
        if dom_val is None:
            dom_val = _compute_dom(listed_date, obs_date, effective_last_seen)

        if episode is None:
            closed_dt = (removed_date or obs_date) if rec_status == "closed" else None
            ecur = conn.execute(
                """
                INSERT INTO listing_episodes (
                    property_id, source, source_listing_id, query_scope, status,
                    listed_date, first_seen_date, last_seen_date, closed_date, missed_runs,
                    initial_price, current_price, min_price, max_price,
                    price_drop_count, total_price_change,
                    listing_type, url, agent_name, office_name, mls_name, mls_number,
                    last_payload_hash, updated_at
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, 0, ?, ?, ?, ?, 0, 0, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    property_id,
                    source,
                    rec.source_listing_id,
                    query_scope,
                    rec_status,
                    listed_date,
                    obs_date,
                    effective_last_seen,
                    closed_dt,
                    rec.price,
                    rec.price,
                    rec.price,
                    rec.price,
                    rec.listing_type,
                    rec.url,
                    rec.agent_name,
                    rec.office_name,
                    rec.mls_name,
                    rec.mls_number,
                    payload_hash,
                    obs_iso,
                ),
            )
            episode_id = int(ecur.lastrowid)
            new_episodes += 1

            event_type = "relisted" if is_relist else "first_seen"
            conn.execute(
                """
                INSERT INTO listing_events (
                    episode_id, property_id, run_id, observed_at, observed_date,
                    event_type, price, prev_price, status, days_on_market, diff_json
                ) VALUES (?, ?, ?, ?, ?, ?, ?, NULL, ?, ?, ?)
                """,
                (
                    episode_id,
                    property_id,
                    run_id,
                    obs_iso,
                    obs_date,
                    event_type,
                    rec.price,
                    rec_status,
                    dom_val,
                    json.dumps({"source_listing_id": rec.source_listing_id}) if rec.source_listing_id else None,
                ),
            )

            conn.execute(
                """
                INSERT INTO raw_snapshots (
                    run_id, property_id, episode_id, source, source_listing_id,
                    observed_at, payload_hash, payload_json
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    run_id,
                    property_id,
                    episode_id,
                    source,
                    rec.source_listing_id,
                    obs_iso,
                    payload_hash,
                    json.dumps(payload_dict, sort_keys=True, default=str),
                ),
            )
            snapshots_saved += 1
            if rec_status == "active":
                seen_active_episode_ids.add(episode_id)
            else:
                closed_episodes += 1
        else:
            episode_id = int(episode["episode_id"])
            updated_episodes += 1
            prev_price = episode["current_price"]
            prev_status = episode["status"]
            new_price = rec.price if rec.price is not None else prev_price

            init_price = episode["initial_price"] if episode["initial_price"] is not None else new_price
            min_price = episode["min_price"]
            max_price = episode["max_price"]
            if new_price is not None:
                min_price = min(min_price, new_price) if min_price is not None else new_price
                max_price = max(max_price, new_price) if max_price is not None else new_price

            drop_count = int(episode["price_drop_count"] or 0)
            if prev_price is not None and new_price is not None and abs(new_price - prev_price) >= 0.01:
                if new_price < prev_price:
                    drop_count += 1
                price_changes += 1
                conn.execute(
                    """
                    INSERT INTO listing_events (
                        episode_id, property_id, run_id, observed_at, observed_date,
                        event_type, price, prev_price, status, days_on_market, diff_json
                    ) VALUES (?, ?, ?, ?, ?, 'price_change', ?, ?, ?, ?, ?)
                    """,
                    (
                        episode_id,
                        property_id,
                        run_id,
                        obs_iso,
                        obs_date,
                        new_price,
                        prev_price,
                        rec_status,
                        dom_val,
                        json.dumps({"delta": round(new_price - prev_price, 2)}),
                    ),
                )

            total_price_change = (
                round(new_price - init_price, 2)
                if (new_price is not None and init_price is not None)
                else 0.0
            )

            closed_dt = episode["closed_date"]
            if rec_status == "closed" and prev_status != "closed":
                closed_dt = removed_date or obs_date
                closed_episodes += 1
                conn.execute(
                    """
                    INSERT INTO listing_events (
                        episode_id, property_id, run_id, observed_at, observed_date,
                        event_type, price, prev_price, status, days_on_market, diff_json
                    ) VALUES (?, ?, ?, ?, ?, 'closed', ?, ?, 'closed', ?, ?)
                    """,
                    (
                        episode_id,
                        property_id,
                        run_id,
                        obs_iso,
                        obs_date,
                        new_price,
                        prev_price,
                        dom_val,
                        json.dumps({"reason": "source_reported_inactive"}),
                    ),
                )
            elif rec_status == "active" and prev_status == "closed":
                closed_dt = None
                conn.execute(
                    """
                    INSERT INTO listing_events (
                        episode_id, property_id, run_id, observed_at, observed_date,
                        event_type, price, prev_price, status, days_on_market, diff_json
                    ) VALUES (?, ?, ?, ?, ?, 'status_change', ?, ?, 'active', ?, ?)
                    """,
                    (
                        episode_id,
                        property_id,
                        run_id,
                        obs_iso,
                        obs_date,
                        new_price,
                        prev_price,
                        dom_val,
                        json.dumps({"from": prev_status, "to": "active", "reason": "reappeared_within_gap"}),
                    ),
                )

            if rec_attr_diff:
                conn.execute(
                    """
                    INSERT INTO listing_events (
                        episode_id, property_id, run_id, observed_at, observed_date,
                        event_type, price, prev_price, status, days_on_market, diff_json
                    ) VALUES (?, ?, ?, ?, ?, 'attribute_change', ?, ?, ?, ?, ?)
                    """,
                    (
                        episode_id,
                        property_id,
                        run_id,
                        obs_iso,
                        obs_date,
                        new_price,
                        prev_price,
                        rec_status,
                        dom_val,
                        json.dumps(rec_attr_diff, sort_keys=True),
                    ),
                )

            conn.execute(
                """
                UPDATE listing_episodes SET
                    source_listing_id = COALESCE(?, source_listing_id),
                    query_scope = ?,
                    status = ?,
                    listed_date = COALESCE(listed_date, ?),
                    last_seen_date = CASE WHEN ? > last_seen_date THEN ? ELSE last_seen_date END,
                    closed_date = ?,
                    missed_runs = 0,
                    initial_price = ?,
                    current_price = ?,
                    min_price = ?,
                    max_price = ?,
                    price_drop_count = ?,
                    total_price_change = ?,
                    listing_type = COALESCE(?, listing_type),
                    url = COALESCE(?, url),
                    agent_name = COALESCE(?, agent_name),
                    office_name = COALESCE(?, office_name),
                    mls_name = COALESCE(?, mls_name),
                    mls_number = COALESCE(?, mls_number),
                    last_payload_hash = ?,
                    updated_at = ?
                WHERE episode_id = ?
                """,
                (
                    rec.source_listing_id,
                    query_scope,
                    rec_status,
                    listed_date,
                    effective_last_seen,
                    effective_last_seen,
                    closed_dt,
                    init_price,
                    new_price,
                    min_price,
                    max_price,
                    drop_count,
                    total_price_change,
                    rec.listing_type,
                    rec.url,
                    rec.agent_name,
                    rec.office_name,
                    rec.mls_name,
                    rec.mls_number,
                    payload_hash,
                    obs_iso,
                    episode_id,
                ),
            )

            if payload_hash != episode["last_payload_hash"]:
                conn.execute(
                    """
                    INSERT INTO raw_snapshots (
                        run_id, property_id, episode_id, source, source_listing_id,
                        observed_at, payload_hash, payload_json
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        run_id,
                        property_id,
                        episode_id,
                        source,
                        rec.source_listing_id,
                        obs_iso,
                        payload_hash,
                        json.dumps(payload_dict, sort_keys=True, default=str),
                    ),
                )
                snapshots_saved += 1

            if rec_status == "active":
                seen_active_episode_ids.add(episode_id)

    # Safe off-market reconciliation: ONLY on full successful runs for the exact (source, query_scope)
    if reconcile_missing and run_status == "success":
        active_in_scope = conn.execute(
            """
            SELECT episode_id, property_id, listed_date, first_seen_date, last_seen_date, current_price, missed_runs
            FROM listing_episodes
            WHERE source = ? AND query_scope = ? AND status = 'active'
            """,
            (source, query_scope),
        ).fetchall()

        for row in active_in_scope:
            eid = int(row["episode_id"])
            if eid in seen_active_episode_ids:
                continue
            new_missed = int(row["missed_runs"] or 0) + 1
            if new_missed >= off_market_grace_runs:
                dom_val = _compute_dom(row["listed_date"], row["first_seen_date"], obs_date)
                conn.execute(
                    """
                    UPDATE listing_episodes
                    SET status = 'closed',
                        closed_date = ?,
                        missed_runs = ?,
                        updated_at = ?
                    WHERE episode_id = ?
                    """,
                    (obs_date, new_missed, obs_iso, eid),
                )
                conn.execute(
                    """
                    INSERT INTO listing_events (
                        episode_id, property_id, run_id, observed_at, observed_date,
                        event_type, price, prev_price, status, days_on_market, diff_json
                    ) VALUES (?, ?, ?, ?, ?, 'closed', ?, ?, 'closed', ?, ?)
                    """,
                    (
                        eid,
                        int(row["property_id"]),
                        run_id,
                        obs_iso,
                        obs_date,
                        row["current_price"],
                        row["current_price"],
                        dom_val,
                        json.dumps({"reason": "missing_from_runs", "missed_runs": new_missed}),
                    ),
                )
                closed_episodes += 1
            else:
                conn.execute(
                    """
                    UPDATE listing_episodes
                    SET missed_runs = ?, updated_at = ?
                    WHERE episode_id = ?
                    """,
                    (new_missed, obs_iso, eid),
                )

    conn.execute(
        """
        UPDATE ingestion_runs SET
            finished_at = ?,
            status = ?,
            new_properties = ?,
            new_episodes = ?,
            updated_episodes = ?,
            closed_episodes = ?,
            error_message = ?
        WHERE run_id = ?
        """,
        (
            _utc_now_iso(),
            run_status,
            new_properties,
            new_episodes,
            updated_episodes,
            closed_episodes,
            error_message,
            run_id,
        ),
    )
    conn.commit()

    return RunSummary(
        run_id=run_id,
        source=source,
        query_scope=query_scope,
        status=run_status,
        api_requests_used=int(api_requests_used),
        records_fetched=len(raw_list),
        records_deduped=len(deduped),
        new_properties=new_properties,
        new_episodes=new_episodes,
        updated_episodes=updated_episodes,
        price_changes=price_changes,
        closed_episodes=closed_episodes,
        snapshots_saved=snapshots_saved,
        error_message=error_message,
    )
