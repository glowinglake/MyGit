"""SQLite temporal database schema, views, and connection helpers."""

from __future__ import annotations

import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Union

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS ingestion_runs (
    run_id INTEGER PRIMARY KEY AUTOINCREMENT,
    source TEXT NOT NULL,
    query_scope TEXT NOT NULL,
    params_json TEXT,
    started_at TEXT NOT NULL,
    finished_at TEXT,
    status TEXT NOT NULL CHECK (status IN ('running', 'success', 'partial', 'failed')),
    api_requests_used INTEGER NOT NULL DEFAULT 0,
    records_fetched INTEGER NOT NULL DEFAULT 0,
    new_properties INTEGER NOT NULL DEFAULT 0,
    new_episodes INTEGER NOT NULL DEFAULT 0,
    updated_episodes INTEGER NOT NULL DEFAULT 0,
    closed_episodes INTEGER NOT NULL DEFAULT 0,
    error_message TEXT
);

CREATE TABLE IF NOT EXISTS properties (
    property_id INTEGER PRIMARY KEY AUTOINCREMENT,
    canonical_address_key TEXT NOT NULL UNIQUE,
    formatted_address TEXT NOT NULL,
    address_line1 TEXT NOT NULL,
    address_line2 TEXT,
    city TEXT,
    state TEXT,
    zip_code TEXT,
    county TEXT,
    subregion TEXT,
    neighborhood TEXT,
    latitude REAL,
    longitude REAL,
    property_type TEXT,
    bedrooms REAL,
    bathrooms REAL,
    square_footage INTEGER,
    lot_size INTEGER,
    year_built INTEGER,
    hoa_fee REAL,
    first_seen_at TEXT NOT NULL,
    last_seen_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS listing_episodes (
    episode_id INTEGER PRIMARY KEY AUTOINCREMENT,
    property_id INTEGER NOT NULL REFERENCES properties(property_id) ON DELETE CASCADE,
    source TEXT NOT NULL,
    source_listing_id TEXT,
    query_scope TEXT NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('active', 'closed')),
    listed_date TEXT,
    first_seen_date TEXT NOT NULL,
    last_seen_date TEXT NOT NULL,
    closed_date TEXT,
    missed_runs INTEGER NOT NULL DEFAULT 0,
    initial_price REAL,
    current_price REAL,
    min_price REAL,
    max_price REAL,
    price_drop_count INTEGER NOT NULL DEFAULT 0,
    total_price_change REAL NOT NULL DEFAULT 0,
    listing_type TEXT,
    url TEXT,
    agent_name TEXT,
    office_name TEXT,
    mls_name TEXT,
    mls_number TEXT,
    last_payload_hash TEXT,
    updated_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS listing_events (
    event_id INTEGER PRIMARY KEY AUTOINCREMENT,
    episode_id INTEGER NOT NULL REFERENCES listing_episodes(episode_id) ON DELETE CASCADE,
    property_id INTEGER NOT NULL REFERENCES properties(property_id) ON DELETE CASCADE,
    run_id INTEGER REFERENCES ingestion_runs(run_id) ON DELETE SET NULL,
    observed_at TEXT NOT NULL,
    observed_date TEXT NOT NULL,
    event_type TEXT NOT NULL CHECK (
        event_type IN ('first_seen', 'price_change', 'status_change', 'attribute_change', 'closed', 'relisted')
    ),
    price REAL,
    prev_price REAL,
    status TEXT,
    days_on_market INTEGER,
    diff_json TEXT
);

CREATE TABLE IF NOT EXISTS raw_snapshots (
    snapshot_id INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id INTEGER REFERENCES ingestion_runs(run_id) ON DELETE SET NULL,
    property_id INTEGER NOT NULL REFERENCES properties(property_id) ON DELETE CASCADE,
    episode_id INTEGER NOT NULL REFERENCES listing_episodes(episode_id) ON DELETE CASCADE,
    source TEXT NOT NULL,
    source_listing_id TEXT,
    observed_at TEXT NOT NULL,
    payload_hash TEXT NOT NULL,
    payload_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS market_benchmarks (
    benchmark_id INTEGER PRIMARY KEY AUTOINCREMENT,
    source TEXT NOT NULL,
    metric TEXT NOT NULL,
    region_type TEXT NOT NULL,
    region_name TEXT NOT NULL,
    state TEXT,
    period_date TEXT NOT NULL,
    value REAL NOT NULL,
    UNIQUE (source, metric, region_type, region_name, period_date)
);

-- Indexes for fast temporal, spatial, and attribute filtering
CREATE INDEX IF NOT EXISTS idx_runs_source_started
    ON ingestion_runs(source, started_at);
CREATE INDEX IF NOT EXISTS idx_runs_scope_status
    ON ingestion_runs(source, query_scope, status, finished_at);

CREATE INDEX IF NOT EXISTS idx_properties_location
    ON properties(city, state, zip_code);
CREATE INDEX IF NOT EXISTS idx_properties_subregion
    ON properties(subregion);
CREATE INDEX IF NOT EXISTS idx_properties_dims
    ON properties(property_type, bedrooms, square_footage, lot_size);
CREATE INDEX IF NOT EXISTS idx_properties_coords
    ON properties(latitude, longitude);

CREATE INDEX IF NOT EXISTS idx_episodes_property
    ON listing_episodes(property_id, source, status);
CREATE INDEX IF NOT EXISTS idx_episodes_source_listing
    ON listing_episodes(source, source_listing_id);
CREATE INDEX IF NOT EXISTS idx_episodes_scope_status
    ON listing_episodes(source, query_scope, status);
CREATE INDEX IF NOT EXISTS idx_episodes_dates
    ON listing_episodes(listed_date, first_seen_date, closed_date, last_seen_date);
CREATE INDEX IF NOT EXISTS idx_episodes_price
    ON listing_episodes(current_price, status);

CREATE INDEX IF NOT EXISTS idx_events_episode_date
    ON listing_events(episode_id, observed_date);
CREATE INDEX IF NOT EXISTS idx_events_property_date
    ON listing_events(property_id, observed_date);
CREATE INDEX IF NOT EXISTS idx_events_type_date
    ON listing_events(event_type, observed_date);

CREATE INDEX IF NOT EXISTS idx_snapshots_episode_hash
    ON raw_snapshots(episode_id, payload_hash);

CREATE INDEX IF NOT EXISTS idx_benchmarks_lookup
    ON market_benchmarks(source, metric, region_type, region_name, period_date);

-- Enriched read view joining listing episodes with canonical properties
DROP VIEW IF EXISTS v_listing_episodes_enriched;
CREATE VIEW v_listing_episodes_enriched AS
SELECT
    e.episode_id,
    e.property_id,
    p.canonical_address_key,
    p.formatted_address,
    p.address_line1,
    p.address_line2,
    p.city,
    p.state,
    p.zip_code,
    p.county,
    p.subregion,
    p.neighborhood,
    p.latitude,
    p.longitude,
    p.property_type,
    p.bedrooms,
    p.bathrooms,
    p.square_footage,
    p.lot_size,
    p.year_built,
    p.hoa_fee,
    e.source,
    e.source_listing_id,
    e.query_scope,
    e.status,
    e.listed_date,
    e.first_seen_date,
    e.last_seen_date,
    e.closed_date,
    COALESCE(e.listed_date, e.first_seen_date) AS effective_start_date,
    COALESCE(e.closed_date, e.last_seen_date) AS effective_end_date,
    e.missed_runs,
    e.initial_price,
    e.current_price,
    e.min_price,
    e.max_price,
    e.price_drop_count,
    e.total_price_change,
    CASE WHEN e.price_drop_count > 0 THEN 1 ELSE 0 END AS had_price_drop,
    CASE
        WHEN p.square_footage IS NOT NULL AND p.square_footage > 0 AND e.current_price IS NOT NULL
        THEN ROUND(CAST(e.current_price AS REAL) / p.square_footage, 2)
        ELSE NULL
    END AS rent_per_sqft,
    CASE
        WHEN CAST(julianday(COALESCE(e.closed_date, e.last_seen_date)) - julianday(COALESCE(e.listed_date, e.first_seen_date)) AS INTEGER) < 0
        THEN 0
        ELSE CAST(julianday(COALESCE(e.closed_date, e.last_seen_date)) - julianday(COALESCE(e.listed_date, e.first_seen_date)) AS INTEGER)
    END AS days_on_market,
    e.listing_type,
    e.url,
    e.agent_name,
    e.office_name,
    e.mls_name,
    e.mls_number,
    e.updated_at
FROM listing_episodes e
JOIN properties p ON p.property_id = e.property_id;

-- Non-destructive near-duplicate review view (~30m lat/lon + matching structural specs)
DROP VIEW IF EXISTS v_dedup_candidates;
CREATE VIEW v_dedup_candidates AS
SELECT
    p1.property_id AS property_id_a,
    p1.formatted_address AS address_a,
    p2.property_id AS property_id_b,
    p2.formatted_address AS address_b,
    p1.city,
    p1.zip_code,
    p1.bedrooms,
    p1.bathrooms,
    p1.square_footage,
    ROUND(ABS(p1.latitude - p2.latitude) * 111000, 1) AS approx_lat_diff_m,
    ROUND(ABS(p1.longitude - p2.longitude) * 88500, 1) AS approx_lon_diff_m
FROM properties p1
JOIN properties p2
    ON p1.property_id < p2.property_id
   AND p1.latitude IS NOT NULL AND p2.latitude IS NOT NULL
   AND p1.longitude IS NOT NULL AND p2.longitude IS NOT NULL
   AND ABS(p1.latitude - p2.latitude) <= 0.00028
   AND ABS(p1.longitude - p2.longitude) <= 0.00035
   AND COALESCE(p1.address_line2, '') = COALESCE(p2.address_line2, '')
   AND COALESCE(p1.bedrooms, -1) = COALESCE(p2.bedrooms, -1)
   AND COALESCE(p1.bathrooms, -1) = COALESCE(p2.bathrooms, -1)
   AND COALESCE(p1.square_footage, -1) = COALESCE(p2.square_footage, -1);
"""


def connect_db(db_path: Union[str, Path], read_only: bool = False) -> sqlite3.Connection:
    """Open a SQLite connection configured for WAL mode and foreign keys."""
    path_str = str(db_path)
    if path_str == ":memory:":
        conn = sqlite3.connect(":memory:", check_same_thread=False)
    elif read_only:
        resolved = Path(path_str).resolve()
        conn = sqlite3.connect(f"file:{resolved}?mode=ro", uri=True, check_same_thread=False)
    else:
        path = Path(path_str)
        path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(str(path), check_same_thread=False)

    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.execute("PRAGMA busy_timeout = 5000;")
    if not read_only and path_str != ":memory:":
        conn.execute("PRAGMA journal_mode = WAL;")
    return conn


def init_db(conn: sqlite3.Connection) -> None:
    """Initialize database tables, indexes, and analytical views idempotently."""
    conn.executescript(SCHEMA_SQL)
    conn.commit()


def ensure_db(db_path: Union[str, Path]) -> sqlite3.Connection:
    """Connect and ensure schema exists."""
    conn = connect_db(db_path)
    init_db(conn)
    return conn


def get_monthly_api_usage(
    conn: sqlite3.Connection,
    source: str = "rentcast",
    year_month: str | None = None,
) -> int:
    """Sum API requests recorded in ingestion_runs for a given YYYY-MM (UTC)."""
    if year_month is None:
        year_month = datetime.now(timezone.utc).strftime("%Y-%m")
    row = conn.execute(
        """
        SELECT COALESCE(SUM(api_requests_used), 0) AS total
        FROM ingestion_runs
        WHERE source = ? AND substr(started_at, 1, 7) = ?
        """,
        (source, year_month),
    ).fetchone()
    return int(row["total"]) if row else 0
