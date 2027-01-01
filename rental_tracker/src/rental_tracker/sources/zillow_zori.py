"""Importer for official Zillow Research Data ZORI/ZORDI wide-format CSVs."""

from __future__ import annotations

import csv
import io
import re
import sqlite3
import urllib.request
from pathlib import Path

from ..normalize import classify_bay_area_subregion

_DATE_COL_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


def import_zori_csv(
    conn: sqlite3.Connection,
    path_or_text: str | Path,
    metric: str = "zori_sfr",
    source: str = "zillow_zori",
    state_filter: str | None = None,
    bay_area_only: bool = False,
) -> dict[str, int]:
    """Unpivot wide-format Zillow Research CSV date columns into market_benchmarks."""
    if isinstance(path_or_text, str) and path_or_text.startswith(("https://", "http://")):
        req = urllib.request.Request(path_or_text, headers={"User-Agent": "BayRentArchive/0.1"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            text = resp.read().decode("utf-8-sig")
    elif isinstance(path_or_text, Path) or (
        isinstance(path_or_text, str) and "\n" not in path_or_text and Path(path_or_text).is_file()
    ):
        text = Path(path_or_text).read_text(encoding="utf-8-sig")
    else:
        text = str(path_or_text)

    reader = csv.DictReader(io.StringIO(text))
    if not reader.fieldnames:
        return {"regions_imported": 0, "points_upserted": 0}

    date_cols = [c for c in reader.fieldnames if _DATE_COL_RE.match(c.strip())]
    if not date_cols:
        raise ValueError("No YYYY-MM-DD date columns found in ZORI CSV.")

    state_norm = state_filter.strip().upper() if state_filter else None
    regions_seen: set[str] = set()
    points_upserted = 0

    for row in reader:
        region_name = (row.get("RegionName") or "").strip()
        if not region_name:
            continue
        region_type = (row.get("RegionType") or "region").strip().lower()
        row_state = (row.get("State") or row.get("StateName") or "").strip().upper()
        county = (row.get("CountyName") or "").strip()
        city = (row.get("City") or (region_name if region_type == "city" else "")).strip()
        zip_code = region_name if region_type == "zip" else ""

        if state_norm and row_state and row_state != state_norm:
            continue

        if bay_area_only:
            sub = classify_bay_area_subregion(city or region_name, county, zip_code)
            if sub == "Other":
                continue

        regions_seen.add(region_name)
        batch: list[tuple[str, str, str, str, str, str, float]] = []
        for col in date_cols:
            raw_val = (row.get(col) or "").strip()
            if not raw_val:
                continue
            try:
                val = float(raw_val)
            except ValueError:
                continue
            batch.append((source, metric, region_type, region_name, row_state, col.strip(), val))

        if batch:
            conn.executemany(
                """
                INSERT INTO market_benchmarks (
                    source, metric, region_type, region_name, state, period_date, value
                ) VALUES (?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT (source, metric, region_type, region_name, period_date)
                DO UPDATE SET value = excluded.value, state = excluded.state
                """,
                batch,
            )
            points_upserted += len(batch)

    conn.commit()
    return {"regions_imported": len(regions_seen), "points_upserted": points_upserted}
