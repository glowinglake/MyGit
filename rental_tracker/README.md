# BayRent Archive (`rental-tracker`)

An offline-first SQLite home rental listing tracker and **Zillow-style local web explorer** focused on **SF Bay Area Peninsula & South Bay Single Family (SFH) and Townhouse rentals**.

Because public portals like Zillow and Redfin do not provide free historical rental-listing search APIs (and prohibit automated scraping behind bot protection), this tool records sanctioned snapshots into your own local SQLite database with temporal deduplication, price-change tracking, and off-market reconciliation—so you can answer questions like:

> *"How many Single Family rentals between 1,800–2,600 sq ft with a lot ≥ 5,000 sq ft were active in Palo Alto or Mountain View between June and August 2026, and what was the median rent / price-drop rate?"*

---

## Features

- **Zillow-style local web interface (`rental-tracker ui`)**:
  - Sticky search toolbar with 6 dropdown menus: **Time Period** (`Active Now` / `During Period`), **Price**, **Beds & Baths**, **Home Type** (defaulting to Single Family & Townhouse), **Size & Lot** (house sq ft + lot size), and **More** (subregion, status, year built, DOM, price drops only, source).
  - Split-screen workspace: **Interactive Peninsula & South Bay map** (Leaflet + desaturated free OpenStreetMap tiles when online, automatic interactive pure-SVG Bay Area fallback offline) synced bidirectionally with **2-column listing cards**.
  - **Live Aggregated KPI strip** + **Aggregated Results & Trends tab**: pure-SVG Active Inventory / New / Closed chart, Median & Mean Rent Trend with **Zillow ZORI SFR benchmark overlay**, Rent Distribution Histogram, and click-to-drill-down **Group By breakdown table**.
  - **Property History modal**: rent step chart, all listing episodes & events, comparable rentals in SQLite, and collapsible raw JSON snapshot viewer.
- **Temporal SQLite schema (`WAL` mode)**: `ingestion_runs`, `properties`, `listing_episodes`, `listing_events`, SHA-256 deduplicated `raw_snapshots`, `market_benchmarks`, plus `v_listing_episodes_enriched` and `v_dedup_candidates` views.
- **Data sources**:
  1. **HouseData API** (`https://api.housedata.dev` — **default, FREE 1,000 lookups/month, NOT tied to a credit card, hard pause at limit**): Zillow/Redfin/Realtor.com rental listings via one REST API.
  2. **HomeHarvest (`pip install -e ".[homeharvest]"`)** (**automatic fallback, free, no API key/card, no browser**): unofficial Realtor.com HTTP/2 library (`for_rent`, county/city/ZIP queries) invoked automatically when the primary pull fails, is partial, or lacks an API key (disable with `--fallback none`).
  3. **Official Zillow Research Data ZORI CSV** (free forever, no key — macro monthly rent index overlay).
  4. **Generic CSV / JSON local file importer** for MLS/agent exports or spreadsheets.
  5. **Optional RentCast API** (`/v1/listings/rental/long-term`, 50/mo soft limit requiring a card, guarded locally at `45`/mo).
  6. **Opt-in demo seeder** (`source='demo_seed'`) with 160 Peninsula & South Bay SFH/Townhouse rentals across 52 weekly 2026 runs, wipeable anytime.

---

## Setup

```bash
cd rental_tracker
python3 -m pip install -e ".[homeharvest]"   # omit [homeharvest] if you only want API/CSV
rental-tracker init --write-config
```

Or run directly without installing (if `setuptools` isn't installed):

```bash
cd rental_tracker
PYTHONPATH=src python3 -m rental_tracker init --write-config
```

Core dependencies: `click`, `fastapi`, `pydantic`, `python-multipart`, `uvicorn` (plus Python 3.11+ stdlib). Optional fallback extra: `homeharvest>=2.0`.

---

## Free Live Setup: HouseData API (1,000 calls/mo, NO Credit Card)

1. Sign up for a free account at [HouseData](https://housedata.dev) (no credit card required; calls hard-pause at 1,000/month with zero overages).
2. Export your API key (or put it in git-ignored `config.toml` — never commit live keys to a public repo):
   ```bash
   export HOUSEDATA_API_KEY="hd_live_your_key_here"
   ```
3. Preview both primary and fallback plans without consuming quota:
   ```bash
   rental-tracker pull --source housedata --fallback homeharvest --preset peninsula-south-bay --dry-run
   ```
4. Pull Peninsula & South Bay Single Family & Townhouse rentals (falls back to HomeHarvest automatically if HouseData fails or is partial):
   ```bash
   rental-tracker pull --source housedata --fallback homeharvest --preset peninsula-south-bay --max-requests 12
   ```
5. Optional — enrich missing `lot_size` and `year_built` via `/batch` (`/property/facts`, skips homes already complete in SQLite):
   ```bash
   rental-tracker pull --source housedata --preset peninsula-south-bay --enrich-facts --max-requests 40
   ```
6. Optional — query a specific portal via `/v1/search`, or force HomeHarvest directly:
   ```bash
   rental-tracker pull --source housedata --housedata-site redfin --city "Palo Alto" --state CA --max-requests 5
   rental-tracker pull --source homeharvest --preset peninsula-south-bay
   ```

**Quota math (up to 200 listings per `/search/coordinates` call):**
- `peninsula-south-bay` issues 4 overlapping 8.5–9.5 mi circles (north/mid Peninsula + west/south South Bay) filtered to `SingleFamily,Townhome`, deduplicating overlapping border listings in memory before reconciliation.
- Typical full snapshot uses **~4–8 calls**:
  - **Weekly schedule:** ~16–32 calls/month (~3% of free tier).
  - **Daily schedule:** ~120–240 calls/month (still well inside 1,000/mo!).
- Check usage anytime:
  ```bash
  rental-tracker quota
  ```

### Optional Alternative: RentCast API

If you already have a RentCast key (50 calls/mo soft limit, guarded locally at `45`/mo):

```bash
export RENTCAST_API_KEY="your_api_key_here"
rental-tracker pull --source rentcast --fallback homeharvest --preset peninsula-south-bay --max-requests 6
```

### About HomeHarvest Fallback

- Default behavior: `fallback_source = "homeharvest"` in `config.toml` (override via `--fallback none` or `RENTAL_TRACKER_FALLBACK_SOURCE=none`).
- Runs automatically when the primary source is missing its API key, raises/returns HTTP `429`/error, or ends `partial` — saving any partial primary records first without closing existing active listings.
- Uses named county/city presets (`San Mateo County, CA` + `Santa Clara County, CA` for `peninsula-south-bay`) because HomeHarvest does not accept raw lat/lon circles.
- Note: HomeHarvest relies on unofficial Realtor.com endpoints (no key, no browser, free), so coverage in the Peninsula/South Bay is thinner than Zillow/HouseData and Realtor.com can rate-limit or block at any time.

---

## Weekly Automated Pull on macOS (Survives Restarts & Sleep)

The included macOS `launchd` LaunchAgent (`scripts/install_mac_weekly.sh`) is recommended over `cron` because it persists across laptop restarts **and** catches up missed runs after sleep or powered-off Sundays:

```bash
cd rental_tracker
python3 -m venv .venv
.venv/bin/pip install -e ".[homeharvest]"
./scripts/install_mac_weekly.sh --api-key "hd_live_your_key_here" --run-now
```

How restart survival works:
1. **`~/Library/LaunchAgents/com.bayrent.rental-tracker.weekly.plist`** reloads automatically every time you log in after a reboot.
2. **`StartCalendarInterval`** runs every Sunday at 12:00 PM local time (and `launchd` catches up if the Mac was asleep).
3. **`RunAtLoad=true`** triggers `scripts/run_weekly_pull.sh` on every reboot/login, catching up missed powered-off Sundays.
4. **6-day SQLite staleness guard + atomic `mkdir` lock + post-boot DNS wait** inside `scripts/run_weekly_pull.sh` ensure mid-week restarts exit in milliseconds with **0 API calls**, overlapping triggers never collide, and Wi-Fi gets up to 60s to reconnect right after boot.

Check status, logs, or uninstall anytime:
```bash
launchctl print "gui/$(id -u)/com.bayrent.rental-tracker.weekly" | head -n 30
tail -f logs/weekly_pull.log
./scripts/install_mac_weekly.sh --uninstall
```

*(Prefer classic `crontab`? See [cron.example](cron.example) — `crontab` also survives restarts, though it skips runs while the Mac is asleep or off.)*

---

## Optional: Zillow ZORI Historical Benchmark (100% Free Forever)

`import-zori` supports both local CSV files and direct `https://` URLs from [Zillow Research Data](https://www.zillow.com/research/data/). Verified live endpoints:

```bash
# ZIP-level All Homes + Multifamily (closest local Peninsula & South Bay granularity)
rental-tracker import-zori "https://files.zillowstatic.com/research/public_csvs/zori/Zip_zori_uc_sfrcondomfr_sm_month.csv" --metric zori_all --state CA --bay-area-only

# Metro-level Single Family Residence (SFR) rent index
rental-tracker import-zori "https://files.zillowstatic.com/research/public_csvs/zori/Metro_zori_uc_sfr_sm_month.csv" --metric zori_sfr --state CA
```

It automatically appears as the emerald benchmark overlay on the **Rent Trend** chart in the web UI.

---

## Local CSV / JSON Import

```bash
rental-tracker import-file my_exports.csv --source mls_csv --scope "peninsula:SFH+TH" --observed-date 2026-12-31 --property-type-filter "Single Family|Townhouse"
```

---

## Try It Instantly With Sample 2026 Data

```bash
rental-tracker seed-demo --count 160
rental-tracker ui --host 127.0.0.1 --port 8765
```

Then open `http://127.0.0.1:8765` in your browser on your machine. When you are ready to switch to live data only:

```bash
rental-tracker clear-demo
```

---

## CLI Examples

```bash
# How many SFH rentals (1800-2600 sqft, lot >= 5000 sqft) were active in Summer 2026?
rental-tracker query --property-type "Single Family" --min-sqft 1800 --max-sqft 2600 --min-lot 5000 --active-from 2026-06-01 --active-to 2026-08-31

# Monthly trends with ZORI SFR overlay
rental-tracker stats --subregion "Peninsula" --subregion "South Bay" --group-by month

# Breakdown by city or lot size tier
rental-tracker stats --group-by lot_bucket

# Full timeline for one property
rental-tracker history "Middlefield"

# Read-only ad-hoc SQL
rental-tracker sql "SELECT city, COUNT(*) AS n, ROUND(AVG(current_price)) AS avg_rent FROM v_listing_episodes_enriched WHERE status='active' GROUP BY city ORDER BY n DESC"
```

See [cron.example](cron.example) for macOS `launchd`, `crontab`, and Linux systemd timer templates.

---

## Running Tests

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```
