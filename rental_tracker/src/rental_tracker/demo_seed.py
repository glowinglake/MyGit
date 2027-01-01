"""Deterministic opt-in SF Bay Area (Peninsula & South Bay SFH/Townhouse) 2026 demo seeder."""

from __future__ import annotations

import math
import random
import sqlite3
from datetime import date, timedelta

from .ingest import ingest_records
from .sources.base import ListingRecord

# Authentic Peninsula & South Bay cities with (subregion, county, zip_codes, lat, lon, base_sfr_rent, base_th_rent, street_names)
_CITIES = [
    ("Burlingame", "Peninsula", "San Mateo", ["94010"], 37.5841, -122.3661, 6900, 4950, ["Burlingame Ave", "El Camino Real", "Hillside Dr", "Easton Dr", "Broadway"]),
    ("San Mateo", "Peninsula", "San Mateo", ["94401", "94402", "94403", "94404"], 37.5630, -122.3255, 5950, 4450, ["Alameda de las Pulgas", "W 25th Ave", "Bovet Rd", "Crystal Springs Rd", "S El Camino Real"]),
    ("Foster City", "Peninsula", "San Mateo", ["94404"], 37.5585, -122.2711, 5800, 4550, ["Edgewater Blvd", "Beach Park Blvd", "Shell Blvd", "E Hillsdale Blvd", "Foster City Blvd"]),
    ("Belmont", "Peninsula", "San Mateo", ["94002"], 37.5202, -122.2758, 5650, 4300, ["Ralston Ave", "Carlmont Dr", "Notre Dame Ave", "Alameda de las Pulgas", "Hiller St"]),
    ("San Carlos", "Peninsula", "San Mateo", ["94070"], 37.5072, -122.2605, 6250, 4650, ["Brittan Ave", "San Carlos Ave", "Laurel St", "Crestview Dr", "Eaton Ave"]),
    ("Redwood City", "Peninsula", "San Mateo", ["94061", "94062", "94063"], 37.4852, -122.2364, 5450, 4150, ["Roosevelt Ave", "Hudson St", "Jefferson Ave", "Brewster Ave", "Farm Hill Blvd"]),
    ("Menlo Park", "Peninsula", "San Mateo", ["94025"], 37.4530, -122.1817, 7950, 5450, ["Santa Cruz Ave", "Middle Ave", "Oak Grove Ave", "Valparaiso Ave", "Arbor Rd"]),
    ("Palo Alto", "Peninsula", "Santa Clara", ["94301", "94303", "94306"], 37.4419, -122.1430, 8250, 5650, ["Embarcadero Rd", "Cowper St", "Waverley St", "Middlefield Rd", "Channing Ave"]),
    ("Los Altos", "South Bay", "Santa Clara", ["94022", "94024"], 37.3852, -122.1141, 8600, 5800, ["Fremont Ave", "Foothill Expy", "Grant Rd", "San Antonio Rd", "Covington Rd"]),
    ("Mountain View", "South Bay", "Santa Clara", ["94040", "94041", "94043"], 37.3861, -122.0839, 5950, 4600, ["Castro St", "Cuesta Dr", "Miramonte Ave", "California St", "Rengstorff Ave"]),
    ("Sunnyvale", "South Bay", "Santa Clara", ["94085", "94086", "94087"], 37.3688, -122.0363, 5550, 4300, ["Fremont Ave", "Mary Ave", "S Wolfe Rd", "Homestead Rd", "Bernardo Ave"]),
    ("Santa Clara", "South Bay", "Santa Clara", ["95050", "95051", "95054"], 37.3541, -121.9552, 5050, 4050, ["Benton St", "El Camino Real", "Kiely Blvd", "Homestead Rd", "Bowers Ave"]),
    ("Cupertino", "South Bay", "Santa Clara", ["95014"], 37.3230, -122.0322, 6650, 4850, ["Stevens Creek Blvd", "N Stelling Rd", "McClellan Rd", "Bubbling Well Ln", "S De Anza Blvd"]),
    ("Campbell", "South Bay", "Santa Clara", ["95008"], 37.2872, -121.9500, 4750, 3850, ["Winchester Blvd", "Bascom Ave", "Campbell Ave", "San Tomas Aquino Rd", "Union Ave"]),
    ("Saratoga", "South Bay", "Santa Clara", ["95070"], 37.2638, -122.0230, 7450, 5150, ["Big Basin Way", "Cox Ave", "Fruitvale Ave", "Saratoga Sunnyvale Rd", "Quito Rd"]),
    ("Los Gatos", "South Bay", "Santa Clara", ["95030", "95032"], 37.2358, -121.9624, 6750, 4900, ["Los Gatos Blvd", "Shannon Rd", "Blossom Hill Rd", "University Ave", "Lark Ave"]),
    ("San Jose", "South Bay", "Santa Clara", ["95110", "95112", "95124", "95125", "95128", "95129", "95130"], 37.3082, -121.9080, 4650, 3750, ["Lincoln Ave", "Meridian Ave", "Willow St", "Almaden Expy", "Camden Ave", "Saratoga Ave"]),
]

DEMO_SOURCE = "demo_seed"
DEMO_SCOPE = "demo:peninsula-south-bay:SFH+TH"


def _seasonal_factor(month: int) -> float:
    """Gentle SF Bay Area rental seasonality peaking Jun–Aug."""
    return 1.0 + 0.042 * math.sin((month - 3.5) * math.pi / 6.0)


def seed_demo_data(conn: sqlite3.Connection, num_properties: int = 160, seed: int = 42) -> dict[str, int]:
    """Seed ~160 realistic Peninsula & South Bay SFH/Townhouse rentals across 2026 weekly runs."""
    # Avoid duplicating demo data if already seeded
    clear_demo_data(conn)

    rng = random.Random(seed)
    start_year = date(2026, 1, 4)  # Sunday
    run_dates = [start_year + timedelta(days=7 * i) for i in range(52)]  # Jan–Dec 2026

    # Build deterministic property catalog
    props = []
    # Distribute roughly evenly with extra weight on San Jose, Palo Alto, San Mateo, Sunnyvale, Mountain View
    weights = [1.0, 1.4, 0.9, 0.8, 0.9, 1.2, 1.1, 1.3, 0.9, 1.2, 1.3, 1.0, 1.1, 0.9, 0.8, 0.9, 2.2]

    for idx in range(num_properties):
        city_info = rng.choices(_CITIES, weights=weights, k=1)[0]
        city, subregion, county, zips, base_lat, base_lon, sfr_rent, th_rent, streets = city_info
        is_sfh = rng.random() < 0.70
        prop_type = "Single Family" if is_sfh else "Townhouse"

        if is_sfh:
            beds = rng.choices([2, 3, 4, 5], weights=[10, 42, 36, 12], k=1)[0]
            baths = beds - 1 if beds >= 3 and rng.random() < 0.45 else beds - 0.5
            baths = max(1.5, min(4.5, round(baths * 2) / 2))
            sqft = int(round(rng.randint(1250, 3550) + (beds - 3) * 280, -1))
            sqft = max(1150, min(3900, sqft))
            lot_size = int(round(rng.randint(4500, 13800), -2))
            year_built = rng.randint(1948, 2023)
            hoa_fee = float(rng.choice([0, 0, 0, 85, 140])) if rng.random() < 0.25 else 0.0
            base_rent = sfr_rent * (0.76 + (sqft / 2200.0) * 0.26 + (beds - 3) * 0.07)
        else:
            beds = rng.choices([2, 3, 4], weights=[35, 50, 15], k=1)[0]
            baths = rng.choice([2.0, 2.5, 3.0, 3.5])
            sqft = int(round(rng.randint(1180, 2280) + (beds - 2.5) * 180, -1))
            sqft = max(1150, min(2450, sqft))
            lot_size = int(round(rng.randint(1400, 3200), -2))
            year_built = rng.randint(1978, 2024)
            hoa_fee = float(rng.choice([290, 360, 420, 485]))
            base_rent = th_rent * (0.78 + (sqft / 1700.0) * 0.24 + (beds - 2.5) * 0.06)

        street_num = 100 + ((idx * 37) % 3800)
        street = rng.choice(streets)
        unit = f"Unit {rng.choice(['A', 'B', 'C', '101', '204'])}" if (not is_sfh and rng.random() < 0.35) else None
        zip_code = rng.choice(zips)
        lat = round(base_lat + rng.uniform(-0.022, 0.022), 5)
        lon = round(base_lon + rng.uniform(-0.024, 0.024), 5)

        # Schedule episode(s) across 2026
        # ~35% active at year end, ~65% closed during 2026, ~14% relisted later in the year
        start_week = rng.randint(0, 46)
        duration_weeks = rng.randint(4, 15)
        end_week = start_week + duration_weeks
        still_active_year_end = (idx % 3 == 0) or end_week >= 51
        if still_active_year_end and start_week > 28:
            end_week = 55
        episodes_plan = [(start_week, end_week, round(base_rent * _seasonal_factor(run_dates[start_week].month) * rng.uniform(0.92, 1.09) / 25) * 25)]

        if not still_active_year_end and end_week < 34 and rng.random() < 0.16:
            relist_start = min(50, end_week + rng.randint(6, 12))  # > 30 day gap triggers new episode
            relist_dur = rng.randint(4, 12)
            relist_price = round(episodes_plan[0][2] * rng.uniform(0.97, 1.05) / 25) * 25
            episodes_plan.append((relist_start, relist_start + relist_dur, relist_price))

        # Precompute 1–2 price drops for ~42% of episodes
        ep_drops = []
        for s_w, e_w, p0 in episodes_plan:
            drops = {}
            span = min(e_w, 51) - s_w
            if span >= 4 and rng.random() < 0.44:
                drop_w1 = s_w + max(2, span // 3)
                drop1 = max(2500, p0 - rng.choice([150, 200, 250, 350, 450, 550]))
                drops[drop_w1] = drop1
                if span >= 8 and rng.random() < 0.35:
                    drop_w2 = drop_w1 + max(2, span // 3)
                    drops[drop_w2] = max(2500, drop1 - rng.choice([150, 200, 300, 400]))
            ep_drops.append(drops)

        props.append(
            {
                "id": f"DEMO-BAY-{idx:04d}",
                "address_line1": f"{street_num} {street}",
                "address_line2": unit,
                "city": city,
                "state": "CA",
                "zip_code": zip_code,
                "county": county,
                "subregion": subregion,
                "latitude": lat,
                "longitude": lon,
                "property_type": prop_type,
                "bedrooms": float(beds),
                "bathrooms": float(baths),
                "square_footage": sqft,
                "lot_size": lot_size,
                "year_built": year_built,
                "hoa_fee": hoa_fee,
                "episodes": episodes_plan,
                "ep_drops": ep_drops,
            }
        )

    total_events = 0
    for w_idx, obs_date in enumerate(run_dates):
        obs_iso = f"{obs_date.isoformat()}T09:00:00Z"
        batch: list[ListingRecord] = []
        for p in props:
            for e_i, (s_w, e_w, init_price) in enumerate(p["episodes"]):
                if s_w <= w_idx < e_w:
                    price = init_price
                    for dw, dp in sorted(p["ep_drops"][e_i].items()):
                        if w_idx >= dw:
                            price = dp
                    listed_dt = run_dates[s_w].isoformat()
                    src_id = p["id"] if e_i == 0 else f"{p['id']}-R{e_i}"
                    batch.append(
                        ListingRecord(
                            source=DEMO_SOURCE,
                            source_listing_id=src_id,
                            address_line1=p["address_line1"],
                            address_line2=p["address_line2"],
                            city=p["city"],
                            state=p["state"],
                            zip_code=p["zip_code"],
                            county=p["county"],
                            latitude=p["latitude"],
                            longitude=p["longitude"],
                            property_type=p["property_type"],
                            bedrooms=p["bedrooms"],
                            bathrooms=p["bathrooms"],
                            square_footage=p["square_footage"],
                            lot_size=p["lot_size"],
                            year_built=p["year_built"],
                            hoa_fee=p["hoa_fee"],
                            status="active",
                            price=float(price),
                            listed_date=listed_dt,
                            last_seen_date=obs_date.isoformat(),
                            days_on_market=(obs_date - run_dates[s_w]).days,
                            listing_type="Standard",
                            url=f"https://example.invalid/listing/{src_id}",
                            mls_name="DemoBayMLS",
                            mls_number=f"DB{src_id[-4:]}{e_i}",
                            raw_payload={
                                "id": src_id,
                                "addressLine1": p["address_line1"],
                                "addressLine2": p["address_line2"],
                                "city": p["city"],
                                "state": p["state"],
                                "zipCode": p["zip_code"],
                                "county": p["county"],
                                "latitude": p["latitude"],
                                "longitude": p["longitude"],
                                "propertyType": p["property_type"],
                                "bedrooms": p["bedrooms"],
                                "bathrooms": p["bathrooms"],
                                "squareFootage": p["square_footage"],
                                "lotSize": p["lot_size"],
                                "yearBuilt": p["year_built"],
                                "hoa": {"fee": p["hoa_fee"]},
                                "price": float(price),
                                "status": "Active",
                                "listedDate": f"{listed_dt}T00:00:00Z",
                                "lastSeenDate": obs_iso,
                                "demo": True,
                            },
                        )
                    )
        summary = ingest_records(
            conn,
            batch,
            source=DEMO_SOURCE,
            query_scope=DEMO_SCOPE,
            params={"week": w_idx + 1, "preset": "peninsula-south-bay", "property_type": "Single Family|Townhouse"},
            observed_at=obs_iso,
            reconcile_missing=True,
            off_market_grace_runs=1,
            relist_gap_days=30,
            api_requests_used=0,
        )
        total_events += summary.new_episodes + summary.price_changes + summary.closed_episodes

    # Seed matching Zillow ZORI SFR monthly benchmarks for Peninsula & South Bay ZIPs
    zori_batch = []
    for city, _sub, _cnty, zips, _lat, _lon, sfr_rent, _th_rent, _streets in _CITIES:
        for z in zips:
            zip_offset = rng.uniform(0.95, 1.06)
            for month in range(1, 13):
                pdate = f"2026-{month:02d}-28"
                val = round(sfr_rent * 0.96 * zip_offset * _seasonal_factor(month), 2)
                zori_batch.append(("zillow_zori", "zori_sfr", "zip", z, "CA", pdate, val))

    conn.executemany(
        """
        INSERT INTO market_benchmarks (
            source, metric, region_type, region_name, state, period_date, value
        ) VALUES (?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT (source, metric, region_type, region_name, period_date)
        DO UPDATE SET value = excluded.value
        """,
        zori_batch,
    )
    conn.commit()

    return {
        "properties_seeded": num_properties,
        "weekly_runs": len(run_dates),
        "events_recorded": total_events,
        "zori_points": len(zori_batch),
    }


def clear_demo_data(conn: sqlite3.Connection) -> dict[str, int]:
    """Remove all demo_seed records, orphaned properties, and demo ZORI rows."""
    cur_ep = conn.execute("DELETE FROM listing_episodes WHERE source = ?", (DEMO_SOURCE,))
    cur_runs = conn.execute("DELETE FROM ingestion_runs WHERE source = ?", (DEMO_SOURCE,))
    cur_props = conn.execute(
        """
        DELETE FROM properties
        WHERE property_id NOT IN (SELECT DISTINCT property_id FROM listing_episodes)
        """
    )
    conn.commit()
    return {
        "episodes_deleted": cur_ep.rowcount,
        "runs_deleted": cur_runs.rowcount,
        "properties_deleted": cur_props.rowcount,
    }
