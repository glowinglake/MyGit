"""Unit tests for temporal overlap queries, aggregations, cross-source dedup, and demo seeder."""

import unittest

from rental_tracker.analytics import (
    ListingFilter,
    compute_breakdown,
    compute_rent_histogram,
    compute_summary,
    compute_time_series,
    export_listings_csv,
    get_property_detail,
    query_listings,
)
from rental_tracker.db import connect_db, init_db
from rental_tracker.demo_seed import clear_demo_data, seed_demo_data
from rental_tracker.ingest import ingest_records
from rental_tracker.sources.base import ListingRecord


class TestAnalytics(unittest.TestCase):
    def setUp(self) -> None:
        self.conn = connect_db(":memory:")
        init_db(self.conn)

    def tearDown(self) -> None:
        self.conn.close()

    def test_overlap_query_and_cross_source_dedup(self) -> None:
        # Property active May–July from two sources should count ONCE
        r1 = ListingRecord(
            source="rentcast",
            source_listing_id="RC-1",
            address_line1="500 Cowper St",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1950,
            lot_size=6200,
            price=7800,
            status="closed",
            listed_date="2026-05-01",
            removed_date="2026-07-15",
        )
        r2 = ListingRecord(
            source="csv_import",
            source_listing_id="CSV-1",
            address_line1="500 Cowper Street",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1950,
            lot_size=6200,
            price=7750,
            status="closed",
            listed_date="2026-05-01",
            removed_date="2026-07-15",
        )
        ingest_records(self.conn, [r1], source="rentcast", query_scope="s1", observed_at="2026-07-15T00:00:00Z", reconcile_missing=False)
        ingest_records(self.conn, [r2], source="csv_import", query_scope="s2", observed_at="2026-07-15T00:00:00Z", reconcile_missing=False)

        flt_summer = ListingFilter(
            mode="period",
            active_from="2026-06-01",
            active_to="2026-08-31",
            min_sqft=1800,
            max_sqft=2200,
            min_lot=5000,
        )
        res = query_listings(self.conn, flt_summer)
        self.assertEqual(res["total"], 1)  # Deduplicated across sources

        flt_fall = ListingFilter(mode="period", active_from="2026-09-01", active_to="2026-10-01")
        self.assertEqual(query_listings(self.conn, flt_fall)["total"], 0)

    def test_demo_seed_aggregates_and_clear(self) -> None:
        seeded = seed_demo_data(self.conn, num_properties=45, seed=42)
        self.assertEqual(seeded["properties_seeded"], 45)

        flt = ListingFilter(subregions=["Peninsula", "South Bay"], property_types=["Single Family", "Townhouse"])
        summary = compute_summary(self.conn, flt)
        self.assertEqual(summary["total_count"], 45)
        self.assertIsNotNone(summary["median_rent"])
        self.assertGreater(summary["price_drop_count"], 0)

        ts = compute_time_series(self.conn, flt, granularity="month")
        self.assertEqual(len(ts), 12)
        self.assertTrue(any(row["zori_benchmark"] is not None for row in ts))

        bd = compute_breakdown(self.conn, flt, group_by="lot_bucket")
        self.assertTrue(len(bd) >= 2)

        hist = compute_rent_histogram(self.conn, flt, bins=8)
        self.assertEqual(sum(b["count"] for b in hist), 45)

        csv_out = export_listings_csv(self.conn, flt)
        self.assertIn("formatted_address", csv_out)

        pid = query_listings(self.conn, flt, page_size=1)["items"][0]["property_id"]
        detail = get_property_detail(self.conn, pid)
        self.assertIsNotNone(detail)
        self.assertTrue(len(detail["events"]) >= 1)

        cleared = clear_demo_data(self.conn)
        self.assertEqual(cleared["properties_deleted"], 45)
        self.assertEqual(compute_summary(self.conn, ListingFilter())["total_count"], 0)


if __name__ == "__main__":
    unittest.main()
