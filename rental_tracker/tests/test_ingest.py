"""Unit tests for ingestion, dedup, RentCast quota guard, off-market grace runs, and relisting."""

import json
import unittest
from pathlib import Path

from rental_tracker.config import PullCircle
from rental_tracker.db import connect_db, init_db
from rental_tracker.ingest import ingest_records
from rental_tracker.sources.base import ListingRecord
from rental_tracker.sources.file_import import load_listings_from_csv, load_listings_from_json
from rental_tracker.sources.rentcast import RentCastAdapter, parse_rentcast_item
from rental_tracker.sources.zillow_zori import import_zori_csv

FIXTURES = Path(__file__).parent / "fixtures"


class TestIngestAndAdapters(unittest.TestCase):
    def setUp(self) -> None:
        self.conn = connect_db(":memory:")
        init_db(self.conn)

    def tearDown(self) -> None:
        self.conn.close()

    def test_price_drop_snapshot_dedup_grace_and_relist(self) -> None:
        week1 = json.loads((FIXTURES / "rentcast_week1.json").read_text(encoding="utf-8"))
        recs1 = [parse_rentcast_item(x) for x in week1]
        s1 = ingest_records(
            self.conn,
            recs1,
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-06-15T12:00:00Z",
            off_market_grace_runs=2,
            relist_gap_days=30,
        )
        self.assertEqual(s1.new_properties, 2)
        self.assertEqual(s1.snapshots_saved, 2)

        # Identical run next day saves 0 new raw snapshots
        s2 = ingest_records(
            self.conn,
            recs1,
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-06-16T12:00:00Z",
            off_market_grace_runs=2,
            relist_gap_days=30,
        )
        self.assertEqual(s2.snapshots_saved, 0)
        self.assertEqual(s2.price_changes, 0)

        # Week 3: PA drops $400; MV missing (missed_runs=1, still active due to grace=2)
        pa_drop = dict(week1[0])
        pa_drop["price"] = 8000
        pa_drop["lastSeenDate"] = "2026-06-22T00:00:00.000Z"
        s3 = ingest_records(
            self.conn,
            [parse_rentcast_item(pa_drop)],
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-06-22T12:00:00Z",
            off_market_grace_runs=2,
            relist_gap_days=30,
        )
        self.assertEqual(s3.price_changes, 1)
        self.assertEqual(s3.closed_episodes, 0)
        self.assertEqual(s3.snapshots_saved, 1)

        # Partial run must NEVER close unseen listings
        s_partial = ingest_records(
            self.conn,
            [],
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-06-25T12:00:00Z",
            off_market_grace_runs=2,
            run_status="partial",
        )
        self.assertEqual(s_partial.closed_episodes, 0)

        # Week 4: second consecutive successful run without MV closes MV
        s4 = ingest_records(
            self.conn,
            [parse_rentcast_item(pa_drop)],
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-06-29T12:00:00Z",
            off_market_grace_runs=2,
            relist_gap_days=30,
        )
        self.assertEqual(s4.closed_episodes, 1)

        # Relisting MV > 30 days later opens a NEW episode
        s5 = ingest_records(
            self.conn,
            [parse_rentcast_item(week1[1])],
            source="rentcast",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-08-15T12:00:00Z",
            off_market_grace_runs=2,
            relist_gap_days=30,
        )
        self.assertEqual(s5.new_properties, 0)
        self.assertEqual(s5.new_episodes, 1)

        ep_cnt = self.conn.execute("SELECT COUNT(*) AS c FROM listing_episodes").fetchone()["c"]
        self.assertEqual(ep_cnt, 3)

    def test_rentcast_multi_circle_dedup_and_quota_cap(self) -> None:
        week1 = json.loads((FIXTURES / "rentcast_week1.json").read_text(encoding="utf-8"))
        calls = []

        def fake_fetcher(url: str, headers: dict[str, str]):
            calls.append(url)
            # Both circles return overlapping PA listing
            return week1

        adapter = RentCastAdapter(
            api_key="test-key",
            conn=self.conn,
            circles=(
                PullCircle(label="peninsula", latitude=37.50, longitude=-122.25, radius=13),
                PullCircle(label="south-bay", latitude=37.33, longitude=-121.95, radius=14),
            ),
            limit=500,
            max_requests=5,
            monthly_cap=1,  # Force hard stop before 2nd circle!
            fetcher=fake_fetcher,
        )
        res = adapter.fetch()
        self.assertEqual(res.api_requests_used, 1)
        self.assertTrue(res.partial)
        self.assertEqual(len(calls), 1)
        self.assertEqual(len(res.records), 2)

        # Now allow 2 calls and verify overlap dedup across circles
        adapter2 = RentCastAdapter(
            api_key="test-key",
            conn=self.conn,
            circles=(
                PullCircle(label="peninsula", latitude=37.50, longitude=-122.25, radius=13),
                PullCircle(label="south-bay", latitude=37.33, longitude=-121.95, radius=14),
            ),
            limit=500,
            max_requests=5,
            monthly_cap=10,
            fetcher=fake_fetcher,
        )
        res2 = adapter2.fetch()
        self.assertEqual(res2.api_requests_used, 2)
        self.assertFalse(res2.partial)
        self.assertEqual(len(res2.records), 2)  # Deduped!

    def test_zori_and_file_import(self) -> None:
        stats = import_zori_csv(self.conn, FIXTURES / "zori_sample.csv", metric="zori_sfr", state_filter="CA", bay_area_only=True)
        self.assertEqual(stats["regions_imported"], 2)  # Tucson excluded
        self.assertEqual(stats["points_upserted"], 8)

        csv_text = "address,city,state,zip,type,beds,baths,sqft,lot_size,rent,listed_date\n100 Laurel St,San Carlos,CA,94070,SFH,3,2,1850,5500,$6200,2026-05-01\n200 Main St,San Carlos,CA,94070,Condo,2,2,1100,0,$3800,2026-05-01\n"
        recs = load_listings_from_csv(csv_text, property_type_filter="Single Family|Townhouse")
        self.assertEqual(len(recs), 1)
        self.assertEqual(recs[0].price, 6200.0)
        self.assertEqual(recs[0].lot_size, 5500)

        j_recs = load_listings_from_json(FIXTURES / "rentcast_week1.json")
        self.assertEqual(len(j_recs), 2)


if __name__ == "__main__":
    unittest.main()
