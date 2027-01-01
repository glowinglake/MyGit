"""Unit tests for HouseData adapter: parsing, presets, dedup, quota guard, /search, /v1/search, and /batch enrichment."""

import json
import unittest
from datetime import date
from pathlib import Path

from rental_tracker.config import HOUSEDATA_PRESETS, PullCircle
from rental_tracker.db import connect_db, init_db
from rental_tracker.ingest import ingest_records
from rental_tracker.sources.base import ListingRecord
from rental_tracker.sources.housedata import (
    HouseDataAdapter,
    HouseDataQuotaError,
    parse_housedata_item,
)

FIXTURES = Path(__file__).parent / "fixtures"


class TestHouseDataAdapter(unittest.TestCase):
    def setUp(self) -> None:
        self.conn = connect_db(":memory:")
        init_db(self.conn)
        self.sample_payload = json.loads((FIXTURES / "housedata_coords.json").read_text(encoding="utf-8"))

    def tearDown(self) -> None:
        self.conn.close()

    def test_parse_nested_flat_acres_epoch_and_skip_group(self) -> None:
        items = self.sample_payload["results"]
        pa = parse_housedata_item(items[0], today=date(2026, 6, 15))
        self.assertIsNotNone(pa)
        self.assertEqual(pa.source, "housedata")
        self.assertEqual(pa.source_listing_id, "19560011")
        self.assertEqual(pa.price, 8900.0)
        self.assertEqual(pa.square_footage, 2380)
        self.assertEqual(pa.lot_size, 7405)  # 0.17 acres * 43560
        self.assertEqual(pa.listed_date, "2026-06-03")
        self.assertTrue(pa.url.startswith("https://www.zillow.com/homedetails/"))

        mv = parse_housedata_item(items[1], today=date(2026, 6, 15))
        self.assertIsNotNone(mv)
        self.assertEqual(mv.latitude, 37.3921)
        self.assertEqual(mv.longitude, -122.0795)
        self.assertEqual(mv.square_footage, 1720)
        self.assertEqual(mv.listed_date, "2026-06-01")  # 1780272000000 ms UTC

        # propertyGroup skipped
        self.assertIsNone(parse_housedata_item(items[2]))

    def test_four_circle_preset_dedup_and_type_filter(self) -> None:
        preset = HOUSEDATA_PRESETS["peninsula-south-bay"]
        self.assertEqual(len(preset.circles), 4)
        for c in preset.circles:
            self.assertLessEqual(c.radius, 10.0)

        calls = []

        def fake_fetcher(method, url, headers, body):
            calls.append((method, url, headers.get("x-api-key"), body))
            return self.sample_payload

        adapter = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            circles=preset.circles,
            property_type="Single Family|Townhouse",
            limit=200,
            max_requests=10,
            monthly_cap=950,
            fetcher=fake_fetcher,
        )
        res = adapter.fetch()
        self.assertFalse(res.partial)
        self.assertEqual(res.api_requests_used, 4)
        self.assertEqual(len(calls), 4)
        self.assertTrue(all(m == "GET" and "/search/coordinates?" in u and "homeType=SingleFamily%2CTownhome" in u and k == "hd_live_test" for m, u, k, _ in calls))
        # Apartment & propertyGroup filtered out; overlap across 4 circles deduplicated to 2
        self.assertEqual(len(res.records), 2)

    def test_quota_cap_and_429_mark_partial(self) -> None:
        calls = []

        def fake_fetcher(method, url, headers, body):
            calls.append(url)
            return self.sample_payload

        adapter = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            circles=HOUSEDATA_PRESETS["peninsula-south-bay"].circles,
            max_requests=10,
            monthly_cap=2,
            fetcher=fake_fetcher,
        )
        res = adapter.fetch()
        self.assertTrue(res.partial)
        self.assertEqual(res.api_requests_used, 2)
        self.assertIn("monthly HouseData cap", res.error_message)

        def fail_429(method, url, headers, body):
            raise HouseDataQuotaError("HouseData HTTP 429: quota_exceeded")

        adapter_429 = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            circles=(PullCircle(label="palo-alto", city="Palo Alto", state="CA"),),
            fetcher=fail_429,
        )
        res429 = adapter_429.fetch()
        self.assertTrue(res429.partial)
        self.assertEqual(res429.api_requests_used, 0)
        self.assertIn("429", res429.error_message)

    def test_post_search_and_v1_search_endpoints(self) -> None:
        seen = []

        def fake_fetcher(method, url, headers, body):
            seen.append((method, url, body))
            return {"searchResults": [self.sample_payload["results"][0]]}

        ad_post = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            city="Palo Alto",
            state="CA",
            fetcher=fake_fetcher,
        )
        res_post = ad_post.fetch()
        self.assertEqual(seen[0][0], "POST")
        self.assertTrue(seen[0][1].endswith("/search"))
        self.assertEqual(seen[0][2]["location"], "Palo Alto, CA")
        self.assertEqual(seen[0][2]["status"], "forRent")
        self.assertEqual(len(res_post.records), 1)

        ad_v1 = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            city="Sunnyvale",
            state="CA",
            site="redfin",
            fetcher=fake_fetcher,
        )
        res_v1 = ad_v1.fetch()
        self.assertEqual(seen[1][0], "GET")
        self.assertIn("/v1/search?", seen[1][1])
        self.assertIn("source=redfin", seen[1][1])
        self.assertIn("status=FOR_RENT", seen[1][1])
        self.assertEqual(len(res_v1.records), 1)

    def test_batch_enrich_facts_skips_complete_sqlite_properties(self) -> None:
        # Pre-insert 742 Waverley St as already complete with lot_size + year_built
        complete = ListingRecord(
            source="housedata",
            source_listing_id="19560011",
            address_line1="742 Waverley Street",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            lot_size=7405,
            year_built=1955,
            price=8900,
        )
        ingest_records(self.conn, [complete], source="housedata", query_scope="init", reconcile_missing=False)

        batch_calls = []

        def fake_fetcher(method, url, headers, body):
            if "/batch" in url:
                batch_calls.append(body)
                return {
                    "results": [
                        {
                            "ok": True,
                            "data": {
                                "lotAreaValue": 2400,
                                "lotAreaUnits": "sqft",
                                "yearBuilt": 2018,
                                "monthlyHoaFee": 395,
                            },
                        }
                    ]
                }
            return self.sample_payload

        adapter = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            circles=(PullCircle(label="mid-peninsula", latitude=37.445, longitude=-122.175, radius=8.5),),
            enrich_facts=True,
            max_requests=10,
            monthly_cap=950,
            fetcher=fake_fetcher,
        )
        res = adapter.fetch()
        # 1 search call + 1 batch lookup (ONLY for Mountain View zpid 19560022; Palo Alto skipped!)
        self.assertEqual(res.api_requests_used, 2)
        self.assertEqual(len(batch_calls), 1)
        self.assertEqual(batch_calls[0]["queries"], [{"type": "facts", "zpid": "19560022"}])

        mv = next(r for r in res.records if r.source_listing_id == "19560022")
        self.assertEqual(mv.lot_size, 2400)
        self.assertEqual(mv.year_built, 2018)
        self.assertEqual(mv.hoa_fee, 395.0)
        self.assertIn("facts", mv.raw_payload)

    def test_total_pages_and_allowed_subregions_filter(self) -> None:
        calls = []

        def fake_fetcher(method, url, headers, body):
            calls.append(url)
            return {
                "page": 1,
                "totalPages": 1,
                "pageSize": 2,
                "results": [
                    {
                        "zpid": "99001",
                        "address": {"street": "119 N Avalon Dr", "city": "Los Altos", "state": "CA", "zip": "94022"},
                        "homeType": "singleFamily",
                        "price": 10000,
                    },
                    {
                        "zpid": "99002",
                        "address": {"street": "37215 Sand Bar Pl", "city": "Newark", "state": "CA", "zip": "94560"},
                        "homeType": "singleFamily",
                        "price": 5500,
                    },
                ],
            }

        adapter = HouseDataAdapter(
            api_key="hd_live_test",
            conn=self.conn,
            circles=(PullCircle(label="mid-peninsula", latitude=37.445, longitude=-122.175, radius=8.5),),
            allowed_subregions=("Peninsula", "South Bay"),
            limit=2,  # Matches len(rows), so only totalPages=1 prevents a 2nd request!
            fetcher=fake_fetcher,
        )
        res = adapter.fetch()
        self.assertEqual(len(calls), 1)
        self.assertEqual(len(res.records), 1)
        self.assertEqual(res.records[0].city, "Los Altos")


if __name__ == "__main__":
    unittest.main()
