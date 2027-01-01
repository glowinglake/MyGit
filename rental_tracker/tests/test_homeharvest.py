"""Unit tests for HomeHarvest fallback adapter, parsing, CLI fallback orchestration, and cross-source dedup."""

from __future__ import annotations

import os
import tempfile
import unittest
from datetime import date, datetime, timezone
from pathlib import Path
from unittest import mock

from click.testing import CliRunner

from rental_tracker.analytics import ListingFilter, fetch_deduped_episodes
from rental_tracker.cli import main as cli_main
from rental_tracker.config import HOMEHARVEST_PRESETS, PullCircle
from rental_tracker.db import connect_db, init_db
from rental_tracker.ingest import ingest_records
from rental_tracker.normalize import build_canonical_address_key
from rental_tracker.sources.base import FetchResult, ListingRecord
from rental_tracker.sources.homeharvest import (
    HomeHarvestAdapter,
    HomeHarvestUnavailableError,
    parse_homeharvest_item,
)


class TestHomeHarvestAdapter(unittest.TestCase):
    def setUp(self) -> None:
        self.conn = connect_db(":memory:")
        init_db(self.conn)

    def tearDown(self) -> None:
        self.conn.close()

    def test_parse_nested_pydantic_shape_and_unit_dedup(self) -> None:
        class FakeModel:
            def model_dump(self, mode: str = "json") -> dict:
                return {
                    "property_id": "9587427519",
                    "listing_id": "300112233",
                    "mls": "MLSL",
                    "mls_id": "ML82099999",
                    "status": "FOR_RENT",
                    "property_url": "https://www.realtor.com/rentals/details/821-Altaire-Walk-1549",
                    "address": {
                        "full_line": "821 Altaire Walk Unit 1549",
                        "street": "821 Altaire Walk Unit 1549",
                        "unit": "Unit 1549",
                        "city": "Palo Alto",
                        "state": "CA",
                        "zip": "94303",
                        "formatted_address": "821 Altaire Walk Unit 1549, Palo Alto, CA, 94303",
                    },
                    "description": {
                        "style": "TOWNHOMES",
                        "beds": 3,
                        "baths_full": 2,
                        "baths_half": 1,
                        "sqft": 1333,
                        "lot_sqft": 2400,
                        "year_built": 2016,
                    },
                    "list_price": 6030,
                    "list_date": None,
                    "days_on_mls": 10,
                    "latitude": 37.42,
                    "longitude": -122.11,
                    "county": "Santa Clara",
                    "neighborhoods": ["Greenmeadow", "South Palo Alto"],
                    "advertisers": {
                        "agent": {"name": "Jane Agent"},
                        "office": {"name": "Bay Realty"},
                    },
                }

        rec = parse_homeharvest_item(FakeModel(), today=date(2026, 12, 31))
        self.assertIsNotNone(rec)
        self.assertEqual(rec.source, "homeharvest")
        self.assertEqual(rec.source_listing_id, "9587427519")
        self.assertEqual(rec.address_line1, "821 Altaire Walk")
        self.assertEqual(rec.address_line2, "Unit 1549")
        # Must NOT duplicate unit token inside canonical address key
        ckey = build_canonical_address_key(rec.address_line1, rec.address_line2, rec.city, rec.state, rec.zip_code)
        self.assertEqual(ckey, "821 ALTAIRE WALK|UNIT 1549|PALO ALTO|CA|94303")
        self.assertEqual(rec.bathrooms, 2.5)
        self.assertEqual(rec.lot_size, 2400)
        self.assertEqual(rec.year_built, 2016)
        self.assertEqual(rec.listed_date, "2026-12-21")
        self.assertEqual(rec.last_seen_date, "2026-12-31")
        self.assertEqual(rec.neighborhood, "Greenmeadow, South Palo Alto")
        self.assertEqual(rec.agent_name, "Jane Agent")
        self.assertEqual(rec.office_name, "Bay Realty")
        self.assertEqual(rec.mls_name, "MLSL")
        self.assertEqual(rec.mls_number, "ML82099999")

    def test_parse_flat_dict_na_cleanup_and_status_mapping(self) -> None:
        flat = {
            "property_id": "111",
            "full_street_line": "3779 Redwood Cir",
            "unit": "<NA>",
            "city": "Palo Alto",
            "state": "CA",
            "zip_code": "94306",
            "style": "SINGLE_FAMILY",
            "beds": 3,
            "full_baths": 2,
            "half_baths": float("nan"),
            "sqft": 1488,
            "lot_sqft": "<NA>",
            "year_built": 1953,
            "list_price": 6750,
            "list_date": "2026-11-13 19:33:24",
            "days_on_mls": 48,
            "status": "OFF_MARKET",
            "mls_id": "ML82067297",
        }
        rec = parse_homeharvest_item(flat, today=date(2026, 12, 31))
        self.assertIsNotNone(rec)
        self.assertIsNone(rec.address_line2)
        self.assertIsNone(rec.lot_size)
        self.assertEqual(rec.bathrooms, 2.0)
        self.assertEqual(rec.listed_date, "2026-11-13")
        self.assertEqual(rec.status, "closed")

    def test_preset_dedup_subregion_and_type_filter(self) -> None:
        preset = HOMEHARVEST_PRESETS["peninsula-south-bay"]
        self.assertEqual(len(preset.circles), 2)
        seen_locs: list[str] = []

        def fake_scraper(**kwargs):
            loc = kwargs["location"]
            seen_locs.append(loc)
            common = {
                "property_id": "dup1",
                "address": {"street": "100 Main St", "city": "Palo Alto", "state": "CA", "zip": "94301"},
                "description": {"style": "SINGLE_FAMILY", "beds": 3, "baths_full": 2, "sqft": 1600},
                "list_price": 7500,
                "status": "FOR_RENT",
            }
            if "San Mateo" in loc:
                return [
                    common,
                    {
                        "property_id": "eb1",
                        "address": {"street": "10 Oak St", "city": "Newark", "state": "CA", "zip": "94560"},
                        "description": {"style": "SINGLE_FAMILY", "beds": 3, "baths_full": 2, "sqft": 1500},
                        "list_price": 3900,
                        "status": "FOR_RENT",
                    },
                    {
                        "property_id": "apt1",
                        "address": {"street": "50 El Camino Real", "city": "San Mateo", "state": "CA", "zip": "94401"},
                        "description": {"style": "APARTMENT", "beds": 1, "baths_full": 1, "sqft": 700},
                        "list_price": 2900,
                        "status": "FOR_RENT",
                    },
                ]
            return [
                common,
                {
                    "property_id": "sj1",
                    "address": {"street": "200 Blossom Hill Rd", "city": "San Jose", "state": "CA", "zip": "95123"},
                    "description": {"style": "TOWNHOMES", "beds": 3, "baths_full": 2, "baths_half": 1, "sqft": 1450},
                    "list_price": 4200,
                    "status": "FOR_RENT",
                },
            ]

        adapter = HomeHarvestAdapter(
            circles=preset.circles,
            property_type="Single Family|Townhouse",
            allowed_subregions=preset.allowed_subregions,
            scraper=fake_scraper,
        )
        res = adapter.fetch()
        self.assertFalse(res.partial)
        self.assertEqual(res.api_requests_used, 2)
        self.assertEqual(seen_locs, ["San Mateo County, CA", "Santa Clara County, CA"])
        self.assertEqual({r.source_listing_id for r in res.records}, {"dup1", "sj1"})

    def test_missing_package_and_lat_lon_error(self) -> None:
        # Raw lat/lon rejected cleanly
        coord_adapter = HomeHarvestAdapter(
            circles=(PullCircle(label="custom", latitude=37.44, longitude=-122.14, radius=5.0),),
            scraper=lambda **_: [],
        )
        coord_res = coord_adapter.fetch()
        self.assertTrue(coord_res.partial)
        self.assertEqual(coord_res.api_requests_used, 0)
        self.assertIn("named location", coord_res.error_message)

        # Missing optional package surfaced cleanly
        def missing_pkg(**_):
            raise HomeHarvestUnavailableError("Optional package 'homeharvest' is not installed.")

        adapter = HomeHarvestAdapter(
            circles=(PullCircle(label="palo-alto", city="Palo Alto", state="CA"),),
            scraper=missing_pkg,
        )
        res = adapter.fetch()
        self.assertTrue(res.partial)
        self.assertEqual(res.api_requests_used, 0)
        self.assertIn("not installed", res.error_message)

    def test_cross_source_enrichment_isolation_and_tiebreaker(self) -> None:
        hd_rec = ListingRecord(
            source="housedata",
            source_listing_id="zpid1",
            address_line1="123 Cowper St",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1800,
            lot_size=None,
            year_built=None,
            price=8500,
            listed_date="2026-12-01",
            last_seen_date="2026-12-20",
            status="active",
        )
        ingest_records(self.conn, [hd_rec], source="housedata", query_scope="peninsula-south-bay:SFH+TH", observed_at="2026-12-20T12:00:00Z")

        # Same-day HomeHarvest backfills lot_size and year_built without clobbering existing fields
        hh_same_day = ListingRecord(
            source="homeharvest",
            source_listing_id="hh1",
            address_line1="123 Cowper Street",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1800,
            lot_size=6500,
            year_built=1955,
            price=8600,
            listed_date="2026-12-01",
            last_seen_date="2026-12-20",
            status="active",
        )
        ingest_records(self.conn, [hh_same_day], source="homeharvest", query_scope="peninsula-south-bay:SFH+TH", observed_at="2026-12-20T13:00:00Z")

        # Confirm canonical property enriched and both episodes remain distinct
        prop = self.conn.execute("SELECT * FROM properties").fetchone()
        self.assertEqual(prop["lot_size"], 6500)
        self.assertEqual(prop["year_built"], 1955)

        # HomeHarvest reconciliation must NOT close HouseData episodes
        ingest_records(
            self.conn,
            [],
            source="homeharvest",
            query_scope="peninsula-south-bay:SFH+TH",
            observed_at="2026-12-21T12:00:00Z",
            reconcile_missing=True,
            off_market_grace_runs=1,
        )
        hd_ep = self.conn.execute("SELECT status FROM listing_episodes WHERE source='housedata'").fetchone()
        hh_ep = self.conn.execute("SELECT status FROM listing_episodes WHERE source='homeharvest'").fetchone()
        self.assertEqual(hd_ep["status"], "active")
        self.assertEqual(hh_ep["status"], "closed")

        # Same-day tie-breaker prefers housedata over homeharvest
        hh_ep_reactivated = ListingRecord(
            source="homeharvest",
            source_listing_id="hh2",
            address_line1="123 Cowper St",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            price=8700,
            last_seen_date="2026-12-20",
            status="active",
        )
        ingest_records(self.conn, [hh_ep_reactivated], source="homeharvest", query_scope="other-scope", observed_at="2026-12-20T15:00:00Z")
        deduped = fetch_deduped_episodes(self.conn, ListingFilter(status="active"))
        self.assertEqual(len(deduped), 1)
        self.assertEqual(deduped[0]["source"], "housedata")

        # Newer HomeHarvest observation wins over older HouseData observation
        hh_newer = ListingRecord(
            source="homeharvest",
            source_listing_id="hh2",
            address_line1="123 Cowper St",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            price=8400,
            last_seen_date="2026-12-25",
            status="active",
        )
        ingest_records(self.conn, [hh_newer], source="homeharvest", query_scope="other-scope", observed_at="2026-12-25T12:00:00Z")
        deduped2 = fetch_deduped_episodes(self.conn, ListingFilter(status="active"))
        self.assertEqual(len(deduped2), 1)
        self.assertEqual(deduped2[0]["source"], "homeharvest")
        self.assertEqual(deduped2[0]["current_price"], 8400)


class TestCLIFallback(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.db_path = str(Path(self.tmp.name) / "cli_fallback.db")
        self.runner = CliRunner()

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _sample_rec(self, source: str, listing_id: str, street: str, price: float = 5500.0) -> ListingRecord:
        return ListingRecord(
            source=source,
            source_listing_id=listing_id,
            address_line1=street,
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1500,
            price=price,
            listed_date="2026-12-10",
            last_seen_date="2026-12-31",
            status="active",
        )

    def _run(self, args: list[str], env_extra: dict[str, str] | None = None):
        env = {"HOUSEDATA_API_KEY": "", "RENTCAST_API_KEY": "", "RENTAL_TRACKER_FALLBACK_SOURCE": "homeharvest"}
        if env_extra:
            env.update(env_extra)
        with mock.patch.dict(os.environ, env, clear=False):
            return self.runner.invoke(cli_main, ["--db", self.db_path, "--config", str(Path(self.tmp.name) / "none.toml")] + args)

    def test_missing_api_key_falls_back_to_homeharvest(self) -> None:
        hh_res = FetchResult(records=[self._sample_rec("homeharvest", "hh1", "100 Main St")], api_requests_used=1)
        with mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res) as hh_fetch:
            res = self._run(["pull", "--source", "housedata", "--city", "Palo Alto", "--state", "CA"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        hh_fetch.assert_called_once()
        self.assertIn("Falling back to HomeHarvest", res.output)
        self.assertIn("[homeharvest/success]", res.output)

    def test_primary_failed_429_triggers_fallback(self) -> None:
        hd_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="HouseData HTTP 429: quota_exceeded")
        hh_res = FetchResult(records=[self._sample_rec("homeharvest", "hh1", "101 Main St")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res) as hh_fetch,
        ):
            res = self._run(["pull", "--source", "housedata", "--city", "Palo Alto"], env_extra={"HOUSEDATA_API_KEY": "hd_test"})
        self.assertEqual(res.exit_code, 0, msg=res.output)
        hh_fetch.assert_called_once()
        conn = connect_db(self.db_path, read_only=True)
        runs = [dict(r) for r in conn.execute("SELECT source, status FROM ingestion_runs ORDER BY run_id").fetchall()]
        conn.close()
        self.assertEqual(runs, [{"source": "housedata", "status": "failed"}, {"source": "homeharvest", "status": "success"}])

    def test_primary_partial_saves_records_and_runs_fallback(self) -> None:
        hd_res = FetchResult(
            records=[self._sample_rec("housedata", "hd1", "200 Oak St", price=6000)],
            api_requests_used=1,
            partial=True,
            error_message="HouseData HTTP 429 mid-run",
        )
        hh_res = FetchResult(records=[self._sample_rec("homeharvest", "hh2", "201 Oak St", price=6200)], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res) as hh_fetch,
        ):
            res = self._run(["pull", "--source", "housedata", "--city", "Palo Alto"], env_extra={"HOUSEDATA_API_KEY": "hd_test"})
        self.assertEqual(res.exit_code, 0, msg=res.output)
        hh_fetch.assert_called_once()
        conn = connect_db(self.db_path, read_only=True)
        ep_count = conn.execute("SELECT COUNT(*) FROM listing_episodes").fetchone()[0]
        conn.close()
        self.assertEqual(ep_count, 2)

    def test_fallback_none_skips_homeharvest_and_fails(self) -> None:
        hd_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="HouseData HTTP 500")
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch") as hh_fetch,
        ):
            res = self._run(
                ["pull", "--source", "housedata", "--fallback", "none", "--city", "Palo Alto"],
                env_extra={"HOUSEDATA_API_KEY": "hd_test"},
            )
        self.assertNotEqual(res.exit_code, 0)
        hh_fetch.assert_not_called()

    def test_primary_success_skips_homeharvest(self) -> None:
        hd_res = FetchResult(records=[self._sample_rec("housedata", "hd1", "300 Elm St")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch") as hh_fetch,
        ):
            res = self._run(["pull", "--source", "housedata", "--city", "Palo Alto"], env_extra={"HOUSEDATA_API_KEY": "hd_test"})
        self.assertEqual(res.exit_code, 0, msg=res.output)
        hh_fetch.assert_not_called()

    def test_both_fail_returns_nonzero(self) -> None:
        hd_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="HouseData HTTP 503")
        hh_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="Realtor HTTP 403")
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res),
        ):
            res = self._run(["pull", "--source", "housedata", "--city", "Palo Alto"], env_extra={"HOUSEDATA_API_KEY": "hd_test"})
        self.assertNotEqual(res.exit_code, 0)
        self.assertIn("HouseData HTTP 503", res.output)
        self.assertIn("Realtor HTTP 403", res.output)

    def test_dry_run_shows_primary_and_fallback_plan(self) -> None:
        res = self._run(["pull", "--source", "housedata", "--preset", "peninsula-south-bay", "--dry-run"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        self.assertIn("Fallback: HomeHarvest (on failure)", res.output)
        self.assertIn("San Mateo County, CA", res.output)
        self.assertIn("Santa Clara County, CA", res.output)


if __name__ == "__main__":
    unittest.main()
