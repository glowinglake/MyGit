"""Unit tests for SMTP email notifications config, formatting, sending, and CLI integration."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from click.testing import CliRunner

from rental_tracker.cli import main as cli_main
from rental_tracker.config import EmailConfig, load_config
from rental_tracker.db import connect_db, init_db
from rental_tracker.ingest import RunSummary, ingest_records
from rental_tracker.notify import (
    EmailConfigError,
    MarketSnapshot,
    PullNotificationContext,
    SampleListing,
    SubregionStat,
    collect_pull_highlights,
    determine_overall_status,
    format_pull_email,
    format_pull_email_html,
    send_email,
    send_pull_notification,
)
from rental_tracker.sources.base import FetchResult, ListingRecord


def _sample_summary(
    *,
    run_id: int = 1,
    source: str = "housedata",
    status: str = "success",
    api_requests_used: int = 6,
    records_fetched: int = 601,
    records_deduped: int = 601,
    new_properties: int = 12,
    new_episodes: int = 14,
    updated_episodes: int = 587,
    price_changes: int = 5,
    closed_episodes: int = 3,
    error_message: str | None = None,
) -> RunSummary:
    return RunSummary(
        run_id=run_id,
        source=source,
        query_scope="peninsula-south-bay:SFH+TH",
        status=status,
        api_requests_used=api_requests_used,
        records_fetched=records_fetched,
        records_deduped=records_deduped,
        new_properties=new_properties,
        new_episodes=new_episodes,
        updated_episodes=updated_episodes,
        price_changes=price_changes,
        closed_episodes=closed_episodes,
        snapshots_saved=new_episodes,
        error_message=error_message,
    )


def _base_email_cfg(**overrides) -> EmailConfig:
    defaults = dict(
        smtp_host="smtp.gmail.com",
        smtp_port=587,
        use_ssl=False,
        smtp_username="sender@gmail.com",
        smtp_password="app-password-1234",
        from_address="sender@gmail.com",
        to_addresses=("dest@example.com",),
        subject_prefix="[BayRent]",
        timeout_seconds=15,
    )
    defaults.update(overrides)
    return EmailConfig(**defaults)


class TestEmailConfig(unittest.TestCase):
    def test_load_toml_email_section_and_known_keys(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = Path(tmp) / "config.toml"
            cfg_path.write_text(
                """
[email]
smtp_host = "smtp.gmail.com"
smtp_port = 587
smtp_username = "me@gmail.com"
smtp_password = "  secret-pass  "
from_address = "me@gmail.com"
to_addresses = ["a@example.com", " b@example.com ", ""]
subject_prefix = "[TestRent]"
timeout_seconds = 30
""",
                encoding="utf-8",
            )
            with mock.patch.dict(os.environ, {}, clear=True):
                cfg = load_config(config_path=cfg_path)
            self.assertNotIn("email", cfg.extra)
            self.assertEqual(cfg.email.smtp_host, "smtp.gmail.com")
            self.assertEqual(cfg.email.smtp_port, 587)
            self.assertEqual(cfg.email.smtp_password, "secret-pass")
            self.assertEqual(cfg.email.to_addresses, ("a@example.com", "b@example.com"))
            self.assertEqual(cfg.email.subject_prefix, "[TestRent]")
            self.assertEqual(cfg.email.timeout_seconds, 30)
            self.assertTrue(cfg.email.is_configured)
            self.assertTrue(cfg.email.should_send)

    def test_load_toml_single_string_to_and_disabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = Path(tmp) / "config.toml"
            cfg_path.write_text(
                """
[email]
enabled = false
smtp_host = "smtp.mail.me.com"
smtp_username = "me@icloud.com"
smtp_password = "pw"
to_addresses = "one@example.com, two@example.com"
""",
                encoding="utf-8",
            )
            with mock.patch.dict(os.environ, {}, clear=True):
                cfg = load_config(config_path=cfg_path)
            self.assertTrue(cfg.email.is_configured)
            self.assertFalse(cfg.email.should_send)
            self.assertEqual(cfg.email.resolved_from, "me@icloud.com")
            self.assertEqual(cfg.email.to_addresses, ("one@example.com", "two@example.com"))

    def test_env_overrides(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = Path(tmp) / "missing.toml"
            env = {
                "RENTAL_TRACKER_EMAIL_ENABLED": "true",
                "RENTAL_TRACKER_SMTP_HOST": "smtp.example.com",
                "RENTAL_TRACKER_SMTP_PORT": "465",
                "RENTAL_TRACKER_SMTP_SSL": "yes",
                "RENTAL_TRACKER_SMTP_USERNAME": "bot@example.com",
                "RENTAL_TRACKER_SMTP_PASSWORD": "  env-pass  ",
                "RENTAL_TRACKER_EMAIL_FROM": "alerts@example.com",
                "RENTAL_TRACKER_EMAIL_TO": "u1@example.com, u2@example.com",
                "RENTAL_TRACKER_EMAIL_SUBJECT_PREFIX": "[EnvBay]",
                "RENTAL_TRACKER_EMAIL_TIMEOUT": "12",
            }
            with mock.patch.dict(os.environ, env, clear=True):
                cfg = load_config(config_path=cfg_path)
            self.assertTrue(cfg.email.enabled)
            self.assertEqual(cfg.email.smtp_host, "smtp.example.com")
            self.assertEqual(cfg.email.smtp_port, 465)
            self.assertTrue(cfg.email.use_ssl)
            self.assertEqual(cfg.email.smtp_password, "env-pass")
            self.assertEqual(cfg.email.from_address, "alerts@example.com")
            self.assertEqual(cfg.email.to_addresses, ("u1@example.com", "u2@example.com"))
            self.assertEqual(cfg.email.subject_prefix, "[EnvBay]")
            self.assertEqual(cfg.email.timeout_seconds, 12)

    def test_missing_fields(self) -> None:
        cfg = EmailConfig()
        self.assertEqual(
            cfg.missing_fields(),
            ["smtp_host", "to_addresses", "from_address (or smtp_username)"],
        )
        cfg_no_pass = EmailConfig(
            smtp_host="smtp.gmail.com",
            smtp_username="me@gmail.com",
            to_addresses=("me@gmail.com",),
        )
        self.assertEqual(cfg_no_pass.missing_fields(), ["smtp_password"])
        self.assertFalse(cfg_no_pass.should_send)


class TestNotifyFormattingAndSending(unittest.TestCase):
    def _ctx(self, **kwargs) -> PullNotificationContext:
        defaults = dict(
            primary_source="housedata",
            scope="peninsula-south-bay:SFH+TH",
            started_at="2026-12-31 12:00:00 PST",
            finished_at="2026-12-31 12:00:07 PST",
            duration_seconds=7.2,
            monthly_usage=12,
            monthly_cap=950,
            active_listings_total=601,
        )
        defaults.update(kwargs)
        return PullNotificationContext(**defaults)

    def test_format_success(self) -> None:
        ctx = self._ctx(primary_summary=_sample_summary())
        self.assertEqual(determine_overall_status(ctx), "SUCCESS")
        subj, body = format_pull_email(ctx)
        self.assertIn("[BayRent] Pull SUCCESS (HouseData)", subj)
        self.assertIn("601 fetched, 14 new, 5 price changes", subj)
        self.assertIn("Quota: 12/950", body)
        self.assertIn("Active:   601", body)
        self.assertIn("Run Breakdown:", body)

    def test_format_fallback_success(self) -> None:
        ctx = self._ctx(
            primary_summary=_sample_summary(
                status="failed", records_fetched=0, records_deduped=0, error_message="HTTP 429"
            ),
            fallback_summary=_sample_summary(
                run_id=2, source="homeharvest", status="success", records_fetched=410, new_episodes=9, price_changes=2
            ),
        )
        self.assertEqual(determine_overall_status(ctx), "SUCCESS (fallback)")
        subj, body = format_pull_email(ctx)
        self.assertIn("SUCCESS (fallback) (HouseData -> HomeHarvest)", subj)
        self.assertIn("410 fetched, 9 new, 2 price changes", subj)
        self.assertIn("HTTP 429", body)
        self.assertIn("Fallback  HomeHarvest  SUCCESS  #2", body)

    def test_format_partial(self) -> None:
        ctx = self._ctx(
            primary_summary=_sample_summary(
                status="partial", records_fetched=200, error_message="Quota hit mid-run"
            ),
            fallback_summary=_sample_summary(
                run_id=2, source="homeharvest", status="partial", records_fetched=50, error_message="Timeout"
            ),
        )
        self.assertEqual(determine_overall_status(ctx), "PARTIAL")
        subj, body = format_pull_email(ctx)
        self.assertIn("Pull PARTIAL (HouseData 200 fetched, HomeHarvest 50 fetched)", subj)
        self.assertIn("Quota hit mid-run", body)
        self.assertIn("Timeout", body)

    def test_format_failed_and_exception(self) -> None:
        ctx = self._ctx(primary_summary=None, error_message="HOUSEDATA_API_KEY not set")
        self.assertEqual(determine_overall_status(ctx), "FAILED")
        subj, body = format_pull_email(ctx)
        self.assertIn("Pull FAILED (HouseData) — HOUSEDATA_API_KEY not set", subj)
        self.assertIn("HOUSEDATA_API_KEY not set", body)

    def test_format_html_rich_tables_links_and_escaping(self) -> None:
        ctx = self._ctx(
            primary_summary=_sample_summary(),
            market_snapshot=MarketSnapshot(
                active_count=601,
                median_rent=6200,
                p25_rent=5100,
                p75_rent=7800,
                median_rent_per_sqft=3.95,
                median_dom=14,
                subregions=[
                    SubregionStat("Peninsula", 250, 7100, 4.40, 12, 18.0),
                    SubregionStat("South Bay", 351, 5600, 3.65, 16, 11.5),
                ],
            ),
            new_samples=[
                SampleListing(
                    address="123 Oak & <script>St</script>",
                    city="Palo Alto",
                    property_type="Single Family",
                    bedrooms=4,
                    bathrooms=3.5,
                    square_footage=2400,
                    price=9500,
                    url="https://example.com/listing/123",
                ),
                SampleListing(
                    address="456 Unsafe Link Way",
                    city="San Jose",
                    property_type="Townhouse",
                    bedrooms=3,
                    bathrooms=2,
                    square_footage=1500,
                    price=4800,
                    url="javascript:alert(1)",
                ),
            ],
            new_total_unique=14,
            price_change_samples=[
                SampleListing(
                    address="789 Elm Ave",
                    city="Mountain View",
                    bedrooms=3,
                    bathrooms=2,
                    square_footage=1700,
                    prev_price=6000,
                    price=5500,
                    url="https://example.com/listing/789",
                ),
            ],
            price_change_total_unique=5,
            closed_samples=[
                SampleListing(
                    address="321 Pine Rd",
                    city="Sunnyvale",
                    bedrooms=3,
                    bathrooms=2.5,
                    price=5200,
                    days_on_market=21,
                ),
            ],
            closed_total_unique=3,
        )
        html_out = format_pull_email_html(ctx)
        self.assertIn("#dcfce7", html_out)
        self.assertIn("SUCCESS", html_out)
        self.assertIn("Showing 2 of 14", html_out)
        self.assertIn("IQR $5,100–$7,800", html_out)
        self.assertIn("Peninsula", html_out)
        self.assertIn("South Bay", html_out)
        self.assertIn("https://example.com/listing/123", html_out)
        self.assertNotIn("<script>St</script>", html_out)
        self.assertIn("123 Oak &amp; &lt;script&gt;St&lt;/script&gt;", html_out)
        self.assertNotIn("javascript:alert(1)", html_out)
        self.assertIn("-$500 (-8.3%)", html_out)
        self.assertIn("#15803d", html_out)
        self.assertIn("Closed / Off-Market", html_out)
        self.assertIn("21d", html_out)

    def test_collect_pull_highlights_and_active_fallback(self) -> None:
        conn = connect_db(":memory:")
        init_db(conn)
        try:
            r1 = ListingRecord(
                source="housedata",
                source_listing_id="hd1",
                address_line1="100 Cowper St",
                city="Palo Alto",
                state="CA",
                zip_code="94301",
                property_type="Single Family",
                bedrooms=3,
                bathrooms=2,
                square_footage=1800,
                price=8000,
                listed_date="2026-12-01",
                last_seen_date="2026-12-20",
                status="active",
                url="https://example.com/100",
            )
            r2 = ListingRecord(
                source="housedata",
                source_listing_id="hd2",
                address_line1="200 Market St",
                city="San Jose",
                state="CA",
                zip_code="95112",
                property_type="Townhouse",
                bedrooms=3,
                bathrooms=2.5,
                square_footage=1550,
                price=4500,
                listed_date="2026-12-05",
                last_seen_date="2026-12-20",
                status="active",
            )
            s1 = ingest_records(
                conn,
                [r1, r2],
                source="housedata",
                query_scope="peninsula-south-bay:SFH+TH",
                observed_at="2026-12-20T12:00:00Z",
            )
            # Duplicate same property from fallback run should dedup in highlights
            r1_fb = ListingRecord(
                source="homeharvest",
                source_listing_id="hh1",
                address_line1="100 Cowper Street",
                city="Palo Alto",
                state="CA",
                zip_code="94301",
                property_type="Single Family",
                bedrooms=3,
                bathrooms=2,
                square_footage=1800,
                price=8000,
                last_seen_date="2026-12-20",
                status="active",
            )
            s1_fb = ingest_records(
                conn,
                [r1_fb],
                source="homeharvest",
                query_scope="peninsula-south-bay:SFH+TH",
                observed_at="2026-12-20T13:00:00Z",
            )
            hl1 = collect_pull_highlights(conn, [s1.run_id, s1_fb.run_id])
            self.assertEqual(hl1["new_total_unique"], 2)
            self.assertEqual(len(hl1["new_samples"]), 2)
            self.assertEqual(hl1["new_samples"][0].address, "100 Cowper St")
            self.assertIsNotNone(hl1["market_snapshot"])
            self.assertEqual(hl1["market_snapshot"].active_count, 2)
            self.assertEqual(len(hl1["market_snapshot"].subregions), 2)

            # Price drop on r1 and close on r2
            r1_drop = ListingRecord(
                source="housedata",
                source_listing_id="hd1",
                address_line1="100 Cowper St",
                city="Palo Alto",
                state="CA",
                zip_code="94301",
                property_type="Single Family",
                bedrooms=3,
                bathrooms=2,
                square_footage=1800,
                price=7600,
                last_seen_date="2026-12-27",
                status="active",
            )
            s2 = ingest_records(
                conn,
                [r1_drop],
                source="housedata",
                query_scope="peninsula-south-bay:SFH+TH",
                observed_at="2026-12-27T12:00:00Z",
                off_market_grace_runs=1,
            )
            hl2 = collect_pull_highlights(conn, [s2.run_id])
            self.assertEqual(hl2["new_total_unique"], 0)
            self.assertEqual(hl2["price_change_total_unique"], 1)
            self.assertEqual(hl2["price_change_samples"][0].prev_price, 8000.0)
            self.assertEqual(hl2["price_change_samples"][0].price, 7600.0)
            self.assertEqual(hl2["closed_total_unique"], 1)
            self.assertEqual(hl2["closed_samples"][0].address, "200 Market St")

            # No-change run populates active_samples fallback
            s3 = ingest_records(
                conn,
                [r1_drop],
                source="housedata",
                query_scope="peninsula-south-bay:SFH+TH",
                observed_at="2026-12-30T12:00:00Z",
            )
            hl3 = collect_pull_highlights(conn, [s3.run_id])
            self.assertEqual(hl3["new_samples"], [])
            self.assertEqual(hl3["price_change_samples"], [])
            self.assertEqual(len(hl3["active_samples"]), 1)
            self.assertEqual(hl3["active_samples"][0].address, "100 Cowper St")
        finally:
            conn.close()

    def test_send_email_starttls(self) -> None:
        cfg = _base_email_cfg(smtp_port=587, use_ssl=False)
        fake_server = mock.MagicMock()
        mock_smtp = mock.MagicMock()
        mock_smtp.return_value.__enter__.return_value = fake_server
        with mock.patch("rental_tracker.notify.smtplib.SMTP", mock_smtp):
            send_email(cfg, subject="Test Subj", body="Hello body", html_body="<h1>Hello HTML</h1>")
        mock_smtp.assert_called_once_with("smtp.gmail.com", 587, timeout=15)
        fake_server.starttls.assert_called_once()
        fake_server.login.assert_called_once_with("sender@gmail.com", "app-password-1234")
        fake_server.send_message.assert_called_once()
        msg = fake_server.send_message.call_args.args[0]
        self.assertEqual(msg["Subject"], "Test Subj")
        self.assertEqual(msg["From"], "sender@gmail.com")
        self.assertEqual(msg["To"], "dest@example.com")
        self.assertTrue(msg.is_multipart())
        plain_part = msg.get_body(preferencelist=("plain",))
        html_part = msg.get_body(preferencelist=("html",))
        self.assertIsNotNone(plain_part)
        self.assertIsNotNone(html_part)
        self.assertIn("Hello body", plain_part.get_content())
        self.assertIn("<h1>Hello HTML</h1>", html_part.get_content())

    def test_send_email_ssl(self) -> None:
        cfg = _base_email_cfg(smtp_port=465, use_ssl=False)
        fake_server = mock.MagicMock()
        mock_ssl = mock.MagicMock()
        mock_ssl.return_value.__enter__.return_value = fake_server
        with mock.patch("rental_tracker.notify.smtplib.SMTP_SSL", mock_ssl):
            send_email(cfg, subject="SSL Subj", body="Hello SSL")
        mock_ssl.assert_called_once()
        self.assertEqual(mock_ssl.call_args.args[:2], ("smtp.gmail.com", 465))
        fake_server.login.assert_called_once_with("sender@gmail.com", "app-password-1234")
        fake_server.send_message.assert_called_once()

    def test_send_email_incomplete_raises(self) -> None:
        with self.assertRaises(EmailConfigError):
            send_email(EmailConfig(), subject="x", body="y")

    def test_send_pull_notification_swallows_errors_and_skips_when_unconfigured(self) -> None:
        ctx = self._ctx(primary_summary=_sample_summary())
        sent, err = send_pull_notification(EmailConfig(), ctx)
        self.assertFalse(sent)
        self.assertIsNone(err)

        with mock.patch("rental_tracker.notify.send_email", side_effect=OSError("network down")):
            sent, err = send_pull_notification(_base_email_cfg(), ctx)
        self.assertFalse(sent)
        self.assertEqual(err, "OSError: network down")


class TestCLIEmailNotifications(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.db_path = str(Path(self.tmp.name) / "notify.db")
        self.cfg_path = Path(self.tmp.name) / "config.toml"
        self.cfg_path.write_text(
            """
[email]
smtp_host = "smtp.gmail.com"
smtp_port = 587
smtp_username = "sender@gmail.com"
smtp_password = "app-password-1234"
from_address = "sender@gmail.com"
to_addresses = ["dest@example.com"]
""",
            encoding="utf-8",
        )
        self.runner = CliRunner()

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _rec(self, source: str = "housedata", listing_id: str = "id1") -> ListingRecord:
        return ListingRecord(
            source=source,
            source_listing_id=listing_id,
            address_line1="100 Main St",
            city="Palo Alto",
            state="CA",
            zip_code="94301",
            property_type="Single Family",
            bedrooms=3,
            bathrooms=2,
            square_footage=1600,
            price=6500,
            listed_date="2026-12-10",
            last_seen_date="2026-12-31",
            status="active",
        )

    def _invoke(self, args: list[str], *, config_path: Path | None = None, env_extra: dict[str, str] | None = None):
        env = {
            "HOUSEDATA_API_KEY": "hd_test",
            "RENTCAST_API_KEY": "",
            "RENTAL_TRACKER_FALLBACK_SOURCE": "homeharvest",
        }
        if env_extra:
            env.update(env_extra)
        cfg = str(config_path if config_path is not None else self.cfg_path)
        with mock.patch.dict(os.environ, env, clear=False):
            return self.runner.invoke(cli_main, ["--db", self.db_path, "--config", cfg] + args)

    def test_pull_success_sends_email(self) -> None:
        hd_res = FetchResult(records=[self._rec("housedata", "hd1")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.notify.send_email") as mock_send,
        ):
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        mock_send.assert_called_once()
        self.assertIn("Pull SUCCESS (HouseData)", mock_send.call_args.kwargs["subject"])
        self.assertIn("100 Main St", mock_send.call_args.kwargs["body"])
        html_body = mock_send.call_args.kwargs["html_body"]
        self.assertIsNotNone(html_body)
        self.assertIn("100 Main St", html_body)
        self.assertIn("$6,500", html_body)
        self.assertIn("Email summary sent to dest@example.com.", res.output)

    def test_pull_partial_sends_email(self) -> None:
        hd_res = FetchResult(
            records=[self._rec("housedata", "hd1")], api_requests_used=1, partial=True, error_message="Rate limit"
        )
        hh_res = FetchResult(
            records=[self._rec("homeharvest", "hh1")], api_requests_used=1, partial=True, error_message="Timeout"
        )
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res),
            mock.patch("rental_tracker.notify.send_email") as mock_send,
        ):
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        mock_send.assert_called_once()
        self.assertIn("Pull PARTIAL", mock_send.call_args.kwargs["subject"])

    def test_pull_fallback_success_sends_email(self) -> None:
        hd_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="HTTP 429")
        hh_res = FetchResult(records=[self._rec("homeharvest", "hh1")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.cli.HomeHarvestAdapter.fetch", return_value=hh_res),
            mock.patch("rental_tracker.notify.send_email") as mock_send,
        ):
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        mock_send.assert_called_once()
        self.assertIn("SUCCESS (fallback)", mock_send.call_args.kwargs["subject"])

    def test_pull_failed_sends_email_and_preserves_exit_code(self) -> None:
        hd_res = FetchResult(records=[], api_requests_used=0, partial=True, error_message="HTTP 503")
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.notify.send_email") as mock_send,
        ):
            res = self._invoke(["pull", "--source", "housedata", "--fallback", "none", "--city", "Palo Alto"])
        self.assertNotEqual(res.exit_code, 0)
        mock_send.assert_called_once()
        self.assertIn("Pull FAILED", mock_send.call_args.kwargs["subject"])
        self.assertIn("HTTP 503", mock_send.call_args.kwargs["body"])

    def test_pull_dry_run_and_no_notify_skip_email(self) -> None:
        with mock.patch("rental_tracker.notify.send_email") as mock_send:
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto", "--dry-run"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        mock_send.assert_not_called()

        hd_res = FetchResult(records=[self._rec("housedata", "hd1")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.notify.send_email") as mock_send,
        ):
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto", "--no-notify"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        mock_send.assert_not_called()

    def test_smtp_error_warns_without_failing_pull(self) -> None:
        hd_res = FetchResult(records=[self._rec("housedata", "hd1")], api_requests_used=1)
        with (
            mock.patch("rental_tracker.cli.HouseDataAdapter.fetch", return_value=hd_res),
            mock.patch("rental_tracker.notify.send_email", side_effect=RuntimeError("SMTP auth failed")),
        ):
            res = self._invoke(["pull", "--source", "housedata", "--city", "Palo Alto"])
        self.assertEqual(res.exit_code, 0, msg=res.output)
        self.assertIn("Warning: failed to send summary email: RuntimeError: SMTP auth failed", res.output)

    def test_test_email_command(self) -> None:
        empty_cfg = Path(self.tmp.name) / "empty.toml"
        empty_cfg.write_text("", encoding="utf-8")
        with mock.patch.dict(os.environ, {}, clear=True):
            res_missing = self.runner.invoke(cli_main, ["--db", self.db_path, "--config", str(empty_cfg), "test-email"])
        self.assertNotEqual(res_missing.exit_code, 0)
        self.assertIn("Incomplete email config", res_missing.output)

        with mock.patch("rental_tracker.cli.send_email") as mock_send:
            res_ok = self._invoke(["test-email"])
        self.assertEqual(res_ok.exit_code, 0, msg=res_ok.output)
        mock_send.assert_called_once()
        self.assertIn("Test email sent to dest@example.com via smtp.gmail.com:587.", res_ok.output)


if __name__ == "__main__":
    unittest.main()
