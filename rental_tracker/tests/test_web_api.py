"""Integration tests for FastAPI backend endpoints using direct ASGI calls (no httpx needed)."""

import asyncio
import json
import tempfile
import unittest
from pathlib import Path

from rental_tracker.web.app import create_app


async def _asgi_call(app, method: str, path: str, query: str = "") -> tuple[int, bytes, dict[str, str]]:
    messages = []
    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": method,
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("utf-8"),
        "query_string": query.encode("utf-8"),
        "headers": [(b"host", b"testserver")],
        "server": ("testserver", 80),
        "client": ("127.0.0.1", 12345),
    }

    sent_request = False
    disconnect_event = asyncio.Event()

    async def receive():
        nonlocal sent_request
        if not sent_request:
            sent_request = True
            return {"type": "http.request", "body": b"", "more_body": False}
        await disconnect_event.wait()
        return {"type": "http.disconnect"}

    async def send(msg):
        messages.append(msg)
        if msg.get("type") == "http.response.body" and not msg.get("more_body", False):
            disconnect_event.set()

    await app(scope, receive, send)
    start = next(m for m in messages if m["type"] == "http.response.start")
    body = b"".join(m.get("body", b"") for m in messages if m["type"] == "http.response.body")
    headers = {k.decode("latin1").lower(): v.decode("latin1") for k, v in start.get("headers", [])}
    return int(start["status"]), body, headers


class TestWebAPI(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.db_path = Path(self.tmp.name) / "api_test.db"
        self.app = create_app(db_path=self.db_path, monthly_cap=45)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_full_api_flow(self) -> None:
        status, html, _ = asyncio.run(_asgi_call(self.app, "GET", "/"))
        self.assertEqual(status, 200)
        self.assertIn(b"BayRent Archive", html)

        status, body, _ = asyncio.run(_asgi_call(self.app, "POST", "/api/demo/seed"))
        self.assertEqual(status, 200)
        seeded = json.loads(body)
        self.assertEqual(seeded["properties_seeded"], 160)

        status, body, _ = asyncio.run(_asgi_call(self.app, "GET", "/api/meta"))
        self.assertEqual(status, 200)
        meta = json.loads(body)
        self.assertEqual(meta["property_count"], 160)
        self.assertEqual(meta["quota"]["cap"], 45)
        self.assertEqual(meta["default_focus"]["subregions"], ["Peninsula", "South Bay"])

        status, body, _ = asyncio.run(
            _asgi_call(
                self.app,
                "GET",
                "/api/listings",
                "mode=period&active_from=2026-06-01&active_to=2026-08-31&min_sqft=1500&property_types=Single+Family",
            )
        )
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertGreater(data["total"], 0)
        self.assertTrue(len(data["map_pins"]) > 0)
        pid = data["items"][0]["property_id"]

        status, body, _ = asyncio.run(_asgi_call(self.app, "GET", "/api/aggregates", "granularity=month&group_by=city"))
        self.assertEqual(status, 200)
        agg = json.loads(body)
        self.assertEqual(len(agg["time_series"]), 12)
        self.assertGreater(len(agg["breakdown"]), 0)

        status, body, _ = asyncio.run(_asgi_call(self.app, "GET", f"/api/properties/{pid}"))
        self.assertEqual(status, 200)
        detail = json.loads(body)
        self.assertEqual(detail["property"]["property_id"], pid)
        self.assertTrue(len(detail["events"]) >= 1)

        status, body, hdrs = asyncio.run(_asgi_call(self.app, "GET", "/api/export.csv", "property_types=Townhouse"))
        self.assertEqual(status, 200)
        self.assertIn("text/csv", hdrs.get("content-type", ""))
        self.assertIn(b"Townhouse", body)

        status, body, _ = asyncio.run(_asgi_call(self.app, "DELETE", "/api/demo"))
        self.assertEqual(status, 200)
        cleared = json.loads(body)
        self.assertEqual(cleared["properties_deleted"], 160)


if __name__ == "__main__":
    unittest.main()
