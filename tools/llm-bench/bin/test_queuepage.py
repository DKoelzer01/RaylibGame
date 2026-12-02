"""Test suite for queuepage module."""

import hashlib
import json
import os
import sys
import tempfile
import unittest
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import queuepage


def mk(J, id, job, status=None, result=None, runlog=None):
    """Helper to write job files for testing."""
    os.makedirs(f"{J}/{id}", exist_ok=True)
    with open(f"{J}/{id}/job.json", "w") as f:
        json.dump(job, f, indent=1)
    if status is not None:
        with open(f"{J}/{id}/status.json", "w") as f:
            json.dump(status, f, indent=1)
    if result is not None:
        with open(f"{J}/{id}/result.json", "w") as f:
            json.dump(result, f, indent=1)
    if runlog is not None:
        with open(f"{J}/{id}/run.log", "w") as f:
            f.write(runlog)


class TestQueuePage(unittest.TestCase):
    """Tests for queuepage module."""

    def test_collect(self):
        """Test collect function with various job states."""
        with tempfile.TemporaryDirectory() as J:
            # Job "a": running, with lane 2
            mk(J, "a",
               {"session": "S", "name": "n1", "created": "2026-12-02T01:00:00Z"},
               {"state": "running", "message": "started (lane 2)"})

            # Job "b": running, with children
            mk(J, "b",
               {"name": "n2", "plan": "auto", "children": ["b-p1", "b-p2"]},
               {"state": "running"})

            # Job "b-p1": done, with result and runlog
            mk(J, "b-p1",
               {"parent": "b"},
               {"state": "done"},
               {"status": "tests_pass", "wall_s": 5},
               "x\n{\"time\":\"t\",\"run\":\"R1\"}\n")

            # Job "b-p2": queued
            mk(J, "b-p2",
               {"parent": "b"},
               {"state": "queued"})

            # "batches" directory without job.json
            os.makedirs(f"{J}/batches", exist_ok=True)

            now = datetime(2026, 12, 2, 1, 2, 5, tzinfo=timezone.utc)
            q = queuepage.collect(J, now)

            # Check active ids
            active_ids = [r["id"] for r in q["active"]]
            self.assertEqual(active_ids, ["a", "b", "b-p2"])

            # Check row "a": lane 2, wait_s 125
            row_a = next(r for r in q["active"] if r["id"] == "a")
            self.assertEqual(row_a["lane"], 2)
            self.assertEqual(row_a["wait_s"], 125)

            # Check row "b": chunks 2, chunks_done 1
            row_b = next(r for r in q["active"] if r["id"] == "b")
            self.assertEqual(row_b["chunks"], 2)
            self.assertEqual(row_b["chunks_done"], 1)

            # Check recent
            self.assertEqual(len(q["recent"]), 1)
            recent_row = q["recent"][0]
            self.assertEqual(recent_row["id"], "b-p1")
            self.assertEqual(recent_row["status"], "tests_pass")

            # Check trace_url
            expected_trace = "http://192.168.4.29:3040/project/local-model/traces/" + hashlib.sha256(b"R1").hexdigest()[:32]
            self.assertEqual(recent_row["trace"], expected_trace)
            self.assertTrue(recent_row["trace"].endswith(hashlib.sha256(b"R1").hexdigest()[:32]))

    def test_render_escapes(self):
        """Test that render properly escapes HTML."""
        with tempfile.TemporaryDirectory() as J:
            # Create job with wait_s=125 (2m 5s)
            mk(J, "test",
               {"name": "<b>x</b>", "created": "2026-12-02T01:00:00Z"},
               {"state": "queued"})

            now = datetime(2026, 12, 2, 1, 2, 5, tzinfo=timezone.utc)
            q = queuepage.collect(J, now)

            html = queuepage.render(q)

            # Check that escaped version is in the page
            self.assertIn("&lt;b&gt;x&lt;/b&gt;", html)
            # Check that raw version is NOT in the page
            self.assertNotIn("<b>x</b>", html)
            # Check that wait_s is formatted correctly
            self.assertIn("2m 5s", html)

    def test_write(self):
        """Test that write creates queue.json and queue.html."""
        with tempfile.TemporaryDirectory() as J:
            with tempfile.TemporaryDirectory() as out:
                now = datetime.now(timezone.utc)
                queuepage.write(J, out, now)

                # Check queue.json exists and is valid
                queue_json_path = os.path.join(out, "queue.json")
                self.assertTrue(os.path.isfile(queue_json_path))
                q = json.load(open(queue_json_path, "r"))
                self.assertIn("active", q)

                # Check queue.html exists
                queue_html_path = os.path.join(out, "queue.html")
                self.assertTrue(os.path.isfile(queue_html_path))

    def test_render_rows(self):
        """Test render with active and recent rows."""
        q = {"updated": "2026-12-02T01:02:05Z", "active": [ {"id": "J1", "session": "S", "name": "N1", "plan": "auto", "parent": "", "state": "running", "message": "m", "lane": 1, "wait_s": 5, "chunks": 0, "chunks_done": 0}, {"id": "J1-p1", "session": "S", "name": "N2", "plan": "off", "parent": "J1", "state": "queued", "message": "", "lane": None, "wait_s": None, "chunks": 0, "chunks_done": 0} ], "recent": [ {"id": "J0", "session": "S", "name": "N0", "status": "tests_pass", "wall_s": 9, "trace": "http://h/t/abc"} ]}
        page = queuepage.render(q)
        self.assertIn('<a href="http://h/t/abc">trace</a>', page)
        self.assertIn("<td>J0</td>", page)
        self.assertIn("<td>J1</td>", page)
        self.assertIn("&nbsp;&nbsp;↳ J1-p1", page)
        self.assertEqual(page.count('class="chunk"'), 1)
        self.assertNotIn("<q>", page)

    def test_run_name_last(self):
        """Test run_name returns the last run from run.log."""
        with tempfile.TemporaryDirectory() as J:
            runlog = "x\n{\"time\":\"a\",\"run\":\"R1\"}\n{\"time\":\"b\",\"run\":\"R2\"}\n"
            with open(f"{J}/run.log", "w") as f:
                f.write(runlog)
            self.assertEqual(queuepage.run_name(J), "R2")


if __name__ == "__main__":
    unittest.main()
