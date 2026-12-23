#!/usr/bin/env python3
"""Test mini_agent chat_fit context overflow handling (#2926)."""
import hashlib
import io
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_agent
import urllib.error


def err(code, text):
    """Return an HTTPError with the given code and text body."""
    return urllib.error.HTTPError("http://x", code, "Bad Request", None, io.BytesIO(text.encode()))


class TestMiniAgent(unittest.TestCase):
    def setUp(self):
        self.messages = [
            {"role": "system", "content": "s"},
            {"role": "user", "content": "u"},
            {"role": "tool", "content": "x" * 3000},
            {"role": "assistant", "content": "a"},
            {"role": "user", "content": "b"},
            {"role": "assistant", "content": "c"},
            {"role": "user", "content": "d"}
        ]

    def test_retries_once_on_context_400(self):
        """chat_fit should retry once on context 400, trimming and returning the second response."""
        call_count = [0]

        def mock_chat(messages):
            call_count[0] += 1
            if call_count[0] == 1:
                raise err(400, '{"error":{"message":"request (32827 tokens) exceeds the available context size (32768 tokens)"}}')
            return {"role": "assistant", "content": "ok"}

        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        import types
        ag.a = types.SimpleNamespace(ctx_chars=2000)
        ag.stats = {}
        ag.chat = mock_chat

        result = ag.chat_fit(self.messages)

        self.assertEqual(result["content"], "ok")
        self.assertEqual(ag.stats["ctx_retries"], 1)
        self.assertLess(len(self.messages[2]["content"]), 3000)

    def test_other_400_raises(self):
        """chat_fit should raise on non-context 400 errors."""
        def mock_chat(messages):
            raise err(400, "bad json")

        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        import types
        ag.a = types.SimpleNamespace(ctx_chars=2000)
        ag.stats = {}
        ag.chat = mock_chat

        with self.assertRaises(urllib.error.HTTPError):
            ag.chat_fit(self.messages)

    def test_second_overflow_raises(self):
        """chat_fit should raise if the second call also fails with context 400."""
        def mock_chat(messages):
            raise err(400, '{"error":{"message":"request (32827 tokens) exceeds the available context size (32768 tokens)"}}')

        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        import types
        ag.a = types.SimpleNamespace(ctx_chars=2000)
        ag.stats = {}
        ag.chat = mock_chat

        with self.assertRaises(urllib.error.HTTPError):
            ag.chat_fit(self.messages)

    def test_trim_tool_call_args(self):
        """trim should shorten assistant tool call arguments over 400 chars."""
        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        big = json.dumps({"path": "src/a.cpp", "old": "x" * 3000, "new": "y" * 3000})
        messages = [{"role": "system", "content": "s"}, {"role": "user", "content": "u"}, {"role": "assistant", "content": "", "tool_calls": [{"id": "1", "type": "function", "function": {"name": "edit", "arguments": big}}]}, {"role": "tool", "content": "ok"}, {"role": "assistant", "content": "a"}, {"role": "user", "content": "b"}, {"role": "assistant", "content": "c"}, {"role": "user", "content": "d"}]
        ag.trim(messages, 4000)
        assert "_trimmed" in messages[2]["tool_calls"][0]["function"]["arguments"]
        assert sum(len(json.dumps(m)) for m in messages) < 2400
        assert messages[2]["tool_calls"][0]["function"]["name"] == "edit"

    def _logged(self, ag):
        """(#4061) parse the transcript log into a list of records."""
        return [json.loads(l) for l in ag.log.getvalue().splitlines()]

    def test_log_call_first_full(self):
        """(#4061) the first log_call writes the full messages list as the delta."""
        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        ag.log = io.StringIO()
        ag._prev_msgs = None
        ag.stats = {"steps": 3}
        ag.log_call(self.messages)
        rec = self._logged(ag)[0]
        self.assertEqual(rec["delta"], self.messages)
        self.assertEqual(rec["messages_sha256"], hashlib.sha256(json.dumps(self.messages).encode()).hexdigest())
        self.assertEqual(rec["step"], 3)

    def test_log_call_delta(self):
        """(#4061) subsequent log_calls write only the changed or new messages as a delta."""
        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        ag.log = io.StringIO()
        ag._prev_msgs = None
        ag.stats = {"steps": 1}
        msgs = [dict(m) for m in self.messages]
        ag.log_call(msgs)
        msgs[1]["content"] = "u2"
        msgs.append({"role": "user", "content": "e"})
        ag.log_call(msgs)
        rec = self._logged(ag)[1]
        self.assertEqual([d["i"] for d in rec["delta"]], [1, 7])
        self.assertEqual(rec["delta"][0]["m"], msgs[1])
        self.assertEqual(rec["delta"][1]["m"], msgs[7])

    def test_log_call_cap_first_and_delta(self):
        """(#4061) when the delta exceeds LOG_DELTA_CAP, it is truncated without mutating the live messages."""
        old_cap = mini_agent.LOG_DELTA_CAP
        try:
            mini_agent.LOG_DELTA_CAP = 500
            ag = mini_agent.Agent.__new__(mini_agent.Agent)
            ag.log = io.StringIO()
            ag._prev_msgs = None
            ag.stats = {"steps": 1}
            msgs = [{"role": "user", "content": "x" * 5000}]
            ag.log_call(msgs)
            rec0 = self._logged(ag)[0]
            self.assertTrue(rec0["truncated"])
            self.assertEqual(rec0["delta"][0]["content"][:4000], "x" * 4000)
            self.assertIn("5000 chars", rec0["delta"][0]["content"])
            self.assertIn(hashlib.sha256(("x" * 5000).encode("utf-8")).hexdigest(), rec0["delta"][0]["content"])
            self.assertEqual(msgs[0]["content"], "x" * 5000)
            msgs.append({"role": "user", "content": "y" * 5000})
            ag.log_call(msgs)
            rec1 = self._logged(ag)[1]
            self.assertTrue(rec1["truncated"])
            self.assertEqual(rec1["delta"][0]["m"]["content"][:4000], "y" * 4000)
            self.assertEqual(msgs[1]["content"], "y" * 5000)
        finally:
            mini_agent.LOG_DELTA_CAP = old_cap

    def test_tool_rec(self):
        """(#4061) tool_rec builds a transcript record and truncates very large outputs."""
        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        ag.stats = {"steps": 4}
        rec = ag.tool_rec("read", {"path": "src/a.cpp"}, "o" * 5000)
        self.assertEqual(rec["out"], "o" * 5000)
        self.assertEqual(rec["out_len"], 5000)
        self.assertEqual(rec["out_sha256"], hashlib.sha256(("o" * 5000).encode("utf-8")).hexdigest())
        self.assertNotIn("truncated", rec)
        rec = ag.tool_rec("grep", "x", "b" * 70000)
        self.assertTrue(rec["truncated"])
        self.assertEqual(rec["out_len"], 70000)

    def test_prompt_version_and_quant(self):
        """(#4061) prompt_version extracts the rules block and quant_of parses model names."""
        ag = mini_agent.Agent.__new__(mini_agent.Agent)
        ag.spec = "pre <!-- model-rules:start -->RULES<!-- model-rules:end --> post"
        ag.task = {"base": "abc123"}
        pv = ag.prompt_version()
        self.assertEqual(pv["invariants"], hashlib.sha256("RULES".encode("utf-8")).hexdigest()[:16])
        self.assertEqual(pv["base"], "abc123")
        self.assertEqual(pv["mini_agent"], mini_agent.file_sha(mini_agent.__file__))
        self.assertEqual(mini_agent.quant_of("Qwen3.5-9B-Q4_K_M"), "q4_k_m")
        self.assertIsNone(mini_agent.quant_of("local"))

    def test_sampling_params(self):
        """(#2972) temperature 0.2 unless LLM_SAMPLING holds a JSON object."""
        for raw in ("", "   ", "not json", "[1, 2]", '"temperature": 0.6'):
            self.assertEqual(mini_agent.sampling_params({"LLM_SAMPLING": raw}), {"temperature": 0.2})
        self.assertEqual(mini_agent.sampling_params({}), {"temperature": 0.2})
        self.assertEqual(mini_agent.sampling_params({"LLM_SAMPLING": '{"temperature": 0.7, "top_k": 20}'}),
                         {"temperature": 0.7, "top_k": 20})


if __name__ == "__main__":
    unittest.main()
