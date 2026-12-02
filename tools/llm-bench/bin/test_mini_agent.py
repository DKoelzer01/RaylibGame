#!/usr/bin/env python3
"""Test mini_agent chat_fit context overflow handling (#2926)."""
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


if __name__ == "__main__":
    unittest.main()
