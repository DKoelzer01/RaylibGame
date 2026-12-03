import os, sys, unittest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_agent

class SamplingTests(unittest.TestCase):
    def test_default(self):
        self.assertEqual(mini_agent.sampling_params({}), {"temperature": 0.2})

    def test_override_and_add(self):
        p = mini_agent.sampling_params({"LLM_SAMPLING": '{"temperature": 0.7, "top_p": 0.8, "top_k": 20, "min_p": 0.0, "presence_penalty": 1.5}'}); self.assertEqual(p, {"temperature": 0.7, "top_p": 0.8, "top_k": 20, "min_p": 0.0, "presence_penalty": 1.5})

    def test_bad_json_keeps_default(self):
        for raw in ("not json", "[1, 2]", "   "): self.assertEqual(mini_agent.sampling_params({"LLM_SAMPLING": raw}), {"temperature": 0.2})

if __name__ == "__main__": unittest.main()
