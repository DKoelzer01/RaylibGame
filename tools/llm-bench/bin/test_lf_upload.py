"""lf_upload.session_id (#2945)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lf_upload


class SessionId(unittest.TestCase):
    def test_slash(self):
        self.assertEqual(lf_upload.session_id("UI/UX and Adventure"), "UI-UX and Adventure")

    def test_plain(self):
        self.assertEqual(lf_upload.session_id("Deweyserver Infrastructure"), "Deweyserver Infrastructure")

    def test_none(self):
        self.assertEqual(lf_upload.session_id(None), "")


if __name__ == "__main__":
    unittest.main()
