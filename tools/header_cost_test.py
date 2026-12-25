import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import header_cost


def _write(root, rel, text):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


class HeaderCostTest(unittest.TestCase):
    def test_parse_includes_quoted_only(self):
        text = '#include "x.h"\n#include <vector>\n  # include "y.h"\n'
        self.assertEqual(header_cost.parse_includes(text), ["x.h", "y.h"])

    def test_transitive_and_cycle(self):
        with TemporaryDirectory() as root:
            _write(root, "src/a.h", "")
            _write(root, "src/b.h", '#include "a.h"\n')
            _write(root, "src/sub/c.h", '#include "../b.h"\n')
            _write(root, "src/d.h", '#include "e.h"\n')
            _write(root, "src/e.h", '#include "d.h"\n')
            _write(root, "src/main.cpp", '#include "b.h"\n')
            _write(root, "tests/t.cpp", '#include "sub/c.h"\n#include "d.h"\n#include <vector>\n')
            headers, cpps = header_cost.discover_files(root)
            counts = header_cost.count_includers(root, headers, cpps)
            self.assertEqual(counts["src/a.h"], 2)
            self.assertEqual(counts["src/b.h"], 2)
            self.assertEqual(counts["src/sub/c.h"], 1)
            self.assertEqual(counts["src/d.h"], 1)
            self.assertEqual(counts["src/e.h"], 1)

    def test_rank_product_order(self):
        result = header_cost.rank(
            ["src/a.h", "src/b.h"],
            {"src/a.h": 2, "src/b.h": 1},
            {"src/a.h": 1, "src/b.h": 3},
        )
        self.assertEqual(result, [("src/b.h", 3, 1, 3), ("src/a.h", 1, 2, 2)])

    def test_resolve_relative_then_basename(self):
        headers = ["src/a.h", "src/b.h", "src/sub/c.h", "src/d.h", "src/e.h"]
        self.assertEqual(
            header_cost.resolve_include("src/main.cpp", "a.h", headers, "src"),
            "src/a.h",
        )
        self.assertEqual(
            header_cost.resolve_include("src/sub/c.h", "../b.h", headers, "src"),
            "src/b.h",
        )


if __name__ == "__main__":
    unittest.main()
