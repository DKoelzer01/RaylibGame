"""Drawing-only checks for #6014: foot discs lifted/capped, shader fray static. Run: python3 -I tests/hooks/test_fall_fray_fan.py"""
import os, unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')

def read(rel):
    with open(os.path.join(ROOT, rel)) as f:
        return f.read()

class FallFrayFan(unittest.TestCase):
    def test_fray_has_no_moving_phase(self):
        for line in read('resources/waterfall.fs').splitlines():
            if 'float fray =' in line:
                self.assertNotIn('phase', line)
                self.assertIn('fallen', line)
                return
        self.fail('no fray line')
    def test_discs_lifted_and_capped(self):
        src = read('src/space/waterfalls.cpp')
        self.assertIn('0.06f + liftM', src)
        self.assertIn('std::min(kFootFoamM * (0.7f + 0.6f * size), 0.5f)', src)
        self.assertIn('0.04f * (float)((seed >> 16) & 255u) / 255.0f', src)

if __name__ == '__main__':
    unittest.main()
