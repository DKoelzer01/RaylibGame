"""Drawing-only checks for #6014: foot band lifted, the ragged side cut moves with the water. Run: python3 -I tests/hooks/test_fall_fray_fan.py"""
import os, unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')

def read(rel):
    with open(os.path.join(ROOT, rel)) as f:
        return f.read()

class FallFrayFan(unittest.TestCase):
    def test_side_cut_moves_with_the_water(self):
        for line in read('resources/waterfall.fs').splitlines():
            if 'float holes =' in line:
                self.assertIn('phase', line)
                return
        self.fail('no holes line')
    def test_foot_band_lies_over_the_pool(self):
        src = read('src/space/waterfalls.cpp')
        self.assertIn('Vector3Scale(fall.fr.up, kBandLiftM)', src)
        self.assertIn('PutFootBand(world, *p, fall);', src)
        self.assertIn('sh.band[', src)

if __name__ == '__main__':
    unittest.main()
