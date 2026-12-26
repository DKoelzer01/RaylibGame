#!/usr/bin/env python3
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan_rule as pr

OFFERED = {"purposes": ["house", "farm"], "sizes": ["small", "large"],
           "roofs": ["gable", "flat"], "windows": ["low", "high"],
           "decor": ["low", "high"]}


class Predict(unittest.TestCase):
    def test_basic_fields(self):
        self.assertEqual(pr.predict("a small gable house with low windows and high decor", OFFERED),
                         {"purpose": "house", "size": "small", "roof": "gable",
                          "windows": "low", "decor": "high"})

    def test_last_offered_wins(self):
        self.assertEqual(pr.predict("not a farm, a house; small then large", OFFERED),
                         {"purpose": "house", "size": "large"})

    def test_storeys_digit_word_and_hyphen(self):
        self.assertEqual(pr.predict("a 4 storeys house", OFFERED), {"storeys": 4, "purpose": "house"})
        self.assertEqual(pr.predict("a two-storey house", OFFERED), {"storeys": 2, "purpose": "house"})
        self.assertEqual(pr.predict("three storeys please", OFFERED), {"storeys": 3})

    def test_shared_value_one_field(self):
        self.assertEqual(pr.predict("low windows, high decor", OFFERED),
                         {"windows": "low", "decor": "high"})
        self.assertEqual(pr.predict("windows: low, decor: high", OFFERED),
                         {"windows": "low", "decor": "high"})
        self.assertEqual(pr.predict("low windows and high decor", OFFERED),
                         {"windows": "low", "decor": "high"})

    def test_medium_maps_to_med(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("medium windows", offered), {"windows": "med"})
        self.assertEqual(pr.predict("medium decor", offered), {"decor": "med"})
        self.assertEqual(pr.predict("a medium house", offered),
                         {"size": "medium", "purpose": "house"})

    def test_storeys_preceding_number_wins_and_story(self):
        self.assertEqual(pr.predict("two storeys, one gable roof", OFFERED),
                         {"storeys": 2, "roof": "gable"})
        self.assertEqual(pr.predict("two story house", OFFERED),
                         {"storeys": 2, "purpose": "house"})

    def test_no_roof_gives_none(self):
        offered = {"purposes": ["house", "watchpost"], "sizes": ["small", "medium"],
                   "roofs": ["gable", "flat", "none"], "windows": ["low", "high"],
                   "decor": ["low", "high"]}
        self.assertEqual(pr.predict("A medium watchpost of one storey with no roof.", offered),
                         {"size": "medium", "purpose": "watchpost", "storeys": 1, "roof": "none"})
        self.assertEqual(pr.predict("a house not roofed with a dome",
                                    dict(offered, roofs=["dome", "none"])),
                         {"purpose": "house", "roof": "dome"})
        self.assertEqual(pr.predict("no roof, a gable roof", offered), {"roof": "gable"})
        self.assertEqual(pr.predict("a house with no roof", OFFERED), {"purpose": "house"})

    def test_size_word_next_to_windows_is_not_size(self):
        offered = {"purposes": ["house", "watchpost", "storage"],
                   "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a tall watchpost with small windows", offered),
                         {"purpose": "watchpost"})
        self.assertEqual(pr.predict("a house with large windows", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a large house with small windows", offered),
                         {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a small storage with med decor", offered),
                         {"size": "small", "purpose": "storage", "decor": "med"})

    def test_size_after_windows_with_own_value_is_size(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("high windows small house with a gable roof", offered),
                         {"windows": "high", "size": "small", "purpose": "house",
                          "roof": "gable"})
        self.assertEqual(pr.predict("low windows large house", offered),
                         {"windows": "low", "size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a house with low windows large in size", offered),
                         {"windows": "low", "size": "large", "purpose": "house"})

    def test_without_a_roof_gives_none(self):
        offered = {"purposes": ["house"], "sizes": ["small"],
                   "roofs": ["gable", "flat", "none"], "windows": ["low", "high"],
                   "decor": ["low", "high"]}
        self.assertEqual(pr.predict("a house without a roof", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house without a roof decorations", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a house without a roof garden", offered),
                         {"purpose": "house"})

    def test_size_only_directly_before_windows(self):
        offered = {"purposes": ["house", "storage", "watchpost"],
                   "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("lots of windows large house", offered),
                         {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a house with many windows large in size", offered),
                         {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a house with no windows small in size", offered),
                         {"size": "small", "purpose": "house"})
        self.assertEqual(pr.predict("a storage without windows small", offered),
                         {"size": "small", "purpose": "storage"})
        self.assertEqual(pr.predict("high windows small house with a gable roof", offered),
                         {"windows": "high", "size": "small", "purpose": "house", "roof": "gable"})
        self.assertEqual(pr.predict("a house with large windows", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a tall watchpost with small windows", offered),
                         {"purpose": "watchpost"})
        self.assertEqual(pr.predict("a large house with small windows", offered),
                         {"size": "large", "purpose": "house"})
        med_only = dict(offered, windows=["med"])
        self.assertEqual(pr.predict("low windows large house", med_only),
                         {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a storage with medium windows large in size", med_only),
                         {"windows": "med", "size": "large", "purpose": "storage"})
        no_windows = dict(offered, windows=[])
        self.assertEqual(pr.predict("a storage with medium windows large in size", no_windows),
                         {"size": "large", "purpose": "storage"})

    def test_without_roof_allowlist(self):
        offered = {"purposes": ["house", "workshop"],
                   "sizes": ["small", "large"],
                   "roofs": ["gable", "flat", "none"], "windows": ["low", "high"],
                   "decor": ["low", "high"]}
        self.assertEqual(pr.predict("a house without a roof terrace", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house without a roof hatch", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a workshop without roof beams", offered), {"purpose": "workshop"})
        self.assertEqual(pr.predict("a house without a roof", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house without roof", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house without a roof please", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house without a roof and high windows", offered),
                         {"purpose": "house", "roof": "none", "windows": "high"})
        self.assertEqual(pr.predict("a house with no roof garden", offered), {"purpose": "house"})

    def test_medium_windows_never_size(self):
        offered = {"purposes": ["house", "storage"],
                   "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat"], "windows": ["low", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with medium windows", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a house with medium windows",
                                    dict(offered, windows=["low"])),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a house with medium windows",
                                    dict(offered, windows=[])),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a storage with medium windows",
                                    dict(offered, windows=[])),
                         {"purpose": "storage"})
        self.assertEqual(pr.predict("a storage with medium windows large in size", offered),
                         {"size": "large", "purpose": "storage"})

    def test_value_next_to_other_field_not_taken(self):
        decor_only = dict(OFFERED, windows=["high"], decor=["low", "high"])
        windows_only = dict(OFFERED, windows=["low", "high"], decor=["high"])
        self.assertEqual(pr.predict("a small house with low windows", decor_only),
                         {"size": "small", "purpose": "house"})
        self.assertEqual(pr.predict("a small house with low decor", windows_only),
                         {"size": "small", "purpose": "house"})
        self.assertEqual(pr.predict("low decor", decor_only), {"decor": "low"})
        self.assertEqual(pr.predict("low windows", windows_only), {"windows": "low"})

    def test_no_roof_decorations_is_not_none(self):
        offered = {"purposes": ["house"], "sizes": ["small"],
                   "roofs": ["gable", "flat", "none"], "windows": ["low", "high"],
                   "decor": ["low", "high"]}
        self.assertEqual(pr.predict("no roof decorations", offered), {})
        self.assertEqual(pr.predict("a house with no roof decorations", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("no roof windows", offered), {})
        self.assertEqual(pr.predict("with no roof.", offered), {"roof": "none"})
        self.assertEqual(pr.predict("no roof, please", offered), {"roof": "none"})

    def test_no_roof_with_following_words(self):
        offered = {"purposes": ["house", "storage", "workshop"],
                   "sizes": ["small", "large"],
                   "roofs": ["gable", "flat", "none"], "windows": ["low", "high"],
                   "decor": ["low", "high"]}
        self.assertEqual(pr.predict("a house with no roof and large windows", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house with no roof please", offered),
                         {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("no roof on the large storage", offered),
                         {"size": "large", "purpose": "storage", "roof": "none"})
        self.assertEqual(pr.predict("a large workshop with no roof for the smoke", offered),
                         {"size": "large", "purpose": "workshop", "roof": "none"})
        self.assertEqual(pr.predict("a house without a roof garden", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a small house without a roof, high windows", offered),
                         {"size": "small", "purpose": "house", "roof": "none",
                          "windows": "high"})

    def test_value_beside_other_field_with_matched_field_present(self):
        decor_only = dict(OFFERED, windows=["high"], decor=["low", "high"])
        windows_only = dict(OFFERED, windows=["low", "high"], decor=["high"])
        self.assertEqual(pr.predict("low windows and decor", decor_only), {"decor": "low"})
        self.assertEqual(pr.predict("low decor and windows", windows_only), {"windows": "low"})

    def test_synonym_phrases(self):
        offered = {"purposes": ["house", "storage"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "barrel", "cone", "sawtooth"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house of moderate size", offered), {"size": "medium", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a single-sloped roof", offered), {"roof": "shed", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a jagged zigzag roof", offered), {"roof": "sawtooth", "purpose": "house"})
        self.assertEqual(pr.predict("a house with windows near the ground", offered), {"windows": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with lots of decoration", offered), {"decor": "high", "purpose": "house"})
        self.assertEqual(pr.predict("a place for keeping things", offered), {"purpose": "storage"})

    def test_synonym_single_words(self):
        offered = {"purposes": ["house", "workshop"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "barrel", "cone", "sawtooth"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a spacious house", offered), {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a tiny house", offered), {"size": "small", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a curved roof", offered), {"roof": "barrel", "purpose": "house"})
        self.assertEqual(pr.predict("a house with tall windows", offered), {"windows": "high", "purpose": "house"})
        self.assertEqual(pr.predict("a house with short windows", offered), {"windows": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with sparse decoration", offered), {"decor": "low", "purpose": "house"})

    def test_synonym_only_when_offered(self):
        offered = {"purposes": ["house"], "sizes": ["small"],
                   "roofs": ["flat"], "windows": ["low"], "decor": ["low"]}
        self.assertEqual(pr.predict("a spacious house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a curved roof", offered), {"purpose": "house"})

    def test_typo_tolerance(self):
        offered = {"purposes": ["house", "workshop"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "barrel", "cone", "sawtooth"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with high wndows", offered), {"windows": "high", "purpose": "house"})
        self.assertEqual(pr.predict("a lrage house", offered), {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a workshp", offered), {"purpose": "workshop"})
        self.assertEqual(pr.predict("meduim windows", offered), {"windows": "med"})

    def test_four_wrong_values(self):
        offered = {"purposes": ["shrine", "watchpost", "storage"],
                   "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat", "shed", "none"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        result = pr.predict("Its a smal shrine with no roof and low windoes.", offered)
        self.assertEqual(result.get("purpose"), "shrine")
        self.assertEqual(result.get("roof"), "none")
        self.assertNotIn("decor", result)
        self.assertEqual(pr.predict("Build a medium watchpost with 1 storey, a flat roof and med decor, costing 613 and in worn condition, actually make it medium-sized, not large or small.", offered),
                         {"purpose": "watchpost", "size": "medium", "storeys": 1,
                          "roof": "flat", "decor": "med"})
        result = pr.predict("Build a medium storage shed, actually make it a large one with med decor please.", offered)
        self.assertEqual(result, {"purpose": "storage", "size": "large", "decor": "med"})
        self.assertEqual(pr.predict("Build a storage with a shed roof, actually a flat roof, with high decor and med windows.", offered),
                         {"purpose": "storage", "roof": "flat", "decor": "high",
                          "windows": "med"})

    def test_med_windows_without_med_offered_binds_to_nothing(self):
        offered = {"purposes": ["shrine", "storage", "workshop", "farm",
                                "hall", "watchpost"],
                   "sizes": ["medium", "large", "small"],
                   "roofs": ["shed", "barrel", "flat"],
                   "windows": ["low"], "decor": ["med", "low", "high"]}
        self.assertEqual(
            pr.predict("Build a storage with a shed roof, actually a flat roof, with high decor and med windows.", offered),
            {"purpose": "storage", "roof": "flat", "decor": "high"})
        self.assertEqual(pr.predict("med windows", offered), {})
        self.assertEqual(pr.predict("windows med", offered), {})
        self.assertEqual(pr.predict("med decor", offered), {"decor": "med"})

    def test_synonym_needs_field_word(self):
        offered = {"purposes": ["house", "storage"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "barrel", "cone", "sawtooth"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with tall windows", offered), {"windows": "high", "purpose": "house"})
        self.assertEqual(pr.predict("a house with short windows", offered), {"windows": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with mid-height windows", offered), {"windows": "med", "purpose": "house"})
        self.assertEqual(pr.predict("a house with moderate windows", offered), {"windows": "med", "purpose": "house"})
        self.assertEqual(pr.predict("a house with windows near the ground", offered), {"windows": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a level roof", offered), {"roof": "flat", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a rounded roof", offered), {"roof": "barrel", "purpose": "house"})
        self.assertEqual(pr.predict("a house with a pointed top", offered), {"roof": "cone", "purpose": "house"})
        self.assertEqual(pr.predict("a house with little decoration", offered), {"decor": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with minimal decoration", offered), {"decor": "low", "purpose": "house"})
        self.assertEqual(pr.predict("a house with moderate decoration", offered), {"decor": "med", "purpose": "house"})
        self.assertEqual(pr.predict("a tall house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("in short, a house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a short walk from the river, a house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a tall tree near the house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a little house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("lots of storage", offered), {"purpose": "storage"})
        self.assertEqual(pr.predict("a house on the plain", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a minimal budget", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house at ground level", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a two level house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a curved path", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a single sided porch", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with tiny windows", offered), {"purpose": "house"})

    def test_typo_never_real_word(self):
        offered = {"purposes": ["house", "workshop"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "barrel", "cone", "sawtooth", "gable"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a horse", offered), {})
        self.assertEqual(pr.predict("a chouse", offered), {})
        self.assertEqual(pr.predict("a house with shirt windows", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with shore windows", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a barge house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a marge house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a smell house", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with plains decoration", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a table", offered), {})
        self.assertEqual(pr.predict("a cable", offered), {})
        self.assertEqual(pr.predict("a fable", offered), {})
        self.assertEqual(pr.predict("a house with a float roof", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a shred roof", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a clone roof", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a gamble roof", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with levels roof", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with high wndows", offered), {"windows": "high", "purpose": "house"})
        self.assertEqual(pr.predict("a lrage house", offered), {"size": "large", "purpose": "house"})
        self.assertEqual(pr.predict("a workshp", offered), {"purpose": "workshop"})
        self.assertEqual(pr.predict("meduim windows", offered), {"windows": "med"})

    def test_short_words_exact_and_moderate_budget(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat"], "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with a moderate budget", offered), {"purpose": "house"})

    def test_wrong_readings_fixed(self):
        offered = {"purposes": ["house"], "sizes": ["small"],
                   "roofs": ["gable"], "windows": ["low", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("med decr", offered), {"decor": "med"})
        self.assertEqual(pr.predict("openings set low", offered), {"windows": "low"})

    def test_new_synonym_phrases(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "gable", "none"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with a level top", offered), {"purpose": "house", "roof": "flat"})
        self.assertEqual(pr.predict("a house with a one-sloped roof", offered), {"purpose": "house", "roof": "shed"})
        self.assertEqual(pr.predict("a house with a pitched peak", offered), {"purpose": "house", "roof": "gable"})
        self.assertEqual(pr.predict("a house with open sky above", offered), {"purpose": "house", "roof": "none"})
        self.assertEqual(pr.predict("a house with medium-height windows", offered), {"purpose": "house", "windows": "med"})
        self.assertEqual(pr.predict("a house with mid-height windows", offered), {"purpose": "house", "windows": "med"})
        self.assertEqual(pr.predict("a house with average height windows", offered), {"purpose": "house", "windows": "med"})
        self.assertEqual(pr.predict("a compact house", offered), {"purpose": "house", "size": "small"})
        self.assertEqual(pr.predict("a moderately sized house", offered), {"purpose": "house", "size": "medium"})
        self.assertEqual(pr.predict("a house with plenty of ornamentation", offered), {"purpose": "house", "decor": "high"})
        self.assertEqual(pr.predict("a house with a moderate amount of decoration", offered), {"purpose": "house", "decor": "med"})
        self.assertEqual(pr.predict("a house with a medium amount of decoration", offered), {"purpose": "house", "decor": "med"})
        self.assertEqual(pr.predict("a house with short windows", offered), {"purpose": "house", "windows": "low"})

    def test_size_word_belongs_to_next_word(self):
        offered = {"purposes": ["house", "storage"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable", "flat"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("Build a small storage, actually make it large please, worn and med decorated.", offered),
                         {"purpose": "storage", "size": "large", "decor": "med"})
        self.assertEqual(pr.predict("med decr", offered), {"decor": "med"})
        self.assertEqual(pr.predict("med decorated", offered), {"decor": "med"})
        self.assertEqual(pr.predict("med windows", offered), {"windows": "med"})
        self.assertEqual(pr.predict("windows med", offered), {"windows": "med"})

    def test_plain_missing_words(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "gable", "dome", "barrel"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with a single-sloped roof", offered),
                         {"purpose": "house", "roof": "shed"})
        self.assertEqual(pr.predict("a single-sloped house", offered),
                         {"purpose": "house", "roof": "shed"})
        self.assertEqual(pr.predict("a house with a rounded top", offered),
                         {"purpose": "house", "roof": "dome"})
        self.assertEqual(pr.predict("a house with a peaked roof", offered),
                         {"purpose": "house", "roof": "gable"})
        self.assertEqual(pr.predict("a moderately decorated house", offered),
                         {"purpose": "house", "decor": "med"})
        self.assertEqual(pr.predict("a single-storey house", offered),
                         {"purpose": "house", "storeys": 1})

    def test_rounded_top_windows_not_roof(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "gable", "dome", "barrel"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with rounded top windows", offered),
                         {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a flat roof and rounded top windows", offered),
                         {"purpose": "house", "roof": "flat"})
        self.assertEqual(pr.predict("a house with a rounded top", offered),
                         {"purpose": "house", "roof": "dome"})

    def test_single_storey_never_overrides(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "gable", "dome", "barrel"],
                   "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a two storey house with a single storey porch", offered),
                         {"purpose": "house", "storeys": 2})
        self.assertEqual(pr.predict("a single-storey house", offered),
                         {"purpose": "house", "storeys": 1})
        self.assertEqual(pr.predict("a single storey house", offered),
                         {"purpose": "house", "storeys": 1})
        self.assertEqual(pr.predict("a single house", offered), {"purpose": "house"})

    def test_triangular_roof_unread(self):
        offered = {"purposes": ["house"], "sizes": ["small"],
                   "roofs": ["gable", "pyramid"], "windows": ["low"], "decor": ["low"]}
        self.assertEqual(pr.predict("a house with a triangular roof", offered),
                         {"purpose": "house"})

    def test_wrong_values_narrowed(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["flat", "shed", "gable", "none"], "windows": ["low", "med", "high"],
                   "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("a house with moderately sized windows", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a level top floor", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a pitched peak of the mountain", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with open sky above the valley", offered), {"purpose": "house"})
        self.assertEqual(pr.predict("not a level top", offered), {})
        self.assertEqual(pr.predict("no open sky above", offered), {})
        self.assertEqual(pr.predict("i don't want open sky above", offered), {})
        self.assertEqual(pr.predict("a house with a level top please", offered), {"purpose": "house", "roof": "flat"})
        self.assertEqual(pr.predict("a house with a level top roof", offered), {"purpose": "house", "roof": "flat"})

    def test_rounded_ambiguous(self):
        base = {"purposes": ["house"], "sizes": ["small"], "windows": ["low"], "decor": ["low"]}
        self.assertEqual(pr.predict("a house with a rounded roof", dict(base, roofs=["barrel"])), {"purpose": "house", "roof": "barrel"})
        self.assertEqual(pr.predict("a house with a rounded roof", dict(base, roofs=["dome"])), {"purpose": "house", "roof": "dome"})
        self.assertEqual(pr.predict("a house with a rounded roof", dict(base, roofs=["barrel", "dome"])), {"purpose": "house"})
        self.assertEqual(pr.predict("a house with a rounded roof", dict(base, roofs=["gable"])), {"purpose": "house"})

    def test_count_phrases_give_nothing(self):
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable"], "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        self.assertEqual(pr.predict("plenty of windows", offered), {})
        self.assertEqual(pr.predict("a medium amount of windows", offered), {})

    def test_bare_number_is_not_storeys_and_missing_omitted(self):
        self.assertEqual(pr.predict("two please", OFFERED), {})
        self.assertEqual(pr.predict("a house", OFFERED), {"purpose": "house"})


def _row(sentence, case):
    return {"id": "x", "sentence": sentence, "case": dict(case, offered=OFFERED)}


class Score(unittest.TestCase):
    def test_score_counts_and_style(self):
        rows = [_row("a small house", {"purpose": "house", "size": "small", "style": "plain"}),
                _row("a large farm", {"purpose": "house", "size": "large", "style": "plain"}),
                _row("a two-storey house", {"purpose": "house", "storeys": 2, "style": "terse"})]
        report = pr.score(rows)
        self.assertEqual(report["fields"]["purpose"], (2, 3))
        self.assertEqual(report["fields"]["size"], (2, 2))
        self.assertEqual(report["fields"]["storeys"], (1, 1))
        self.assertEqual(report["all_fields"], (2, 3))
        self.assertEqual(report["by_style"]["terse"]["all_fields"], (1, 1))
        self.assertEqual(report["by_style"]["plain"]["all_fields"], (1, 2))

    def test_main_cli(self):
        import contextlib
        import io
        import json
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".jsonl", delete=False) as f:
            f.write(json.dumps(_row("a small house", {"purpose": "house", "size": "small", "style": "plain"})) + "\n")
            path = f.name
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            pr.main(["plan_rule.py", path])
        self.assertIn("purpose: 1/1", out.getvalue())
        self.assertIn("all-fields: 1/1", out.getvalue())
        self.assertIn("plain:", out.getvalue())


if __name__ == "__main__":
    unittest.main()
