"""Run with python -m unittest discover from this directory."""

import unittest
from collections import defaultdict

from compare import differences, improper_site, pair_check
from openff_reference import (
    DEFAULT_DIR,
    IMPROPER,
    PROPER,
    load_fields,
    molecule,
    reference,
    site,
)


class Tests(unittest.TestCase):
    def test_site(self):
        self.assertEqual(site("Angles", (2, 1, 3)), site("Angles", (3, 1, 2)))
        self.assertNotEqual(site("Angles", (2, 1, 3)), site("Angles", (3, 2, 1)))
        self.assertEqual(site(IMPROPER, (1, 2, 3, 4)), site(IMPROPER, (3, 2, 4, 1)))
        self.assertNotEqual(site(IMPROPER, (1, 2, 3, 4)), site(IMPROPER, (2, 1, 3, 4)))

    def test_multiplicity(self):
        ids = (0, 1, 2, 3)
        a = [(ids, (2, 180, 1)), (ids, (1, 0, 2))]
        b = [(ids[::-1], (1, 360, 2)), (ids[::-1], (2, -180, 1))]
        self.assertEqual(differences(PROPER, a, b), [])
        self.assertIn("term-count", differences(PROPER, a + a, b))
        self.assertIn("parameters", differences(PROPER, a, [(ids, (2, 180, 1))] * 2))
        self.assertEqual(differences(PROPER, [], a), ["missing-in-cando"])
        self.assertEqual(differences(PROPER, a, []), ["extra-in-cando"])

    def test_improper_center(self):
        graph = {0: {1}, 1: {0, 2, 3}, 2: {1}, 3: {1}}
        self.assertEqual(
            improper_site((0, 1, 2, 3), graph), improper_site((3, 2, 1, 0), graph)
        )

    def test_improper(self):
        a = [((0, 1, 2, 3), (2, 180, 3))]
        b = [((1, 0, 2, 3), (2, 180, 1))]
        self.assertEqual(differences(IMPROPER, a, b), ["atom-order", "parameters"])

    def test_openff(self):
        # Formaldehyde with both hydrogens explicit. One improper site.
        atoms = [[i, 1, "FORM", str(i), e, 0] for i, e in enumerate("COHH")]
        mol, dist = molecule(atoms, [(0, 1, 2), (0, 2, 1), (0, 3, 1)])
        ff, _ = load_fields([DEFAULT_DIR / "openff-2.3.0.offxml"])
        data, rules, _ = reference(mol, ff)
        self.assertEqual(len(data[IMPROPER, (0, 1, 2, 3)]), 3)
        self.assertEqual(len([k for k in rules if k[0] == "Angles"]), 3)
        fake = defaultdict(list)
        fake["Pair", (1, 2)] = [((1, 2), (1, 1))]
        self.assertEqual(
            pair_check(fake, data, dist, ff, set())["issues"][0]["difference"],
            ["extra-in-cando"],
        )
