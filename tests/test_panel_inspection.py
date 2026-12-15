import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location(
    "panel_inspector", Path(__file__).resolve().parents[1] / "scripts/inspect_final_panel.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class InspectionTests(unittest.TestCase):
    def test_terminal_orientation_and_unknowns(self):
        primer = {"start": 1, "end": 5, "sequence": "ACGT"}
        # Template-oriented right primers have their 3-prime end on the left.
        self.assertEqual(module.assess_binding("ATCGTA", primer, True, 1), (1, 1))
        self.assertEqual(module.assess_binding("ATCGTA", primer, False, 1), (1, 0))
        self.assertIsNone(module.assess_binding("AACNTA", primer, False, 1))
        self.assertIsNone(module.assess_binding("AAC", primer, False, 1))

    def test_replacement_counts_unique_endpoints(self):
        edges = {(i, j): 0 for i in range(6) for j in range(i + 1, 6)}
        edges[0, 2] = -4000
        edges[0, 3] = -4000
        edges[2, 3] = -3000  # Equality is not below the cutoff.
        self.assertEqual(module.swap_affected([0, 1, 2, 3], 0, 0, 1, edges, -3000), 3)
        self.assertEqual(module.swap_affected([0, 1, 2, 3], 0, 4, 5, edges, -3000), 0)
        edges[2, 3] = -4000
        self.assertEqual(module.swap_affected([0, 1, 2, 3], 0, 4, 5, edges, -3000), 2)


if __name__ == "__main__":
    unittest.main()
