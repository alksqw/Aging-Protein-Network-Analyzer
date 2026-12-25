import io
import unittest
from pathlib import Path

from Analytical_Engine import filter_high_confidence, load_interactions

FIXTURE = Path(__file__).parent.parent / "examples" / "synthetic_edges.csv"


class EdgeAnalysisTests(unittest.TestCase):
    def test_inclusive_thresholds(self):
        frame = load_interactions(FIXTURE)
        filtered = filter_high_confidence(frame)
        self.assertEqual(len(frame), 5)
        self.assertEqual(len(filtered), 2)
        self.assertEqual(filtered["preferredName_B"].tolist(), ["PROTEIN_B", "PROTEIN_C"])
        self.assertTrue(frame["escore"].isna().iloc[-1])

    def test_missing_columns(self):
        with self.assertRaisesRegex(ValueError, "Missing columns"):
            load_interactions(io.StringIO("score\n0.9\n"))

    def test_reject_out_of_range(self):
        text = FIXTURE.read_text().replace("0.95", "95", 1)
        with self.assertRaisesRegex(ValueError, "0–1"):
            load_interactions(io.StringIO(text))


if __name__ == "__main__":
    unittest.main()
