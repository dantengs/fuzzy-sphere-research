import csv
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


class QueueToolTests(unittest.TestCase):
    def test_n6_plan_covers_every_queue_channel(self):
        output = HERE / "results" / "queue_n6" / "channel_plan.csv"
        self.assertTrue(output.is_file(), "generate the deterministic N=6 channel plan first")
        with output.open(newline="", encoding="utf-8") as handle:
            plan = list(csv.DictReader(handle))
        with (ROOT / "dqcp_analysis" / "results" / "so5_ffk_atlas"
              / "dqcp_k_retest_queue.csv").open(newline="", encoding="utf-8") as handle:
            queue = [row for row in csv.DictReader(handle) if row["norb"] == "6"]
        planned = sum(int(row["queue_count"]) for row in plan)
        self.assertEqual(planned, len(queue))
        self.assertTrue(all(row["plan_status"] == "reachable" for row in plan))


if __name__ == "__main__":
    unittest.main()
