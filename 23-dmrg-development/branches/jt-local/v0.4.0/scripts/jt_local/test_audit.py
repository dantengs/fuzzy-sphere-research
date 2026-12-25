"""Read-only replay and negative checks on the captured native log."""
import unittest
import audit


class TestAudit(unittest.TestCase):
    def setUp(self):
        self.folder = audit.EVIDENCE/f"j{audit.JOB}"
        self.log = (self.folder/"logs"/f"{audit.JOB}-stress-early.out").read_text()

    def test_gate(self):
        result = audit.audit(self.folder)
        self.assertTrue(result["pass_physics"])
        self.assertFalse(result["advance"])
        self.assertEqual(result, audit.read(audit.EVIDENCE/"summary.json"))

    def test_tolerance(self):
        for src, dst in (("1.00e-10", "1.00e-14"), ("1.00e-14", "1.00e-10")):
            with self.subTest(src=src):
                with self.assertRaises(ValueError):
                    audit.parse(self.log.replace("Dav threshold =  " + src,
                                                 "Dav threshold =  " + dst), "early")

    def test_incomplete(self):
        for token in ("Ndav =", "Sweep =", "ROUND_STOP"):
            with self.subTest(token=token):
                with self.assertRaises(ValueError):
                    audit.parse(self.log.replace(token, "missing", 1), "early")


if __name__ == "__main__":
    unittest.main()
