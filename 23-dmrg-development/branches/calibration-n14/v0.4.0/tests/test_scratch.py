"""Local checks of scratch fallback, reservation and automatic cleanup, with no solver."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"/"cal14"))
from check_scratch import check


class Space(unittest.TestCase):
    def test_check(self):
        with tempfile.TemporaryDirectory() as d, patch.object(tempfile, "tempdir", d):
            with self.assertRaises(ValueError):
                check(Path(d).parent, 0)
            for number in (float("inf"),float("nan"),-1.,1.e12):
                with self.assertRaises(ValueError):
                    check(d, number)
            self.assertEqual(check(d, .04)["verified_mib"], 32)
            self.assertFalse(list(Path(d).iterdir()))

    def test_cleanup_on_io_error(self):
        with tempfile.TemporaryDirectory() as d, patch.object(tempfile, "tempdir", d):
            with patch("check_scratch.os.fsync", side_effect=OSError("test write failure")):
                with self.assertRaises(OSError):
                    check(d, .04)
            self.assertFalse(list(Path(d).iterdir()))


if __name__ == "__main__":
    unittest.main()
