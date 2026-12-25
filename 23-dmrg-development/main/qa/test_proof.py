"""Exercise the main-line guard offline, without invoking a solver or modifying refs."""
import unittest
from unittest.mock import patch

import proof
import audit
import submit


class Publication(unittest.TestCase):
    def test_node_is_pinned_to_the_revision(self):
        # A previous receipt must fail if the submitted node is rewritten.
        previous = proof.ROOT/"qa/n6/receipts/pre02-44713.tar.gz"
        for node,reason in (("example-node-384-1","wrong allocation"),("unexpected","unsupported N6 node")):
            with patch.object(audit,"verify_sources",return_value={"node":node}):
                with self.assertRaisesRegex(RuntimeError,reason):
                    audit.audit(previous,proof.BASE)

    def test_fixed_node_before_transport(self):
        with self.assertRaisesRegex(RuntimeError,"unsupported N6 node"):
            submit.stage(proof.ROOT,proof.BASE,node="example-node-384-[1-2]")
        raw,meta = submit.stage(proof.ROOT,proof.BASE,node="example-node-384-1")
        self.assertEqual(meta["node"],"example-node-384-1")
        self.assertIn(b'"node": "example-node-384-1"',audit.files_of(raw)["revision.json"])

    def test_actual_base_and_wrong_revision(self):
        raw = (proof.ROOT/"qa/n6/receipts/pre02-44713.tar.gz").read_bytes()
        self.assertEqual(proof.verify(raw,proof.BASE)["job"],"44713")
        prev = proof.git("rev-parse",proof.BASE+"^1").decode().strip()
        with self.assertRaises(RuntimeError):
            proof.verify(raw,prev)

    def test_unrelated_refs_are_not_main(self):
        proof.check_push(["test "+"1"*40+" refs/heads/feature/test "+proof.ZERO])

    def test_receipt_ref_must_accompany_main(self):
        row = "refs/heads/main "+proof.BASE+" refs/heads/main "+proof.ZERO
        with patch.object(proof,"git",return_value=(proof.BASE+"\n").encode()):
            with self.assertRaisesRegex(RuntimeError,"push main together"):
                proof.check_push([row])
            with self.assertRaisesRegex(RuntimeError,"push main together"):
                proof.check_push([row,"a "+"2"*40+" "+proof.NOTES+" "+proof.ZERO])

    def test_unmerged_and_same_job(self):
        with patch.object(proof,"commit",side_effect=lambda x:x):
            with patch.object(proof,"git",return_value=b"one"):
                with self.assertRaisesRegex(RuntimeError,"two-parent"):
                    proof.check_merge("main")
            with patch.object(proof,"git",return_value=b"one two"),patch.object(proof,"read",return_value={"job":"42"}):
                with self.assertRaisesRegex(RuntimeError,"fresh calculation"):
                    proof.check_merge("main")


if __name__=="__main__":
    unittest.main()
