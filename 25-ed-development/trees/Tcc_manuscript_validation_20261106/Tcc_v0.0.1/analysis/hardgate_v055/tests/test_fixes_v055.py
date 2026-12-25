"""Missing-window propagation and coordinate-only phase inheritance; synthetic inputs."""
import os,sys,unittest
from types import SimpleNamespace
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from blindpd.spectrum import inherit_subset_phases
from blindpd.resolve_s3 import resolve_levels, resolve_modes, incomplete_ope_window_mask


class MissingEvidenceTests(unittest.TestCase):
    def test_incomplete_window_cannot_resolve_supported_primary(self):
        raw = pd.DataFrame([dict(N=5, block="a", phys_level_key="p", sector_n_conflicts=1,
                                 cls="ambiguous_primary_descendant_conflict", conflict_id="c")])
        for status in ("window_incomplete", "not_tested"):
            out=resolve_levels(raw, {"c":"supports_P"}, {"p":status})
            self.assertEqual(out.cls_final.iloc[0], raw.cls.iloc[0])
            self.assertEqual(out.S3_reason.iloc[0], "required window evidence incomplete")
        out=resolve_levels(raw, {"c":"supports_P"}, {"p":"window_stable"})
        self.assertEqual(out.cls_final.iloc[0], "primary_resolved")

    def test_incomplete_window_cannot_resolve_mode_or_publish_ope(self):
        prim=pd.DataFrame([dict(N=5,pid=1,phys_id="p",conflict_pair=True,conflict_id="c")])
        out=resolve_modes(prim,{"c":"supports_P"},{(5,1):"window_incomplete"})
        self.assertEqual(out.mode_identity.iloc[0],"conflict_unresolved")
        ope=pd.DataFrame(dict(X_phys_id=["p","q","q"],Z_phys_id=["q","q","missing"]))
        mask=incomplete_ope_window_mask(ope,pd.Series({"p":"window_incomplete","q":"tested"}))
        self.assertEqual(mask.tolist(),[True,False,True])

    def fixture(self):
        full=SimpleNamespace(E=np.array([1.,2.,3.]),blockE=np.array([1.,2.,3.]),C2=np.array([2.,2.,2.]),
                             X=np.zeros(3),P=np.array([1.,-1.,1.]),to_blk=np.arange(3),sign=np.array([1.,-1.,1.]))
        sub=SimpleNamespace(E=full.E[:2].copy(),blockE=full.blockE[:2].copy(),C2=full.C2[:2].copy(),X=full.X[:2].copy(),
                            P=full.P[:2].copy(),to_blk=np.arange(2))
        for b in (full,sub):b.source_checkpoint_sha="source";b.target_checkpoint_sha="target"
        return full,sub

    def test_same_checkpoint_retained_columns_keep_phase(self):
        full,sub=self.fixture()
        np.testing.assert_array_equal(inherit_subset_phases(full,sub,[0,1],[0,1],"source","target"),[1.,-1.])
        full.sign[1]=np.nan
        self.assertTrue(np.isnan(inherit_subset_phases(full,sub,[0,1],[0,1],"source","target")[1]))

    def test_missing_identity_or_changed_labels_cannot_inherit(self):
        full,sub=self.fixture()
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            inherit_subset_phases(full,sub,[0,1],[0,1],"","target")
        sub.source_checkpoint_sha="different_same_shape_checkpoint"
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            inherit_subset_phases(full,sub,[0,1],[0,1],"source","target")
        sub.source_checkpoint_sha="source"
        sub.P[1]=1.
        with self.assertRaisesRegex(ValueError,"target P"):
            inherit_subset_phases(full,sub,[0,1],[0,1],"source","target")
        full,sub=self.fixture();sub.to_blk[1]=0
        with self.assertRaisesRegex(ValueError,"correspondence"):
            inherit_subset_phases(full,sub,[0,1],[0,1],"source","target")


if __name__ == "__main__":unittest.main()
