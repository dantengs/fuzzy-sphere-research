"""No solver imports. Keep the older one-site comparison and the new controls distinct."""
import unittest

from policy import INDEX,G,MODES,order,read,settings


class WarmPolicy(unittest.TestCase):
    def test_unambiguous_order(self):
        for n in G:
            for group,keys in (("both","ark"),("s1","ar"),("s2","ak")):
                seq=order(n,group)
                role="t" if n==8 else "j"
                self.assertEqual(seq[:len(keys)],[role+"22"+k for k in keys])
                self.assertEqual([r[1:] for r in seq[len(keys):]],["22"+k for k in keys[::-1]])
                self.assertEqual(len(set(seq)),2*len(keys))
        self.assertRaises(ValueError,order,16,"both")
        self.assertRaises(ValueError,order,6,"unchecked")

    def test_exactly_one_changed_setting(self):
        for parents in read(INDEX).values():
            for p in parents.values():
                original=p["cfg"].copy()
                base=settings(p["cfg"],"22a",0)
                self.assertEqual(base["threshold"],1e-14)
                self.assertTrue(base["keep_one"])
                for m in MODES:
                    self.assertEqual(settings(p["cfg"],m,0),original)
                    self.assertEqual(settings(p["cfg"],m,1)["threshold"],1e-18)
                self.assertEqual(settings(p["cfg"],"22r",0),dict(base,threshold=1e-10))
                self.assertEqual(settings(p["cfg"],"22k",0),dict(base,keep_one=False))
                for mode in ("22a","22r","22k"):
                    self.assertEqual(settings(p["cfg"],mode,1),base)
                self.assertEqual(p["cfg"],original)
        self.assertRaises(ValueError,settings,{},"22rk",0)
        self.assertRaises(ValueError,settings,{},"22k",2)


if __name__=="__main__":
    unittest.main()
