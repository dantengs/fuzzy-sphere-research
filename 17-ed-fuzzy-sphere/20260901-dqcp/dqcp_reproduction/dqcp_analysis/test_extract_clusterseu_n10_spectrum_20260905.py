import copy
import unittest

import extract_clusterseu_n10_spectrum_20260905 as target


class ExtractionTests(unittest.TestCase):
    def fixture(self):
        return [dict(nm='10', sector_index='1', state_index=str(k), energy=str(k),
                     l2='0', ell='0', c2='0', h_residual='1e-8', basis_dimension='100',
                     **dict(zip(target.LABEL_FIELDS, map(str, target.LABELS[0]))))
                for k in range(1, 51)]

    def test_valid_sector(self):
        target.validate_sector(self.fixture(), 1)

    def test_bad_fields_fail(self):
        for field, value in [('nm', '9'), ('sector_index', '2'), ('state_index', '2'),
                             ('energy', 'nan'), ('h_residual', '1e-4'),
                             ('particle_hole', '-1'), ('basis_dimension', '0')]:
            with self.subTest(field=field):
                rows = copy.deepcopy(self.fixture())
                rows[0][field] = value
                with self.assertRaises(ValueError):
                    target.validate_sector(rows, 1)

    def test_missing_state(self):
        with self.assertRaises(ValueError):
            target.validate_sector(self.fixture()[:-1], 1)

    def test_duplicate_manifest(self):
        with self.assertRaises(ValueError):
            target.manifest('aaa f\nbbb f\n')

    def test_calibration_and_identity(self):
        rows = []
        for k, (energy, ell, c2, parity) in enumerate(
                [(10, 0, 0, 1), (11, 0, 2, -1), (12, 0, 5, 1),
                 (14, 1, 3, 1), (15, 0, 0, 1), (16, 2, 0, 1)], 1):
            rows.append(dict(energy=str(energy), ell=str(ell), c2=str(c2),
                             particle_hole=str(parity), sector_index='1',
                             state_index=str(k), raw_key=f'key{k}'))
        normalized, anchors, alpha = target.normalize(rows)
        self.assertEqual(alpha, 0.5)
        self.assertEqual(anchors['current_anchor']['delta'], 2)
        self.assertEqual(anchors['stress_holdout']['delta'], 3)
        self.assertEqual(anchors['S_candidate']['delta'], 2.5)
        self.assertEqual(len(normalized), 6)
        self.assertTrue(all(r['kk_status'] == 'not_computed_at_N10' for r in normalized))


if __name__ == '__main__':
    unittest.main()
