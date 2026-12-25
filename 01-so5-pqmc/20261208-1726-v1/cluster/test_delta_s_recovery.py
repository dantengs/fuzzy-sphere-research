"""Real sampler recovery without a cumulative JSON; no native or reference data."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cluster import delta_s_design as design
from cluster import run_cpp_delta_s_scan as scan
from so5_sphere_qmc import parallel


def _spec(g):
    task = copy.deepcopy(next(s for s in design.build_tasks(smoke=True) if s['g'] == g))
    task['task_id'] += '_python'
    task['cfg'].update(task_id=task['task_id'], engine='python', anchor_grid_step=None)
    return task


def _kwargs(task, checkpoint, sweeps):
    cfg = {k: v for k, v in task['cfg'].items() if k not in ('task_id', 'suite', 'dt')}
    cfg.update(checkpoint_dir=str(checkpoint), sweeps=sweeps, resume=True)
    return cfg


def _summary_canonical(value):
    value = json.loads(json.dumps(value))
    def visit(item):
        if isinstance(item, dict):
            if isinstance(item.get('channels'), list) and 'matrix' in item:
                order = sorted(range(len(item['channels'])), key=lambda i: item['channels'][i])
                matrix = item['matrix']
                item['channels'] = [item['channels'][i] for i in order]
                item['matrix'] = [[matrix[i][j] for j in order] for i in order]
            for child in item.values():
                visit(child)
        elif isinstance(item, list):
            for child in item:
                visit(child)
    visit(value)
    return value


class CompletedCheckpointRecoveryTests(unittest.TestCase):
    def test_same_stage_returns_without_sampler_or_checkpoint_write(self):
        for g in (1., 4.):
            with self.subTest(g=g), tempfile.TemporaryDirectory(prefix='delta_s_recovery_') as directory:
                out = Path(directory)
                task = _spec(g)
                checkpoint = out/'checkpoints'/task['task_id']
                before = parallel.run_parallel(**_kwargs(task, checkpoint, 2))
                path = checkpoint/'chunk_0000.npz'
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                # _get_run_chains_fn is resolved even when no sampling occurs;
                # its returned callable must never be invoked on this path.
                with patch.object(parallel, '_get_run_chains_fn', return_value=
                                  lambda *a, **k: self.fail('sampler invoked at completed stage')):
                    restored = parallel.run_parallel(**_kwargs(task, checkpoint, 2))
                self.assertEqual(digest, hashlib.sha256(path.read_bytes()).hexdigest())
                self.assertEqual(before['fss_chain_means'], restored['fss_chain_means'])
                self.assertEqual(_summary_canonical(before['correlators']),
                                 _summary_canonical(restored['correlators']))
                self.assertFalse((out/(task['task_id']+'_cum0002.json')).exists())

                outcome = scan.run_task(task, out)
                self.assertEqual(outcome['status'], 'completed', outcome['failures'])
                self.assertEqual(outcome['completed_stages'], [2, 4, 6])
                exported = json.loads((out/(task['task_id']+'_cum0002.json')).read_text())
                self.assertEqual(_summary_canonical(exported['result']['correlators']),
                                 _summary_canonical(before['correlators']))
                with np.load(path, allow_pickle=False) as data:
                    recovered = {key: np.array(data[key]) for key in
                        ('final_fields', 'c2_singlet_S', 'acc_corr_w_sum', 'acc_corr_w_exp', 'acc_accepts')}
                    meta = json.loads(str(data['meta_json'].item()))
                self.assertEqual(meta['done_sweeps'], 6)
                self.assertTrue(meta['done_warmup'])
                direct_dir = out/'direct_checkpoint'
                parallel.run_parallel(**_kwargs(task, direct_dir, 6))
                with np.load(direct_dir/'chunk_0000.npz', allow_pickle=False) as data:
                    for key, expected in recovered.items():
                        np.testing.assert_array_equal(data[key], expected, err_msg=key)

    def test_changed_execution_identity_stays_strict_even_empty_failed_manifest(self):
        task = _spec(1.)
        with tempfile.TemporaryDirectory(prefix='delta_s_identity_') as directory:
            out = Path(directory)
            identity = scan.execution_identity('python')
            identity['python_sources_sha256']['cluster/delta_s_chain_data.py'] = 'old-source-sha'
            path = out/('scan_manifest_'+task['task_id']+'.json')
            manifest = dict(task_id=task['task_id'], task=task,
                            fingerprint=scan.task_fingerprint(task), execution_identity=identity,
                            status='failed', completed_stages=[], stage_files=[], failures=[])
            scan.hr.atomic_json(path, manifest)
            original = path.read_bytes()
            with self.assertRaisesRegex(ValueError, 'identity changed'):
                scan.run_task(task, out, runner=lambda **k: self.fail('sampler must not run'))
            self.assertEqual(original, path.read_bytes())
            self.assertFalse((out/('.'+task['task_id']+'.runner.lock')).exists())

    def test_existing_runner_lock_is_not_deleted_or_overwritten(self):
        task = _spec(1.)
        with tempfile.TemporaryDirectory(prefix='delta_s_lock_') as directory:
            out = Path(directory)
            lock = out/('.'+task['task_id']+'.runner.lock')
            lock.write_text('old-or-active-pid', encoding='utf-8')
            with self.assertRaises(FileExistsError):
                scan.run_task(task, out, runner=lambda **k: self.fail('sampler must not run'))
            self.assertEqual(lock.read_text(encoding='utf-8'), 'old-or-active-pid')


if __name__ == '__main__':
    unittest.main()
