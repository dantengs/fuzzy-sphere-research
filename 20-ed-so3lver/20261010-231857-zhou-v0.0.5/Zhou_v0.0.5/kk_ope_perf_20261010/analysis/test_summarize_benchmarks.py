"""Accounting regression tests, not hardware performance evidence."""
import copy
import importlib.util
import json
from pathlib import Path
import re
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('summary', HERE / 'summarize_benchmarks.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
SOURCE = HERE.parent / 'benchmark/tests'


class Accounting(unittest.TestCase):
    def test_real_N6_functional_receipts(self):
        x = m.case(SOURCE, 4, False, {k: SOURCE/f'N6_final_{k}' for k in ('A1','B1','B2','A2')}, SOURCE/'N6_final_ABBA.json')
        self.assertFalse(x['performance_eligible'])
        self.assertIsNone(x['trials']['A1']['maximum_recorded_process_HWM_GiB'])
        self.assertEqual(x['trials']['A1']['Gamma0_diagnostic']['anchor_count'],4)

    def test_Gamma0_is_separate_and_missing_is_unavailable(self):
        rows=[dict(label=label,wall_seconds=1.,cpu_seconds=2.,allocated_bytes=3,gc_seconds=.1) for label in m.GAMMA_PHASES]
        rows.append(dict(label='Gamma0_export',wall_seconds=999.,cpu_seconds=999.,allocated_bytes=999,gc_seconds=0.))
        ope=dict(selected_original_indices=[1,2,5,3],status='passed_saved_physical_anchors')
        x=m.gamma0_metrics(rows,ope,64,256)
        self.assertEqual(x['total']['wall_seconds'],5.)
        self.assertEqual(x['anchor_count'],4)
        self.assertNotIn('Gamma0_export',x['categories'])
        missing=m.gamma0_metrics([],{'status':'skipped_no_saved_anchors'},64,256)
        self.assertEqual(missing['status'],'not_measured');self.assertIsNone(missing['total'])
        with self.assertRaisesRegex(ValueError,'Partial Gamma0'):
            m.gamma0_metrics(rows[1:],ope,64,256)

    def test_explicit_GC_once_and_CPU_denominators(self):
        def row(label,w,c,g):
            return dict(label=label,wall_seconds=w,cpu_seconds=c,gc_seconds=g,allocated_bytes=10)
        rows=[row('warm_01_action_1',2.,64.,.25),row('warm_between_pass_GC',1.,8.,.9),row('warm_01_cross_random_projection',99.,99.,0.)]
        x=m.pass_metrics(rows,'warm',64,256)
        self.assertEqual(x[m.CORE]['wall_seconds'],2.)
        self.assertEqual(x[m.INCLUSIVE]['wall_seconds'],3.)
        self.assertEqual(x[m.INCLUSIVE]['average_busy_cores'],24.)
        self.assertEqual(x[m.INCLUSIVE]['percent_of_pool'],37.5)
        self.assertEqual(x[m.INCLUSIVE]['percent_of_whole_node'],9.375)
        self.assertAlmostEqual(x[m.INCLUSIVE]['instrumented_gc_seconds'],1.15)

    def fixture(self, root):
        proof=m.read(SOURCE/'N6_final_ABBA.json')
        for node,whole in (('epyc',256),('xeon',96)):
            for n in (8,10):
                directory=root/node/f'N{n}';directory.mkdir(parents=True)
                names={k:(k,8,64) for k in ('A1','B1','B2','A2')}
                if n==10:
                    names.update({'policy_'+p:('B1',int(p.split('_')[0]),int(p.split('_')[1])) for p in ('4_32','8_32','16_32','32_32','64_32','8_1','8_16')})
                for name,(arm,native,blas) in names.items():
                    path=directory/name;path.mkdir()
                    text=(SOURCE/f'N6_final_{arm}'/'identity.toml').read_text(encoding='utf-8')
                    for k,v in [('N',n),('julia_threads',64),('native_threads',native),('blas_threads',blas),('action_threads',64)]:
                        text=re.sub(r'^'+k+r' = .*$',f'{k} = {v}',text,flags=re.M)
                    (path/'identity.toml').write_text(text,encoding='utf-8')
                    (path/'result.toml').write_bytes((SOURCE/f'N6_final_{arm}'/'result.toml').read_bytes())
                    affinity=dict(pool_physical_cores=64,available_physical_cores=whole,sockets={'0':whole//2,'1':whole//2},numa_groups={'(0, 0)':whole//2,'(1, 1)':whole//2},cpus=list(range(64)),memory_policy='synthetic fixture')
                    path.with_suffix('.log').write_text('BENCH_AFFINITY '+json.dumps(affinity)+'\n',encoding='utf-8')
                p=copy.deepcopy(proof);p['N']=n;p['input_identity']=m.read(directory/'A1/identity.toml')
                (directory/'ABBA.json').write_text(json.dumps(p),encoding='utf-8')
                if n==10:
                    rows=[]
                    for name in ['B1']+[k for k in names if k.startswith('policy_')]:
                        r=m.trial(directory/name,whole);w=r['metrics']['warm'];i=r['identity']
                        times={k:v['wall_seconds'] for k,v in w.items()};times['compute_total']=times.pop(m.CORE);times['compute_plus_explicit_GC']=times.pop(m.INCLUSIVE)
                        rows.append(dict(path='/remote/'+name,native=i['native_threads'],blas=i['blas_threads'],action=i['action_threads'],full_array_scaled_error=0.,numerical_cancellation_stress_error=0.,warm=times))
                    (directory/'thread_policies.json').write_text(json.dumps(dict(status='passed_same_basis_thread_policy_comparison',N=n,rows=rows)),encoding='utf-8')

    def test_complete_synthetic_layout_and_negative_cases(self):
        with tempfile.TemporaryDirectory(dir=HERE,prefix='fixture_') as temp:
            root=Path(temp);self.fixture(root)
            x=m.summarize(root)
            self.assertEqual(len(x['cross_hardware_same_policy']),16)
            self.assertIn('single-variable scan',m.report(x))
            p=root/'epyc/N8/ABBA.json';original=p.read_text(encoding='utf-8');bad=json.loads(original)
            bad['forward']['timings']['warm'][m.CORE]['shared_wall']+=1
            p.write_text(json.dumps(bad),encoding='utf-8')
            with self.assertRaisesRegex(ValueError,'timing mismatch'):m.summarize(root)
            p.write_text(original,encoding='utf-8')
            p=root/'epyc/N8/A1.log';original=p.read_text(encoding='utf-8');p.write_text('',encoding='utf-8')
            with self.assertRaisesRegex(ValueError,'Missing observed'):m.summarize(root)
            p.write_text(original,encoding='utf-8')
            p=root/'epyc/N10/thread_policies.json';original=p.read_text(encoding='utf-8');bad=json.loads(original);bad['rows']=bad['rows'][:-1]
            p.write_text(json.dumps(bad),encoding='utf-8')
            with self.assertRaisesRegex(ValueError,'Incomplete one-variable'):m.summarize(root)
            p.write_text(original,encoding='utf-8')
            p=root/'epyc/N8/B1/identity.toml';original=p.read_text(encoding='utf-8');p.write_text(original.replace(m.HARNESS,'0'*64),encoding='utf-8')
            with self.assertRaisesRegex(ValueError,'Unfrozen harness'):m.summarize(root)


if __name__=='__main__':
    unittest.main(verbosity=2)
