"""Bounded root, release, topology and stale-RPC regressions; no Julia jobs."""
import copy,json,math,threading,time,tomllib,unittest,uuid
from contextlib import contextmanager
from unittest.mock import patch
from pathlib import Path
from types import SimpleNamespace
import coordinator as c
from launch_worker import select_layout
@contextmanager
def scratch():
    # Leave tiny deterministic-regression receipts inside the owned test folder;
    # avoid Windows tempfile's restricted ACLs and any recursive cleanup.
    p=Path(__file__).parent/'coord_tests_artifacts'/uuid.uuid4().hex;p.mkdir(parents=True)
    yield str(p)

class RootTests(unittest.TestCase):
    def test_bidirectional_and_boundaries(self):
        for root in (.90,.92,.94365,.9437,.9753477137817606,1.02,1.115,1.12):
            with self.subTest(root=root):
                seen=[]
                def f(g):seen.append(g);return g-root
                r=c.find_root(f,.9753477137817606)
                self.assertLessEqual(abs(r['F']),1e-5);self.assertLessEqual(r['bracket_width'],1e-4)
                self.assertLessEqual(r['physical_points'],16);self.assertNotEqual(r['neighbor_g'],r['g'])
                self.assertTrue(r['bracket'][0]<=r['g']<=r['bracket'][1])
                self.assertEqual(len(seen),len(set(seen)))
                self.assertAlmostEqual(r['neighbor_g'],min((g for g in seen if g!=r['g']),key=lambda g:(abs(g-r['g']),g)))
    def test_initial_small_residual_closes_narrow_bracket(self):
        r=c.find_root(lambda g:.05*(g-.943747),.9437)
        self.assertLessEqual(r['physical_points'],3);self.assertLessEqual(r['bracket_width'],1e-4)
    def test_fail_closed(self):
        with self.assertRaises(RuntimeError):c.find_root(lambda g:1.,.975)
        with self.assertRaises(RuntimeError):c.find_root(lambda g:float('nan'),.975)
        seen=[]
        def f(g):seen.append(g);return g-1.11
        with self.assertRaises(RuntimeError):c.find_root(f,.975,maxpoints=2)
        self.assertLessEqual(len(seen),2)
    def test_zero_endpoint_and_nonlinear(self):
        r=c.find_root(lambda g:(g-.97)*(g-.99),.976)
        self.assertTrue(r['bracket'][0]<=r['g']<=r['bracket'][1]);self.assertLessEqual(abs(r['F']),1e-5)

class TopologyTests(unittest.TestCase):
    def test_one_smt_and_socket_roles(self):
        cores={(p,i):p*96+2*i for p in (0,1) for i in range(48)}
        p=select_layout('parallel',cores);s=select_layout('single',cores)
        self.assertEqual(len(s['all']),96);self.assertEqual(len(p['00']),48)
        self.assertFalse(set(p['00'])&set(p['01']));self.assertEqual(set(s['all']),set(p['00'])|set(p['01']))
        with self.assertRaises(ValueError):select_layout('parallel',{k:v for k,v in list(cores.items())[:-1]})

class ReleaseTests(unittest.TestCase):
    def profile(self):
        return dict(schema='zhou-v005-release-v1',status='accepted',selected_mode='parallel',code_sha256=c.code_identity(),
            sources=dict(package_sha256=c.PACKAGE,comp_sha256=c.COMP,solver_sha256=c.SOLVER,basis_package_sha256=c.BASIS_PACKAGE),
            runtime_policy=dict(reserved_physical_cores=96,sockets=2,cores_per_socket=48),
            approved_scan_sources={'12':{'basis_sha256':'N12-unique-basis','source_run_sha256':'N12-run'}},selected_worker_configs={'00':{},'01':{}},
            benchmark={'abba':True,'same_node':True,'N8':{'accepted':True,'warm_speedup':.9},
                       'N10':{'accepted':True,'warm_speedup_pairs':[1.10,1.08],'workflow_no_regression_pairs':[True,True]}})
    def check(self,d,basis='N12-unique-basis'):
        with scratch() as temp:
            p=Path(temp)/'gate.json';p.write_text(json.dumps(d));return c.check_release(p,12,basis,source_run_sha='N12-run')
    def test_n8_correctness_not_speed_and_crossN_basis(self):
        self.assertEqual(self.check(self.profile())[0],'parallel')
        with self.assertRaises(RuntimeError):self.check(self.profile(),'N10-basis')
    def test_rejections(self):
        for mutate in (lambda d:d.update(status='failed'),lambda d:d['code_sha256'].update({'sector_worker.jl':'stale'}),
                       lambda d:d['benchmark']['N10'].update(warm_speedup_pairs=[1.2,1.01]),
                       lambda d:d['benchmark']['N10'].update(workflow_no_regression_pairs=[True,False]),
                       lambda d:d['benchmark']['N8'].update(accepted=False)):
            d=self.profile();mutate(d)
            with self.assertRaises(RuntimeError):self.check(d)

class RPCTests(unittest.TestCase):
    def test_stale_nonce_hash_role_and_source(self):
        for field in ('session_id','request_sha256','role','source_fingerprint','id','N','none'):
            with self.subTest(field=field),scratch() as td:
                args=SimpleNamespace(output=td,source_root=str(Path(td)/'protected_input'),local_test_cores=2,basis_sha256='basis',source_run_sha256='run',N=6,eval_timeout=2)
                ctl=c.Controller(args,'single');folder=Path(td)/'worker';folder.mkdir()
                ready=dict(session_id='fresh',source_fingerprint='source',worker_fingerprint='worker')
                w=SimpleNamespace(role='all',ready=ready,folder=folder,poll=lambda:None)
                ctl.workers=[w];ctl.health=lambda *a,**kw:None
                def respond():
                    deadline=time.monotonic()+2
                    while time.monotonic()<deadline:
                        paths=list((folder/'requests').glob('*.toml'))
                        if paths:break
                        time.sleep(.005)
                    raw=paths[0].read_bytes();req=tomllib.loads(raw.decode())
                    reply=dict(schema='zhou-sector-rpc-v1',id=req['id'],session_id='fresh',role='all',N=6,
                        source_fingerprint='source',worker_fingerprint='worker',request_sha256=c.hashlib.sha256(raw).hexdigest(),status='ok')
                    if field!='none':reply[field]='wrong'
                    c.atomic(folder/'replies'/(req['id']+'.toml'),c.toml_request(reply))
                thread=threading.Thread(target=respond);thread.start()
                try:
                    if field=='none':self.assertEqual(ctl.rpc('shutdown'),{'all':{}})
                    else:
                        with self.assertRaises(RuntimeError):ctl.rpc('shutdown')
                finally:thread.join();ctl.resource_log.close()

class ResourceTests(unittest.TestCase):
    def test_memory_timeout_exit_and_input_guards(self):
        with scratch() as td:
            args=SimpleNamespace(output=td,source_root=str(Path(td)/'input'),local_test_cores=2,basis_sha256='b',source_run_sha256='r',N=6,
                                 eval_timeout=2,total_timeout=10,rss_cap_gib=1)
            ctl=c.Controller(args,'single')
            w=SimpleNamespace(role='all',proc=SimpleNamespace(pid=12345),rss=0,cpu=0.,peak_rss=0,poll=lambda:None)
            ctl.workers=[w]
            try:
                with patch.object(c.sys,'platform','linux'),patch.object(c,'linux_process_tree',return_value=(2*1024**3,.1)):
                    with self.assertRaises(MemoryError):ctl.health()
                self.assertTrue(ctl.guard_triggered)
                with self.assertRaises(TimeoutError):ctl.health(deadline=time.monotonic()-1)
                ctl.last_sample=time.monotonic();w.poll=lambda:0
                with self.assertRaises(RuntimeError):ctl.health()
            finally:ctl.resource_log.close()
            args.output=args.source_root
            with self.assertRaises(RuntimeError):c.Controller(args,'single')

class PhysicsReceiptTests(unittest.TestCase):
    def targets(self):
        return {name:dict(energy=e,c2=c2,absolute_h_residual=1e-10,absolute_c2_residual=1e-10,orthogonality_frobenius=1e-12,
            requested=2,returned=2,dimension=3,reported_converged=2,boundary_gap=1.,selected_index=1,
            energies=[e,e+1],C2_values=[c2,c2+1],C2_residuals=[1e-10,1e-10],H_residuals=[1e-10,1e-10])
            for name,e,c2 in (('ground',1.,0.),('current',3.,3.),('stress',4.,0.))}
    def test_all_state_and_anchor_gates(self):
        self.assertEqual(c.validate_targets(self.targets()),0.)
        for mutate in (lambda t:t['ground']['H_residuals'].__setitem__(1,1e-3),
                       lambda t:t['ground'].update(reported_converged=1),
                       lambda t:t['ground'].update(absolute_h_residual=-1e-10),
                       lambda t:t['ground'].update(selected_index=2),
                       lambda t:t['ground']['C2_values'].__setitem__(0,.1)):
            t=self.targets();mutate(t)
            with self.assertRaises(RuntimeError):c.validate_targets(t)
    def test_benchmark_rejects_cache(self):
        for hit in (True,None):
            targets=self.targets()
            for t in targets.values():t['cache_hit']=hit
            dummy=SimpleNamespace(evaluate=lambda *a,**kw:dict(targets=targets))
            with self.assertRaises(RuntimeError):c.benchmark(dummy,SimpleNamespace(g_values='.9437,.943651,.9447'))

if __name__=='__main__':unittest.main(verbosity=2)
