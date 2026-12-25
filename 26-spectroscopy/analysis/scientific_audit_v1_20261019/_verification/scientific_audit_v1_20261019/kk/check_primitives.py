"""Read independently exported small primitive matrices and reconstruct all K².
Run tests before data: python check_primitives.py test
Then: python check_primitives.py audit --export ./primitive_export
"""
from __future__ import annotations
import argparse, csv, io, json, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
import tomllib
import numpy as np
from independent_kk_audit import (HERE, KKROOT, readcsv, writecsv, writejson, sha,
    reconstruct_k2, mode_metrics, source_guard, arithmetic_error, ARITH_RTOL, C2_ATOL)

def matrix(data,record):
    if record["dtype"]!="little_endian_float64" or record["order"]!="F": raise ValueError("unexpected matrix encoding")
    shape=tuple(record["shape"]); offset=record["offset"]; count=math.prod(shape)
    if offset<0 or offset+count*8>len(data): raise ValueError("matrix outside binary bounds")
    return np.frombuffer(data,dtype="<f8",count=count,offset=offset).reshape(shape,order="F")

class PrimitiveTests(unittest.TestCase):
    def test_column_major_positive(self):
        raw=np.array([1.,2.,3.,4.],dtype="<f8").tobytes()
        np.testing.assert_equal(matrix(raw,dict(offset=0,shape=[2,2],dtype="little_endian_float64",order="F")),[[1,3],[2,4]])
    def test_bounds_negative(self):
        with self.assertRaises(ValueError): matrix(b"",dict(offset=0,shape=[2,2],dtype="little_endian_float64",order="F"))
    def test_encoding_negative(self):
        with self.assertRaises(ValueError): matrix(b"",dict(offset=0,shape=[0,0],dtype="float64",order="C"))
    def test_zero_modes_positive(self):
        x=mode_metrics(np.zeros((2,0)),np.zeros((2,2)),[1,2]); self.assertEqual(x["K2"].size,0)

def tests():
    buf=io.StringIO(); result=unittest.TextTestRunner(stream=buf,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(PrimitiveTests))
    (HERE/"primitive_tool_tests.txt").write_text(buf.getvalue(),encoding="utf-8")
    writejson(HERE/"primitive_tool_test_receipt.json",dict(tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),success=result.wasSuccessful(),tool_sha256=sha(__file__),general_tool_sha256=sha(HERE/"independent_kk_audit.py")))
    print(buf.getvalue())
    if not result.wasSuccessful(): raise SystemExit(1)

def audit(export):
    t=json.loads((HERE/"primitive_tool_test_receipt.json").read_text(encoding="utf-8"))
    if not t["success"] or t["tool_sha256"]!=sha(__file__) or t["general_tool_sha256"]!=sha(HERE/"independent_kk_audit.py"): raise RuntimeError("test current tools first")
    channel_rows=[]; raw_rows=[]; mode_rows=[]; edge_rows=[]; structural=[]; calrows=[]; errors=[]
    inventory=readcsv(HERE/"physical_level_threshold_inventory.csv")
    candidatekeys={(int(r["N"]),r["sector"],int(r["L"]),int(r["raw_index"]),float(r["threshold"])):r for r in inventory}
    maxima=defaultdict(float)
    for n in range(5,11):
        path=Path(export)/f"N{n}.toml"; met=tomllib.loads(path.read_text(encoding="utf-8")); binary=(Path(export)/f"N{n}.bin").read_bytes()
        if sha(Path(export)/f"N{n}.bin")!=met["binary_sha256"]: raise ValueError("binary SHA mismatch")
        coeff=met["coefficients"]; edges={}
        calrows.append({k:met[k] for k in ("N","alpha","E0","coefficients","descendant_gap_error","calibration_leakage","calibration_error")})
        for ed in met["edges"]:
            e=dict(ed,overlaps=np.array([matrix(binary,r) for r in ed["overlaps"]]))
            edges[(ed["a"],ed["b"],ed["li"],ed["lf"])]=e
            K=np.tensordot(coeff,e["overlaps"],axes=(0,0))
            gram=matrix(binary,ed["image_gram"])
            total=np.einsum("a,abi,b->i",coeff,gram,coeff)
            captured=np.sum(np.abs(K)**2,axis=0)
            residual=total-captured
            # Full image norm includes targets above source; it independently
            # quantifies omitted image norm before any lowering-energy mask.
            edge_rows.append(dict(N=n,sector=f"s{ed['a']}_s{ed['b']}",li=ed["li"],lf=ed["lf"],source_count=len(ed["source_E"]),target_count=len(ed["target_E"]),target_full=ed["target_full"],target_frontier=ed["target_frontier"],target_status=ed["target_status"],min_full_image_minus_saved_norm=float(residual.min(initial=0.)),max_full_image_minus_saved_norm=float(residual.max(initial=0.)),relative_omitted_image_norm=float(np.sum(np.maximum(residual,0))/max(1.,np.sum(np.abs(total)))),source_sha=ed["source_sha"],target_sha=ed["target_sha"],cache_sha=ed["sha256"]))
        rawexport=readcsv(KKROOT/f"N{n}"/"raw_kk_diagnostics.csv")
        rlookup={(r["sector"],int(r["L"]),int(r["raw_index"]),float(r["threshold"])):r for r in rawexport}
        modeexport=readcsv(KKROOT/f"N{n}"/"projected_modes.csv")
        mlookup={(r["sector"],int(r["L"]),int(r["C2"]),int(r["mode"]),float(r["threshold"])):r for r in modeexport}
        for p in met["projections"]:
            a,b,L=p["a"],p["b"],p["L"]; sector=f"s{a}_s{b}"
            required=[1] if L==0 else [L-1,L,L+1]
            pe=[edges[(a,b,L,lf)] for lf in required if (a,b,L,lf) in edges]
            for e in pe:
                if e["source_sha"]!=p["source_sha"]: raise ValueError("primitive edge/projection source binding")
            for ch in p["channels"]:
                ids=ch["source_ids"]; threshold=ch["threshold"]; C2=ch["C2"]
                if "K2" not in ch: continue
                stored=matrix(binary,ch["K2"])
                rebuilt,details=reconstruct_k2(pe,coeff,ids,p["source_E"],p["source_C2"],L)
                er=arithmetic_error(stored,rebuilt); maxima["K2_matrix_relative"]=max(maxima["K2_matrix_relative"],er)
                eig=np.linalg.eigvalsh(rebuilt); ke=arithmetic_error(eig,ch["k2_values"]); maxima["K2_eigenvalue_relative"]=max(maxima["K2_eigenvalue_relative"],ke)
                observed_missing=[lf for lf in required if (a,b,L,lf) not in edges]
                guard=np.ones(len(ids),dtype=bool)
                for e in pe: guard &= source_guard(np.asarray(p["source_E"])[np.array(ids,dtype=int)-1],e["target_E"],e["target_full"],e["target_frontier"],e["energy_atol"])
                channel_rows.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,source_count=len(ids),excluded_count=len(ch["excluded_ids"]),saved_status=ch["status"],saved_missing_L=";".join(map(str,ch["missing_L"])),observed_missing_L=";".join(map(str,observed_missing)),K2_relative_error=er,eigenvalue_relative_error=ke,minimum_K2_eigenvalue=float(eig.min(initial=0)),independent_guard_all=bool(np.all(guard)),saved_CFT_primary_certified=ch["CFT_primary_certified"],details=json.dumps(details)))
                if er>ARITH_RTOL or ke>ARITH_RTOL: errors.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,kind="K2_matrix_or_eigenvalue",error=max(er,ke)))
                for i,rawid in enumerate(ids):
                    d=rlookup[(sector,L,rawid,threshold)]; re=arithmetic_error(rebuilt[i,i],float(d["raw_K2"])); maxima["raw_K2_relative"]=max(maxima["raw_K2_relative"],re)
                    raw_rows.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,raw_index=rawid,K2_rebuilt=float(np.real(rebuilt[i,i])),K2_export=float(d["raw_K2"]),relative_error=re,guard_independent=bool(guard[i]),guard_export=d["guarded"]))
                    if re>ARITH_RTOL: errors.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,raw_index=rawid,kind="raw_K2",error=re))
                    if threshold==.25:
                        possible=0
                        for e in pe:
                            possible+=int(np.sum((np.asarray(e["target_E"])<p["source_E"][rawid-1]-e["energy_atol"]) & (np.abs(np.asarray(e["target_C2"])-C2)<C2_ATOL)))
                        r=candidatekeys.get((n,sector,L,rawid,threshold))
                        if possible==0:
                            structural.append(dict(N=n,sector=sector,L=L,C2=C2,raw_index=rawid,lowering_target_count=0,independent_guard=bool(guard[i]),stored_K2_diagonal=float(stored[i,i]),raw_Delta=met["alpha"]*(p["source_E"][rawid-1]-met["E0"]),track_id=r["track_id"] if r else "",operator_key=r["operator_key"] if r else "",candidate=r["finite_N_candidate"] if r else "",corrected_category=r["corrected_category"] if r else "",reason="no_same_C2_strictly_lower_target;K_lower_column_zero_by_construction"))
                if "Q" not in ch: continue
                Q=matrix(binary,ch["Q"]); E=np.asarray(p["source_E"])[np.array(ids,dtype=int)-1]
                metrics=mode_metrics(Q,rebuilt,E)
                maxima["Q_orthogonality_relative"]=max(maxima["Q_orthogonality_relative"],metrics["orthogonality"])
                for name,old in (("energy",ch["energies"]),("sigmaE",ch["sigmaE"])):
                    er2=arithmetic_error(metrics[name],old); maxima[name+"_relative"]=max(maxima[name+"_relative"],er2)
                    if er2>ARITH_RTOL: errors.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,kind=name,error=er2))
                # Verify range(Q) equals the entire K2<=threshold subspace,
                # independently of basis/eigenvector signs and H diagonalization.
                vals,U=np.linalg.eigh(rebuilt); U=U[:,vals<=threshold]
                projector_error=arithmetic_error(Q@Q.conj().T,U@U.conj().T); maxima["lowK_projector_relative"]=max(maxima["lowK_projector_relative"],projector_error)
                if projector_error>ARITH_RTOL: errors.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,kind="lowK_projector",error=projector_error))
                for j in range(Q.shape[1]):
                    m=mlookup[(sector,L,C2,j+1,threshold)]; kerr=arithmetic_error(metrics["K2"][j],float(m["K2"])); maxima["mode_K2_relative"]=max(maxima["mode_K2_relative"],kerr)
                    mode_rows.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,mode=j+1,K2_rebuilt=float(metrics["K2"][j]),K2_export=float(m["K2"]),K2_relative_error=kerr,energy_rebuilt=float(metrics["energy"][j]),sigmaE_rebuilt=float(metrics["sigmaE"][j]),sigmaDelta_rebuilt=met["alpha"]*float(metrics["sigmaE"][j]),Q_orthogonality_error=metrics["orthogonality"],projector_relative_error=projector_error))
                    if kerr>ARITH_RTOL: errors.append(dict(N=n,sector=sector,L=L,C2=C2,threshold=threshold,mode=j+1,kind="mode_K2",error=kerr))
    writecsv(HERE/"primitive_channel_reconstruction.csv",channel_rows); writecsv(HERE/"primitive_raw_K2_reconstruction.csv",raw_rows)
    writecsv(HERE/"primitive_mode_reconstruction.csv",mode_rows); writecsv(HERE/"primitive_edge_coverage.csv",edge_rows)
    writecsv(HERE/"structurally_automatic_lowK.csv",structural); writecsv(HERE/"primitive_calibrations.csv",calrows); writecsv(HERE/"primitive_discrepancies.csv",errors)
    summary=dict(Ns=list(range(5,11)),edge_count=len(edge_rows),projection_channel_threshold_count=len(channel_rows),raw_guarded_threshold_rows=len(raw_rows),mode_count=len(mode_rows),discrepancy_count=len(errors),maxima=dict(maxima),structural_zero_columns_default=len(structural),structural_zero_candidate_selected=sum(r["candidate"]=="True" for r in structural),all_sources_read_only=True,new_operator_action=False,eigenvectors_loaded=False,arithmetic_relative_tolerance=ARITH_RTOL,relative_denominator="max(1,norms)",scope="all existing edge/projection small primitive matrices across N5..10; independent Python reconstruction; no microscopic operator rederivation")
    writejson(HERE/"primitive_reconstruction_summary.json",summary); print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("command",choices=["test","audit"]); p.add_argument("--export",type=Path); a=p.parse_args()
    tests() if a.command=="test" else audit(a.export)
