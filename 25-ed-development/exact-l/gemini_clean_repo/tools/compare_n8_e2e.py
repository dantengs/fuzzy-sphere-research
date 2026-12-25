import sys
import tomllib

def compare(path_new, path_ref, model_name):
    print(f"==================================================")
    print(f"       COMPARISON REPORT: {model_name} (N=8)")
    print(f"==================================================")
    with open(path_new, "rb") as f:
        d_new = tomllib.load(f)
    with open(path_ref, "rb") as f:
        d_ref = tomllib.load(f)

    keys = ["alpha", "delta_s", "ope_original"]
    for k in keys:
        v_new = d_new.get(k)
        v_ref = d_ref.get(k)
        diff = abs(v_new - v_ref)
        rel = diff / abs(v_ref) if v_ref != 0 else diff
        print(f"{k:<15}: New = {v_new:.15f} | Ref = {v_ref:.15f} | Diff = {diff:.2e} (Rel = {rel:.2e})")

    # compare energies
    if "energies" in d_new and "energies" in d_ref:
        ens_new = d_new["energies"]
        ens_ref = d_ref["energies"]
        print("\n--- Low-lying Energies Comparison ---")
        for i, (e_n, e_r) in enumerate(zip(ens_new, ens_ref)):
            diff = abs(e_n - e_r)
            rel = diff / abs(e_r) if e_r != 0 else diff
            print(f"Level {i+1:<2}: New = {e_n:.15f} | Ref = {e_r:.15f} | Diff = {diff:.2e} (Rel = {rel:.2e})")

if __name__ == "__main__":
    if len(sys.argv) >= 4:
        compare(sys.argv[1], sys.argv[2], sys.argv[3])
    else:
        print("Usage: compare_n8_e2e.py <new_summary> <ref_summary> <model_name>")
