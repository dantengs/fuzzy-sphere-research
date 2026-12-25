"""A posteriori one-step descendant diagnostics. No branch selection."""
from math import fsum, isfinite, sqrt


def column(assessment):
    ref = assessment["reference"]
    u = ref["modes"]
    p = ref["probes"]
    indices = ref["indices"]
    s = indices["S"]
    d = assessment["dipole"]
    blank = [None]*6
    prefix = [assessment["n"],assessment["verified_low_modes"],d["status"],d["dimension"]]
    probe = p.get("scalar_dipole")
    if len(s)<2 or not probe or not probe["weights"]:
        return prefix+blank
    weights = probe["weights"]
    if (len(weights)!=len(u) or any(not isfinite(v) or v<0 for v in weights)
            or fsum(weights)>1.00000011 or probe["norm"]<=0):
        raise ArithmeticError("invalid spectral weight")
    e = u[s[1]]["E"]
    a = u[s[0]]["E"]
    leakage = p["vacuum_dipole"]["norm"]/probe["norm"]
    lower = fsum(w for v,w in zip(u,weights) if v["E"]<e-1.e-7)

    def bound(key,unit):
        if not indices[key] or not assessment["verified_low_modes"]:
            return None
        omega = (u[indices[key][0]]["E"]-a)/unit
        if omega<=0:
            return None
        mass = fsum(max(0.,abs(v["E"]-e-omega)*sqrt(w)-v["errors"]["H"])**2
                    for v,w in zip(u,weights))
        return sqrt(mass/(1.+1.e-7))/(2.*omega)

    return prefix+[len(u),fsum(weights),lower,leakage,bound("J",2),bound("T",3)]


def diagnostic_table(rows):
    header = ["N","verified_low_modes","candidate","candidate_DeltaS","stored_modes",
              "stored_weight","lower_weight","vacuum_to_scalar_norm",
              "eta_J_numerical_lower_bound","eta_T_numerical_lower_bound"]
    return [header]+[column(a) for a in rows]
