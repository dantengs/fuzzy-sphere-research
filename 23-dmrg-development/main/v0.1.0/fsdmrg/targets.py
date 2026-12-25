"""Target states for the block2 run: (2S of the diagonal SU(2), 2Lz, auxiliary operator).

Diagonal SU(2) = SU(2)_A + SU(2)_B with A=(1,3), B=(2,4). Representation content used here
(SO(5) -> SU(2)_A x SU(2)_B): 1 = (0,0); 5 = (1/2,1/2)+(0,0); 10 = (1,0)+(0,1)+(1/2,1/2);
14 = (1,1)+(1/2,1/2)+(0,0).

* vacuum : lowest state with S=0, Lz=0                          -> bare H
* V      : lowest S=1 state (V's (1/2,1/2) contains S=1)          -> bare H
* T14    : lowest S=2 state ((1,1) component)                     -> bare H
* S      : S=0, Lz=0, second singlet. V, T14, J have S=0 parts and the stress tensor has an
           Lz=0 component, so H + lambda_L L^2 + lambda_C C2 and a vacuum projector.
* current: S=1, Lz=1 (2Lz=2), the (1,0) part of the adjoint. dV (L=1, S_B=1/2) lies lower, so
           H + mu * S_B^2 (current has S_B=0).
* stress : S=0, Lz=2 (2Lz=4): L>=2 automatically; d^2 V is lower, so H + lambda_C C2.
"""
TARGETS = {
    "vacuum":  dict(twos=0, two_lz=0, target_L=0, target_C2=0.0, aux={}, project=[]),
    "V":       dict(twos=2, two_lz=0, target_L=0, target_C2=2.0, aux={}, project=[]),
    "T14":     dict(twos=4, two_lz=0, target_L=0, target_C2=5.0, aux={}, project=[]),
    "S":       dict(twos=0, two_lz=0, target_L=0, target_C2=0.0, aux={"L2": "lambda_L", "C2": "lambda_C"},
                    project=["vacuum"]),
    "current": dict(twos=2, two_lz=2, target_L=1, target_C2=3.0, aux={"SB2": "mu_SB"}, project=[]),
    "stress":  dict(twos=0, two_lz=4, target_L=2, target_C2=0.0, aux={"C2": "lambda_C"}, project=[]),
    # (s_A,s_B)=(0,0) components used by the Tcc OPE conventions (lowest C2=2 / C2=5 of block s0_s0_L0):
    # S=0, Lz=0, + mu_SA S_A^2 (forces s_A=s_B=0) + lambda_L L^2 (removes dphi, L=1), projected.
    "phi00":   dict(twos=0, two_lz=0, target_L=0, target_C2=2.0, aux={"SA2": "mu_SA", "L2": "lambda_L"},
                    project=["vacuum"]),
    "T00":     dict(twos=0, two_lz=0, target_L=0, target_C2=5.0, aux={"SA2": "mu_SA", "L2": "lambda_L"},
                    project=["vacuum", "phi00"]),
    # Lz=0 component of the stress tensor (for the O_S calibration <stress|O_S^(2)|0> = 0 and the
    # stress channels): C2=0 forces s_A=s_B=0; projecting vacuum and S leaves the L=2 singlet lowest.
    # Its energy must equal that of the Lz=2 'stress' target (built-in check).
    "stress00": dict(twos=0, two_lz=0, target_L=2, target_C2=0.0, aux={"C2": "lambda_C"},
                     project=["vacuum", "S"]),
}
