"""Single-cone chiral Ising Gross-Neveu-Yukawa PQMC on the sphere (arXiv:2611.37075).

Independent benchmark package validating the current PQMC methodology (joint-layer
centered-density HS exponential, two-sided thin-QR stabilization, equal-time Wick
contractions, whole-layer MALA vs SlicePCN updates, and whole-chain resampling)
without modifying frozen v1 packages.
"""

from .model import SphericalIsingModel, gaunt_vertices_reference, wigner_3j
from .propagator import CenteredDensityPropagator
from .stabilization import (
    qr_positive,
    qr_transport_positive,
    midpoint_green_and_phase,
    cross_cut_diagnostics,
    verify_path_high_precision,
)
from .observables import (
    measure_midpoint,
    reweight_chains,
    realspace_correlator,
)
from .sampler import JointLayerMALASampler, JointLayerSlicePCNSampler
from .parallel import run_ising_chains

__all__ = [
    "SphericalIsingModel",
    "gaunt_vertices_reference",
    "wigner_3j",
    "CenteredDensityPropagator",
    "qr_positive",
    "qr_transport_positive",
    "midpoint_green_and_phase",
    "cross_cut_diagnostics",
    "verify_path_high_precision",
    "measure_midpoint",
    "reweight_chains",
    "realspace_correlator",
    "JointLayerMALASampler",
    "JointLayerSlicePCNSampler",
    "run_ising_chains",
]
