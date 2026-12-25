"""Ising measurement kernels for the current CPython ABI."""

try:
    from ._ising_mc import ABI, measure, moments
    if ABI != 1:
        raise ImportError("Incompatible Ising measurement ABI")
except ImportError as exc:
    raise ImportError(
        "Build the Ising C++ backend from experiments/ising_mc_benchmark "
        "with 'make -B -C native PYTHON=/path/to/python' using the running "
        "interpreter and matching headers. Set ISING_MC_BACKEND=python "
        "only to select the reference implementation."
    ) from exc
