"""Only the explicit portable backends are part of this snapshot."""


def resolve_backend(name, has_numba):
    if name == "numpy" or (name == "numba" and has_numba):
        return name, None
    raise ValueError("backend outside frozen scope")


def quadrature_layer(*args, **kwargs):
    raise RuntimeError("C++ disabled")
