# Quadrature propagation backend

Build the standard C++17 library on a Linux cluster node from the repository root.

```sh
make -C dqcp_v2/native
```

For a node-local build, choose a node-specific output path. `-march=native` targets the instruction set of the build host.

```sh
export DQCP_V2_LAYER_LIB="${SLURM_TMPDIR:-/tmp}/libdqcp_v2_layer_${SLURM_JOB_ID}.so"
make -C dqcp_v2/native OUTPUT="$DQCP_V2_LAYER_LIB" ARCH_FLAGS=-march=native
```

`make_propagator("quadrature_strang2", n, g, dt, backend="cpp")` selects C++. Set `backend="numba"` for a strict reference run. `backend="numpy"` selects the independent vectorized implementation. Workers accept the same setting through `propagator_kwargs={"backend": "cpp"}`. `DQCP_V2_LAYER_BACKEND` sets the default for entry points that omit the option.

The `auto` default uses an existing library, then Numba, then NumPy in that order. `engine.backend` reports the actual choice. An explicitly configured library path or an installed library with an incompatible ABI raises an error during initialization. Explicit `use_numba=True` retains the previous Numba selection and optional NumPy fallback. `use_numba=False` selects NumPy. All positive orbital counts use the same rank-one update. The build specializes the matrix dimensions for N=8 and N=12.
