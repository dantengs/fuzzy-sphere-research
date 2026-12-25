# Quadrature propagation, slice pCN and measurements

Build both C++17 shared libraries on Linux from the repository root.

```sh
make -C dqcp_v2/native
```

Use `make -C dqcp_v2/native layer` or `make -C dqcp_v2/native compute` for one library. Set `OUTPUT` and `COMPUTE_OUTPUT` for separate build destinations. Keep the filenames distinct. The computation library binds the already loaded NumPy OpenBLAS with `threadpoolctl` and checks its LAPACK integer ABI. The supported configuration is Linux with LP64 or suffixed ILP64 OpenBLAS. Guarded tensor measurements require at least 64 bits of significand precision in `long double`. Both kernels require normal IEEE arithmetic.

Use `DQCP_V2_COMPUTE_LIB` for an external compute library. `DQCP_V2_SAMPLER_BACKEND` and `DQCP_V2_MEASUREMENT_BACKEND` independently select `auto`, `cpp` or `python`. CLI equivalents are `--sampler-backend` and `--measurement-backend`. In auto mode an absent default library uses Python. A configured but invalid library raises an error. A NumPy or Numba propagation run can still use C++ sampling and measurements. Select Python for both options to reproduce the earlier implementation. See the CPU guide（原路径 `../CPU_BACKENDS.md`） for replay, numerical gates and Slurm tests.

For a node-local build, choose a node-specific output path. `-march=native` targets the instruction set of the build host.

```sh
export DQCP_V2_LAYER_LIB="${SLURM_TMPDIR:-/tmp}/libdqcp_v2_layer_${SLURM_JOB_ID}.so"
make -C dqcp_v2/native layer OUTPUT="$DQCP_V2_LAYER_LIB" ARCH_FLAGS=-march=native
```

`make_propagator("quadrature_strang2", n, g, dt, backend="cpp")` selects C++. Set `backend="numba"` for a strict reference run. `backend="numpy"` selects the independent vectorized implementation. Workers accept the same setting through `propagator_kwargs={"backend": "cpp"}`. `DQCP_V2_LAYER_BACKEND` sets the default for entry points that omit the option.

The `auto` default uses an existing library, then Numba, then NumPy in that order. `engine.backend` reports the actual choice. An explicitly configured library path or an installed library with an incompatible ABI raises an error during initialization. Explicit `use_numba=True` retains the previous Numba selection and optional NumPy fallback. `use_numba=False` selects NumPy. All positive orbital counts use the same rank-one update. The build specializes the matrix dimensions for N=8 and N=12.

The `dqcp_v2.so5_pqmc` and `dqcp_v2.current_campaign` command-line runners accept `--layer-backend auto|cpp|numba|numpy`. Each new `checkpoint_files` record in their JSON manifest includes `execution_backend` with the effective layer, its compilation method, the path and SHA-256 of the C++ library when applicable, and the bridge and Green QR modes. Earlier records retain their original metadata. Full-channel resumes can therefore add batches under a newly selected backend. The current-channel runner also locks its Python source hashes. Resume with the original source checkout or use a fresh output directory when those hashes change.
