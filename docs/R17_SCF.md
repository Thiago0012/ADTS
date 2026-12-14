# ADTS v0.29 — R17-SCF | Development candidate

Scope: electronic solver and DFT quadrature only. R16 solvent physics, integral model, functional forms, nuclear optimizer, saddle search and network algorithms remain unchanged. 212 prior Python files retained byte-for-byte. New modules use R17 suffix. Native engine only; no external quantum executable needed.

## Scientific contract

At fixed nuclear coordinates R, solve F[P;R] C = S C epsilon, with C^T S C = I, one density per spin. The final criteria remain the R16 energy change < 1e-10 Eh and Frobenius commutator norm < 1e-8; Aufbau update norm <= 1e-5. R17 does not change the energy functional, Cholesky tolerance, quadrature resolution or solvent profile in order to accelerate SCF. Nuclear convergence and electronic convergence are distinct. A converged Aufbau state is not proof of electronic stability or the lowest SCF root.

### Orbital projection and controlled reuse

For identical AO basis, element order, charge, multiplicity and numerical protocol, keep up to eight converged occupied orbital pairs per Oracle instance. Select the closest recent geometry by maximum atomic Cartesian displacement <= 0.35 bohr. This conservative distance uses fixed labels and does not align or permute molecules. Compute T_mu,nu = <chi_mu(new)|chi_nu(old)> explicitly using normalized contracted AO overlaps; Y = S_new^{-1} T C_old. Orthogonalize occupied space as C_trial = Y (Y^T S_new Y)^(-1/2); P_trial = C_trial C_trial^T per spin. Reject projection if Gram eigenvalues outside [0.7,1.01], invalid shape, trace or metric idempotency, and fall back to core guess. The thresholds are provisional engineering safeguards, not claims of physical validity. The seed supplies only an initial guess, never an energy or gradient. Memory is process-local and lost at restart. Protocol hashing retains previous conservative full-source hash; do not reuse R16 checkpoints. Explicit initial_density remains supported.

Adaptive mode starts DIIS earlier for a projected seed (without forced startup damping); cold guess retains legacy startup. If residual grows abruptly, reset DIIS and damp (bounded resets); if a projected guess stalls, discard it and restart from core within the same total iteration budget. All final thresholds remain unchanged. These recovery paths are heuristic; difficult electronic-state transitions/near-degeneracies need systematic stress tests. Small occupied-virtual gaps (<0.05 Eh, heuristic diagnostic) are reported; no automatic root selection or orbital stability analysis. Do not interpret warm-start convergence alone as a guarantee of the same electronic root. Compare independent guesses when needed.

### DFT grid

Same radial Gauss-Legendre mapping, angular product quadrature and Becke partition as R9/R16. R17 parallelizes independent grid points with Numba, using the same Gaussian contractions and derivatives; no fastmath or screening. Cache weights, AO values and AO first derivatives once per geometry. Mode selected from estimated bytes = 8*Npoints*(1+4*NAO); cap min(20% of effective work-memory limit, 4 GiB). If the full cache does not fit, compute blocks on demand using the new kernel; no grid changes, no precision changes. Cache released before nuclear gradient work. Work-memory limits are estimates, not hard RSS guarantees; disk-backed integral and solvent factors coexist with the cache. Allocation failure falls back to streaming. Independent per-point output and original block reduction order. For 17 atoms/233 AO/45,14,28 there are 299880 points and 2238304320 bytes (2.08 GiB). A 2800 MiB work budget selects streaming; 96000 MiB selects cache if actual available memory permits.

Gradient: new parallel AO value/first/second derivative kernel in grid_kernel_r17; Becke nuclear derivatives and XC contraction formula retained in grid_derivative_r17. Entire XC gradient is NOT parallelized. Final SCF XC energy is retained for the derivative consistency check, eliminating one full redundant XC evaluation. No Pulay, two-electron or solvent derivative modifications.

### Input and observability

`! PBE0 6-31+G(d,p)-6d ENGRAD TightSCF ADTS-SOLV(Water)`

`TightSCF` and `AdaptiveSCF` select the same adaptive method with existing R16 convergence limits. Adaptive is default in R17. `LegacySCF` chooses cold-start/reference grid generator with cache disabled at input layer, useful for control; `NoGridCache` disables cache without reverting the optimized generator. Only one of TightSCF/AdaptiveSCF/LegacySCF allowed. Existing `%scf maxiter`, `chol_tol`, `%grid grid`, solvent aliases, `%pal`, `%maxcore` retained. No automatic grid refinement or silent changes. Water remains GC1, GC2 remains explicit experimental profiles. `SCF_GUESS`, `XC_CACHE_PLAN`, `XC_CACHE_READY`, `XC_CACHE_SUMMARY`, `SCF_CONTROL_SUMMARY`, `SCF_COLD_FALLBACK`, `SCF_DIIS_RESET`, `SCF_SMALL_GAP_WARNING` appear in the report when applicable. Timings split J/K, XC, solvent and Fock calls; JIT cold time is included in preparation on first call.

## Validation (local, Numba real; 4 CPU quota; OpenBLAS limited to 1 in scripts)

See R17_validation and R12/test_*_r17.py. These are regressions against R16, not independent physical certification. H2O PBE0/STO-3G, GC1 74 points per atom, grid (20,10,20), three geometries: 9,9,9 reference cycles vs 9,7,7 adaptive; max |delta E| 4.3e-14 Eh. First timing includes cold compilation; do not compare it as speedup. OH- PBE0/STO-3G with GC1 74: 8 -> 6 cycles at displaced geometry; initial regression total gradient error ~2.02e-9 Eh/bohr. AO Hessian kernel separately checked against original for SiO 42 AO diffuse/d, restricted and unrestricted; XC gradient discrepancy 6.94e-18 Eh/bohr. Final R17 standalone H2O/GC1 200 points/atom ENGRAD completed, energy -75.25246509980741 Eh, 9 cycles, ~36.65 s including JIT; see full .out. R17 retains original solvent interface and parameters; HF H2, PBE OH doublet, PBE0 H2O GC2/110 tested against R16 with max energy deviation 2.85e-14 Eh. Failed-distance seed rejected; actual stalled DIIS fallback not yet demonstrated by a difficult system.

Grid prep microbenchmark: synthetic 17-atom composition matching Rota C, 233 AO, 2048 grid points, no full energy or gradient evaluation; 3 runs with warmed JIT: medians 0.46258 s reference, 0.02682 s optimized 1 thread, 0.00929 s optimized 4 threads. AO Hessian subkernel benchmark (128 synthetic points, same AO count): 0.12361 s reference vs 0.000495 s optimized 4 threads; not full XC gradient. No 32-thread or NPAD benchmark. The computational budget of the full Rota C cannot be predicted from these isolated numbers.

### DFT grid quality (PBE0/STO-3G, OH-, gas phase)

Single arbitrary rigid rotation, complete SCF+gradient: (30,12,24) max gradient difference 1.7594e-4; (45,14,28) 3.0203e-5; (60,20,40) 8.8322e-6 Eh/bohr. Adjacent grids (45->60) still differ 6.1408e-5 Eh/bohr at the original orientation. One rotation is not a convergence certificate; no universal default change. This remains a limiting factor for 1e-5 Eh/bohr nuclear convergence and numerical Hessians. Need a more extensive rotational and quadrature study, particularly Si/O anions and different basis sets. The solvent GC2 qualifications remain open separately.

## Reproduce

Run in a Linux compute allocation with at least four cores. From source root:

```
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python R12/test_grid_r17.py
python R12/test_scf_r17.py
python R12/test_interface_r17.py
python R12/test_modes_r17.py
python R12/test_xc_gradient_r17.py
python R12/test_gradient_r17.py
python R12/study_grid_rotation_r17.py
./adts --version
```

Standalone overlay includes R15 and R16, requires verified original R14 distribution. Do not run inputs inside the installation; copy to separate job folder. Standalone H2O smoke test is not a full NPAD or Rota C validation.

## Unresolved / next step of stage 2

- Benchmark full Rota C on same NPAD node at controlled 1/4/8/16/32 threads, BLAS vs Numba separately; compare legacy vs adaptive cold and a sequence of fixed nearby geometries. Record SCF times, peak RSS, E/g differences, electronic root/occupations. Single ENGRAD does not measure orbital reuse.
- Improve convergence in near-degenerate cases via independent guesses, orbital stability checks and robust direct minimization/second-order strategy if evidence warrants it. Test stretched bonds and proton transfer. Keep electronic state identity and separate spin states.
- Study DFT grid quadrature and rotation to meet requested gradient accuracy; do not relax geometric criteria to hide integration errors.
- Persistent occupied orbitals/restart, all-XC-gradient parallelism, J/K contraction, two-electron gradients and nuclear optimizers are subsequent separate tasks. Do not advertise the R17 as production TS-qualified.

References: ORCA 6.1.1 manual, SCF section https://orca-manual.mpi-muelheim.mpg.de/contents/essentialelements/scf.html ; Q-Chem manual SCF convergence https://manual.q-chem.com/5.1/sect-convergence.html . R17 implements its own native kernels; reference manuals inform design, not external runtime dependencies.
