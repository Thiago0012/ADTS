# Project status — R20 source / R22 documentation

The original R14 baseline remains available, with its NPAD results archived in `benchmarks/npad_rc_partial_2026-12-12.csv`. Its first real RC evaluation required 11,675.46 s; no complete reaction search was demonstrated. The present branch consolidates R15–R20, preserving all 186 R14 Python sources and adding 94 Python sources/scripts (280 total). CRC and byte-preservation checks were repeated for consolidation; historical scientific tests are archived results, not new execution.

| Stage | State | Remaining qualification |
|---|---|---|
| 1. ADTS-SOLV | R15–R16 implemented | Angular errors in silicates, nonpolar/radius calibration, full physical validation. GC1 remains Water default; GC2 is opt-in. |
| 2. SCF and DFT | R17–R18 main development complete | Full diffuse-basis solvated reactive sequences, root tracking/stability, scaling, global gradient quadrature. |
| 3. ERI and gradient | R19–R20 main development complete | Full 233-AO NPAD benchmarks, higher rank and pivots along paths; screening efficiency not demonstrated. |
| 4. Molecular mathematics | R21–R22 main development reported complete; reports and benchmark JSONs archived | Exact IRC, larger systems, electronic continuity, solvent angular errors and NPAD scaling. |
| 5. Energy models | Current: discussion and audit only | Functional/dispersion development and independent tests. |
| 6–8. BFE, integration, NPAD | Planned | Multiple paths under matched budget, validation and release. |
| 9. ADTS-APR | Deferred research | Candidate selection and adaptive local PES reconstruction from low-cost ensembles; no implementation. |

R20 passes regression in a real 17-atom geometry at HF/STO-3G gas phase (65 AOs); this is not production PBE0/233-AO in water. Isolated kernel speedups are not whole-job speedups. No independent ORCA/PySCF validation has been performed for the cumulative revision. Source publication does not imply readiness for production. See `docs/manual` and `benchmarks/R*/results.json` for scope and numbers.

## R22 evidence archive (14 December 2026)

The source tree in this branch is still R20 (v0.32 internal). The archived R21/R22 documentation and JSONs report development builds v0.33/v0.34, not newly executed tests. R22 preserves 294 earlier Python sources and adds 15 (309 cumulative). NH3 HF/STO-3G OPTTS-CONNECT standalone: 537 E/g evaluations, 60.062701 s including JIT, E=-55.43766531021239 Eh, norm(g)=1.202697314e-6 Eh/bohr, one imaginary mode -1081.376828 cm^-1, four descending branches agreeing in two discretizations. This is nuclear_connectivity, not certified IRC. The Rota C production protocol remains unqualified. See `docs/R21_MATH.md`, `docs/R22_MATH.md` and `benchmarks/R21_MATH/results.json`, `benchmarks/R22_MATH/results.json`.

The original R22 executable and LaTeX ZIP were located in the project library but raw-byte recovery was unavailable in this session. Do not label this documentation-only branch an R22 executable distribution. `main` remains the R14 baseline; no Stage 5 code or release has been created.
