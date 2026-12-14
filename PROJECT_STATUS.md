# Project status — R20 consolidation

The original R14 baseline remains available, with its NPAD results archived in `benchmarks/npad_rc_partial_2026-12-12.csv`. Its first real RC evaluation required 11,675.46 s; no complete reaction search was demonstrated. The present branch consolidates R15–R20, preserving all 186 R14 Python sources and adding 94 Python sources/scripts (280 total). CRC and byte-preservation checks were repeated for consolidation; historical scientific tests are archived results, not new execution.

| Stage | State | Remaining qualification |
|---|---|---|
| 1. ADTS-SOLV | R15–R16 implemented | Angular errors in silicates, nonpolar/radius calibration, full physical validation. GC1 remains Water default; GC2 is opt-in. |
| 2. SCF and DFT | R17–R18 main development complete | Full diffuse-basis solvated reactive sequences, root tracking/stability, scaling, global gradient quadrature. |
| 3. ERI and gradient | R19–R20 main development complete | Full 233-AO NPAD benchmarks, higher rank and pivots along paths; screening efficiency not demonstrated. |
| 4. Molecular mathematics | Next | Optimizers, curvature and validated IRC. |
| 5. Energy models | Planned | Functional/dispersion development and independent tests. |
| 6–8. BFE, integration, NPAD | Planned | Multiple paths under matched budget, validation and release. |

R20 passes regression in a real 17-atom geometry at HF/STO-3G gas phase (65 AOs); this is not production PBE0/233-AO in water. Isolated kernel speedups are not whole-job speedups. No independent ORCA/PySCF validation has been performed for the cumulative revision. Source publication does not imply readiness for production. See `docs/manual` and `benchmarks/R*/results.json` for scope and numbers.
