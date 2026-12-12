# Status — 2026-12-12

## Established
- R14 includes organized human-readable output, structured event logs, individual reaction-mechanism exports and resource checks. The original standalone archive was installed successfully by the user at NPAD.
- Development reports describe H2 HF/STO-3G SP/ENGRAD/OPT/FREQ, NH3 inversion saddle refinement (one imaginary mode), H2O PBE0 with ADTS solvation regression, and synthetic-network export tests. These are historical results, not a fresh independent audit.
- Real NPAD RC test: first E = -1184.7252407353726 Eh; norm = 0.007886282438321339 Eh/bohr; 23 SCF iterations; first complete ENGRAD 11675.46 s. Notebook R13: E = -1184.7252407353851 Eh; norm = 0.007886282437143673 Eh/bohr; 11164.70 s.
- Latest partial NPAD log: five electronic evaluations, four complete gradients, fifth solvent gradient started at 54447.87 s. Still optimizing RC, no complete RC/PC network or characterized TS.

## Open
- R15 performance: profile Fock, XC, solvent gradient, two-electron gradient and disk-backed Cholesky; control BLAS/OpenMP nesting; benchmark on same node with 4/8/16/32 threads, memory/I/O measured. Reuse prior SCF density with basis/geometry checks and fallback.
- Validate full gradient components vs finite differences and independent reference with consistent basis, grid and solvent definitions. Do not equate ADTS solvent with SMD.
- Checkpoint recovery during expensive evaluations, complete network validation, true IRC vs approximate branches, visualizer compatibility, standalone reproducibility and license audit.
- BFE is a research hypothesis. Benchmark on known analytic PES before changing production search.
