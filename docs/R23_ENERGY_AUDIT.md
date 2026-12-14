# Stage 5 — R23 energy audit (initial research, not a release)
14 December 2026. Scientific baseline R22/v0.34; accessible executable tree R20/v0.32. R22 original source import remains a prerequisite for integration. No modification of historical engine files or public version number. BFE and APR deferred.

## Findings from accessible code
- engine/R12/run_r20.py gates the integrated driver to packed HF/PBE/PBE0 and explicitly rejects dispersion_s6. input_r20.py has historical method names and D2-like option; parser recognition is not support.
- engine/R12/engine_r20.py computes one-electron, Coulomb, XC, exact exchange (global ax for PBE0), nuclear and optional ADTS-SOLV energies. Packed long-range exchange explicitly rejected. The result does not expose a complete additive electronic energy ledger. Verify custom ax semantics and spin handling before introducing new methods.
- engine/R12/gradient_r20.py supports HF/PBE/PBE0, one-body/Pulay/nuclear, two-body, XC and solvent; s/p/d domain. XC energy check against SCF grid value. No packed dispersion term.
- engine/R12/oracle_r20.py hashes configuration, code and dependency versions; preserves separate SP and E/g checkpoints. Future functional parameters, dispersion table version, damping, basis, grid and solvation settings must enter identity.
- grid_r18.py, grid_r17.py and grid_derivative_r18.py preserve geometry-local quadrature. Audit XC density derivatives and spin conventions independently before adding new forms. Some imported historical XC files were not accessible at the attempted R12 paths; no full XC implementation audit claimed.

## Development gates
1. Energy ledger, fixed protocol identity, capability matrix; regress HF/PBE/PBE0 on common geometries with independent program, matched bases/Cartesian shells, tight SCF/grid/pivot settings. Inspect original R22 source before integration.
2. Separate D3(0) and D3(BJ) with published parameters, coordination-number derivatives, optional three-body term explicitly specified, no duplicate correction. Compare energies/forces against independent D3 implementation.
3. Range-separated Coulomb/exchange integrals: erf(omega*r)/r, full Coulomb unchanged, LR exchange factors separately; s/p/d recurrences and derivatives, Schwarz bounds, pivot continuity, memory/time. Test limits, symmetry, quadrature and independent ERIs.
4. Implement published wB97X-D3 (Lin et al., DOI 10.1021/ct300715s) only after steps 1–3, with matching SR exchange and correlation, 19.5728% SR / 100% LR HFX and omega=0.25 bohr^-1, D3(0). Not PBE0 plus D3; not wB97X-D3BJ. Compare with ORCA same method, basis, geometry, numerical settings first in vacuum; ADTS-SOLV is not SMD. No silent parameter adaptation.
5. Independent chemical tests: BH76, PX13, WCPT18, S66, reaction energies, small molecules and silicate RC/TS/INT/PC plus displaced points. Use separate development/validation/test families; compare with higher-level data where feasible. Evaluate barrier errors, force errors, topology, root continuity and cost. Numerical implementation agreement is distinct from chemical accuracy.
6. Future own method: research candidate, not a new validated functional. Start with constrained correction to a fixed energy baseline or fixed-coefficient functional family, not geometry-dependent mixing without chain-rule forces. Train against matched reference energy differences and gradients including distorted/reactive structures; test unseen families; no universal accuracy claims. Do not equate GFN2-xTB (semiempirical tight binding) with DFT.

## First executed mathematical test
research/stage5/r23_range_reference.py checks scalar long-range Boys factors against direct quadrature, complement identity, central differences and limits. 504 parameter combinations; see benchmarks/R23_ENERGY/range_reference_results.json. This is not molecular ERI, XC, D3, SCF or TS validation; no production integration. Thresholds are provisional scalar-test engineering criteria.

## Sources provided by researcher
- https://arxiv.org/html/2510.21368v1 : Goswami thesis, 2025; electronic structure chapter and GPR/search methods; mainly stages 4/6/9.
- https://www.researchgate.net/publication/7074371_A_Stability_Boundary_Based_Method_for_Finding_Saddle_Points_on_Potential_Energy_Surfaces : Reddy/Chiang, TRUST-TECH (2006); BFE/APR research, not functional.
- https://par.nsf.gov/servlets/purl/10612974 : PDF inaccessible; catalog title Exploring potential energy surfaces identified, no detailed claims.
- https://hj.hi.is/reikniefnfr/SaddlePointChapter.pdf : Asgeirsson/Jonsson, CI-NEB, MMF, ridge tracing; stages 4/6/9.
- https://pmc.ncbi.nlm.nih.gov/articles/PMC13567284/ : PMC blocked; publisher https://doi.org/10.3390/molecules31173025 accessible. Rg-CuF CCSD(T)/CBS PES and SAPT; benchmark philosophy, not functional implementation.
- https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/DensityFunctionalTheory.html
- https://doi.org/10.1021/ct300715s
- https://doi.org/10.1021/acs.jctc.8b01176 (GFN2-xTB)
- https://doi.org/10.1039/C7CP04913G (GMTKN55)
