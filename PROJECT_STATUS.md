# Project status — restored R22-MATH source baseline

The original R14 baseline remains available, with its NPAD results archived in `benchmarks/npad_rc_partial_2026-12-12.csv`. Its first real RC evaluation required 11,675.46 s; no complete reaction search was demonstrated. The source tree consolidates R15–R22: 280 Python files at R20, 294 at R21 and 309 at R22. The original archives and their SHA-256 manifests were checked, and R21/R22 mathematical and network tests were rerun locally. Historical molecular benchmark results remain archived, not new executions.

| Stage | State | Remaining qualification |
|---|---|---|
| 1. ADTS-SOLV | R15–R16 implemented | Angular errors in silicates, nonpolar/radius calibration, full physical validation. GC1 remains Water default; GC2 is opt-in. |
| 2. SCF and DFT | R17–R18 main development complete | Full diffuse-basis solvated reactive sequences, root tracking/stability, scaling, global gradient quadrature. |
| 3. ERI and gradient | R19–R20 main development complete | Full 233-AO NPAD benchmarks, higher rank and pivots along paths; screening efficiency not demonstrated. |
| 4. Molecular mathematics | R21–R22 source restored; main development complete in development tests | Exact IRC, larger systems, electronic continuity, solvent angular errors and NPAD scaling. |
| 5. Energy models | Current: initial energy audit and R23 scalar reference; R22 source and manual restored | Functional/dispersion development and independent tests. |
| 6–8. BFE, integration, NPAD | Planned | Multiple paths under matched budget, validation and release. |
| 9. ADTS-APR | Deferred research | Candidate selection and adaptive local PES reconstruction from low-cost ensembles; no implementation. |

R20 passes regression in a real 17-atom geometry at HF/STO-3G gas phase (65 AOs); this is not production PBE0/233-AO in water. Isolated kernel speedups are not whole-job speedups. No independent ORCA/PySCF validation has been performed for the cumulative revision. Source publication does not imply readiness for production. See `docs/manual` and `benchmarks/R*/results.json` for scope and numbers.

## R22 evidence archive (14 December 2026)

The source tree in this branch is now R22 (v0.34 internal). The archived R21/R22 molecular documentation and JSONs report development builds v0.33/v0.34, not newly executed molecular tests. R22 preserves 294 earlier Python sources and adds 15 (309 cumulative). NH3 HF/STO-3G OPTTS-CONNECT standalone: 537 E/g evaluations, 60.062701 s including JIT, E=-55.43766531021239 Eh, norm(g)=1.202697314e-6 Eh/bohr, one imaginary mode -1081.376828 cm^-1, four descending branches agreeing in two discretizations. This is nuclear_connectivity, not certified IRC. The Rota C production protocol remains unqualified. See `docs/R21_MATH.md`, `docs/R22_MATH.md` and `benchmarks/R21_MATH/results.json`, `benchmarks/R22_MATH/results.json`.

The user supplied the integrated R21/R22 sources and standalone overlays. Source import and regression checks are documented in `docs/R22_SOURCE_IMPORT.md`. The complete runtime, raw evidence ZIPs and unpublished geometries are not mirrored to this public source snapshot; the original R22 manual and editable LaTeX ZIP have subsequently been supplied and restored; see docs/manual/r22/RESTORATION.md. `main` remains the R14 baseline. No production release is created.

## R23-ENERGY (v0.35 experimental)
Additive energy ledger and separately versioned executable introduced; four gas-phase H2/STO-3G regression cases passed; continuum test interrupted; independent molecular validation pending. Default executable remains R22. See docs/R23_ENERGY_LEDGER.md.

## R24-DISP / R25 research (14 December 2026)
R24 v0.36 experimental: seven STO-3G molecular cases and three additional diffuse/solvated cases pass directional E/g check; three angular tests fail 1e-5 Eh/bohr target. PBE-D2 E/g water/dimer and native CLI validated in tested cases; NH3 HF and transferred PBE-D2 index-1 saddles confirmed (no IRC). D3 backend unavailable, no silent fallback. R25 prototype contracted LR ERIs tested against internal historical reference and FD; no SCF integration. 325 engine Python sources, original 316 preserved. Stage 5 remains open. See docs/R24_DISP.md.

## R27 candidate (14 December 2026)
340 cumulative engine Python sources. R25/R26 LR E/g verified internally on H2/H2O, R27 Si(OH)4 33-AO LC ENGRAD and directional FD pass, NH3 HF OPTTS regression passes. PBE0 angular pilot improved, sampled preflight implemented; LC angular qualification open. NH3 cross-model displaced endpoints correspond (not IRC). AE H2 within-family interpolation only, disabled. D3 and integrated scientific qualification pending. Stage 5 not closed. BFE/APR deferred.

## R27.1-STANDARD (15 December 2026)
Stage 5 operational development scope frozen; qualification open. Four new engine Python files (344 total), all previous 340 preserved. Standard local OPTTS, fixed default DFT grid, clear failures, explicit protocol identity. 19/19 contract checks, native NH3 HF OPTTS and OPTTS-CONNECT (537 E/g, 4/4 branches), PBE-D2 local equivalence, LC water ENGRAD and sampled grid audit, budget failure exit 2. No exact IRC or general performance claim. D3 missing, LC trajectory qualification and AE generalization open. BFE/APR deferred.

## R28-QUAL (15 December 2026)
353 engine Python files; original 344 unchanged. Final qualification suite 9/9 expected outcomes (8 successful tasks + 1 expected budget failure), 31 contract tests, H2 replay 0 new E/g, native H2O GC2 exact dense residual cache numerical equivalence, 17-atom 65-AO HF RC single E/g pre-integration, full-basis 233-AO plan only. Water GC2 directional pass, one rotation fails angular target. LC limited to previous domain. Stage 5 remains in qualification. See docs/R28_QUAL.md.

## R29-AUDIT (15 December 2026)
Stage 5 remains in qualification. Improved angular sampling and independent grid reference, real OH common-pivot directional passes, GC2-974 water sampled passes, H2 grid qualification and isolated LC common-anchor tests. D3 dependency missing; full Rota C, rigorous IRC, external validation and larger-system scaling pending. Manual updated with chapter 11; R22 edition preserved. No BFE/APR implementation.

## R30 / v0.27-rc1 (15 December 2026)
Limited test candidate only. Independent H2 analytic s-integral RHF comparison at four distances and frequency check, native H2/NH3 regressions, stricter gradient/spectrum and budget contracts. DFT requalification interrupted; historical limitations remain explicitly open. Stage 5 remains in qualification. No BFE/APR implementation or stable release.

## R31.2-ERI
Native shared kernel optimization: downward Boys recurrence, reusable private scratch, algebraic zero pruning. SN2 HF E/g performance target met in three repetitions per version; frozen QC NH3 and SN2 pass, fixed-pivot FD and hybrid/open-shell pilot pass. Candidate launcher distinct; R30 branch frozen. Larger-scale trajectories, solvent angular, LC scope, rigorous IRC and Stage 5 qualification still open.
