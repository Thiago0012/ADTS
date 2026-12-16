# Roadmap

1. ADTS-SOLV (R15–R16): implementation delivered; physical qualification open.
2. Adaptive SCF and DFT (R17–R18): main development delivered, full-system qualification open.
3. Integrals and gradients (R19–R20): main development delivered, scaling and full Rota C qualification open.
4. Molecular mathematics (R21–R22): main development delivered in development tests; exact IRC, extensive molecular qualification, electronic continuity and NPAD scaling remain open. See [R21](docs/R21_MATH.md) and [R22](docs/R22_MATH.md).
5. Energy description and functionals: current discussion, audit and test planning; established methods and dispersion before specialized parameterization; independent benchmarks. Initial experimental R23 energy audit exists in this branch; no new production functional or change to the R22 scientific engine is claimed.
6. ADTS-BFE: diverse fronts and shared PES memory; compare against existing methods, certify connections.
7. Scientific integration and documentation.
8. Controlled NPAD benchmark and final distribution.
9. ADTS-APR (Adaptive Potential Reconstruction): deferred research hypothesis; ensemble import, representative candidate selection, local PES reconstruction and adaptive exploration with explicit cost controls. No implementation scheduled during Stage 5.

Planned public v0.27 after stage 5 is separate from internal version numbers. No public release or production certification now.

The R22 source baseline has been restored and checked; see `docs/R22_SOURCE_IMPORT.md`. The R20 LaTeX manual remains a historical edition; the R22 editable source and PDF have been restored in docs/manual/r22. The original edition is preserved; use this roadmap and its addendum for the nine-stage plan.

Stage 5 policy: ADTS independent energy description, with transferability of stationary points, barriers, derivative consistency and cost as criteria. Established functional names must retain published equations; ORCA is a reference, not an implementation target. Initial R23 energy ledger integrated experimentally; D3, range separation, and own parametrization remain pending.

Stage 5 update: 5.3 internal molecular/directional tests expanded, angular and external tests open; 5.4 PBE-D2 integrated, actual D3 qualification pending; 5.5 R25 LR ERI prototype tested, packed Cholesky/Fock/gradient/XC integration pending; 5.6 AE not parameterized, 5.7 NH3 transfer pilot without IRC, 5.8 full qualification open. No BFE/APR implementation or public release.

R27 candidate: 5.3 sampled angular and fixed-grid preflight improved; 5.4 D2 available, D3 blocked; 5.5 bounded native LC Cholesky E/g integrated; 5.6 AE proof of concept, no general parameters; 5.7 NH3 displaced-minimum equivalence pilot; 5.8 internal regressions incl. 33-AO silicate, broader qualification pending. No production/public release.

R27.1 handoff: no new Stage 5 research functionality until chemical/computational qualification of progressively larger reactive systems. Standardize local OPTTS; verification via OPTTS-CONNECT. D3, LC trajectory/large-system domain and AE parameters are explicitly nonqualified. Stage 5 not fully closed; BFE and APR remain future work. See docs/R27_1_STANDARD.md.

R28: strengthen standard input, evidence checks, output and dense solvent efficiency without changing local OPTTS algorithm. Maintain Stage 5 qualification until solvent angular and physical tests, derivative continuity, D3, larger systems and mechanism transfer are supported. Do not activate BFE/APR or declare production qualification.

R29: qualification layer on R28; prioritize solvent/diffuse/reactive systems, controlled integral benchmarks, D3 dependency and LC trajectory qualification. Preserve OPTTS standard; no global search or new functional. Updated manual chapter 11 documents stages 1–9 and outstanding gates. Stage 5 remains open.

R30 release candidate: use explicit qualification gates in docs/R30_RC1.md before stable v0.27. R29/R28 preserved. No new search functionality; D3, LC trajectories, GC2 silicate qualification, two-electron cost, full Rota C, IRC and independent broad validation remain open.

R31.2 first electronic performance intervention: target met on SN2/HF ENGRAD; preserve gain, finish broader regression and characterize remaining electronic bottlenecks before R31.3 solvent work. No BFE/APR development. See docs/R31_2_ERI.md.
