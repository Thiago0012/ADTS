# ADTS — Adaptive Transition State Search

**R22-MATH v0.34 internal — restored source baseline (14 December 2026).** Stages 1–4: native solvation, SCF/DFT quadrature, electron repulsion integrals and analytical gradients, molecular mathematical engine. Not a production-qualified release or a completed BFE implementation.

## R22 continuity
- [R21 molecular mathematics](docs/R21_MATH.md) · [R22 molecular mathematics](docs/R22_MATH.md)
- [R21 evidence](benchmarks/R21_MATH/results.json) · [R22 evidence](benchmarks/R22_MATH/results.json)
- [Updated roadmap (nine stages)](ROADMAP.md) · [LaTeX roadmap addendum](docs/manual/roadmap-r22-addendum.tex)

The original R21/R22 executable Python sources have been restored from the researcher’s integrated archives. All 29 added Python files, the R20/R21 launchers, six molecular input examples and recorded benchmark results were imported byte-for-byte. See [source import audit](docs/R22_SOURCE_IMPORT.md) and [Python SHA-256 manifest](engine/PYTHON_R22_SHA256SUMS). The original R22 manual PDF, editable LaTeX ZIP and extracted sources are restored and verified in [docs/manual/r22](docs/manual/r22/RESTORATION.md). The R20 edition remains preserved. This is the active Stage 5 development branch, now based on the restored R22 engine and manual. Earlier R23 experimental research is preserved unchanged; see [R23 energy audit](docs/R23_ENERGY_AUDIT.md) and [handoff note](docs/R23_HANDOFF.md). BFE and APR remain planned research.

## Start here
- [R22 scientific manual (PDF, Portuguese)](docs/manual/r22/ADTS_Manual_Cientifico_Vol_I_R22.pdf) · [editable LaTeX ZIP](docs/manual/r22/ADTS_Manual_Cientifico_LaTeX_R22.zip) · [main.tex](docs/manual/r22/main.tex) · [compilation instructions](docs/manual/r22/README.md) · [R20 historical edition](docs/manual/ADTS_Manual_Cientifico_Vol_I_R20.pdf)
- [Project status](PROJECT_STATUS.md) · [Roadmap](ROADMAP.md) · [Revision index](docs/REVISIONS_R15_R20.md)
- [Stage 1: GC1](docs/R15_SOLV.md), [GC2](docs/R16_SOLV.md), [qualification](docs/R16_SOLV_qualification.md)
- [Stage 2: SCF](docs/R17_SCF.md), [second order / stability / quadrature](docs/R18_SCF.md)
- [Stage 3: ERIs](docs/R19_ERI.md), [derivative control](docs/R20_ERI.md)
- [BFE research hypothesis](research/ADTS_BFE.md) · [Benchmarks](benchmarks/README.md)

`engine/` contains the preserved historical source and cumulative R22 native engine. From `engine/`, install the requirements in a compatible Python environment and run `./adts --version`, `./adts mathtest`, `./adts networktest`, `./adts eritest`, or `./adts input.inp --plan`. Historical executables: `./adts-r20`, `./adts-r21`. See the manual for input profiles and standalone instructions. This public source snapshot intentionally excludes private reaction geometries, wavefunctions, full runtime binaries and some historical fixtures; selected tests need authorized private data. The original standalone R14 and cumulative overlays are separate distribution artifacts, not provided by this source-only repository; reference installers and patch manifests for R21/R22 are indexed in the import audit. `main` remains the R14 baseline until an explicit integration decision.

Versions 0.27–0.34 identify internal development packages. The proposed public v0.27 after stage 5 is a separate future release designation. No release tag is created here.

Publication note: public visibility is not a license. No new license is granted. Review ownership, permissions and third-party licensing before redistribution of binaries or third-party assets.

## R23 experimental energy ledger
Run `cd engine && ./adts-r23 input.inp` to test the additive energy ledger. R22 remains the default `./adts`; no previous Python source was modified. See [R23 ledger](docs/R23_ENERGY_LEDGER.md) and [regression results](benchmarks/R23_ENERGY/ledger_results.json). Four gas-phase H2 cases passed internal regression; continuum test interrupted, external qualification pending. This is not a new functional or public release.

## R24-DISP v0.36 experimental
Native R23 energy plus geometry-only PBE-D2; D3(0)/D3(BJ) optional adapters **untested**, fail explicitly without dependency. `cd engine && ./adts-r24 examples/R24_DISP/water_d2.inp`. R22 remains default. See [development and tests](docs/R24_DISP.md), [molecular results](benchmarks/R24_DISP/qualification.json), [angular failures](benchmarks/R24_DISP/extended_results.json), [TS transfer](benchmarks/R24_DISP/transfer_results.json). R25 long-range integrals prototype is research-only, not integrated. No production qualification or standalone release.

## R27-ENERGY v0.39 experimental candidate
`cd engine && ./adts-r27 --version`. R25 direct and R26 Cholesky LR exchange, R27 sampled grid preflight (`qualify`), native LC ENGRAD in restricted gas-phase singlets up to 40 AOs, NH3 saddle regression, displaced-minimum equivalence and H2 delta-learning pilot. See [R27 development](docs/R27_ENERGY.md) and [benchmarks](benchmarks/R27_ENERGY). R22 remains default. D3 dependency unavailable; LC solvent, diffuse/large-system qualification and transferable AE not ready. No public release.

## Current branch — R27.1-STANDARD (0.39.1 internal)
The standard executable on this branch is `engine/adts`; R22 is preserved as `engine/adts-r22` and the R27 experimental driver remains `engine/adts-r27`. One local OPTTS algorithm; OPTTS-CONNECT adds downhill branch verification, not another optimizer. See [standard contract and qualification handoff](docs/R27_1_STANDARD.md) and [recorded results](benchmarks/R27_1_STANDARD/results.json). Experimental LC is SP/ENGRAD/PLAN only; D3 unavailable in tested runtime; AE not activated. No public release or production claim.

## Current branch — R28-QUAL (0.40 internal)
Standard `engine/adts`, fixed local OPTTS; preflight input/resource checks, validated energy/gradient checkpoints, explicit failure states, per-job output directory and archived replay exports. Exact dense solvent residual matrix cache under memory guard; CG unchanged. See [qualification report](docs/R28_QUAL.md) and [recorded results](benchmarks/R28_QUAL/results.json). 31/31 contract checks, eight final native small-molecule jobs complete plus intentional budget failure; 17-atom silicate RC ENGRAD in gas-phase HF/STO-3G before solvent-cache integration. GC2 angular qualification, D3 dependency, LC trajectories, AE generalization and full Rota C remain open. No public release.

## R29-AUDIT — qualification layer over R28/0.40
`engine/adts audit` provides directional fixed-pivot and sampled angular checks; `qualify` now compares candidates to a finer independent grid and requires two rotations. OH open-shell diffuse-basis FD completed using orbital transport; GC2-974 passed two water rotations; GC2-590 failed both. LC fixed-anchor prototype tested on H2, not integrated in standard calculations. D3 unavailable. See [R29 report](docs/R29_AUDIT.md), [results](benchmarks/R29_AUDIT), [updated manual](docs/manual/r29/ADTS_Manual_Cientifico_R29.pdf), and [LaTeX source](docs/manual/r29/ADTS_Manual_LaTeX_R29.zip). R28 engine remains default; no production release.

## v0.27-rc1 / R30 (internal 0.41)
Restricted test candidate, NOT a stable release. `engine/adts` retains standard local OPTTS and R28 energy equations, with R30 evidence contracts and bounded incremental audit/qualify. See [release notes and unresolved gates](docs/R30_RC1.md), [test inputs](engine/examples/R30_RC1), [benchmarks](benchmarks/R30_RC1). Independent H2 RHF reference, H2 OPT/replay, NH3 OPTTS and three expected budget failures recorded; 16 synthetic contracts and mathematical/network tests passed. Current DFT battery interrupted in water XC, LC/GC2 not started. D3 unavailable; larger reactive systems, IRC and external validation pending. R29 launcher retained. No stable/public release tag.

## R31.1 — ADTS-QC
Permanent qualification infrastructure over frozen R30, no scientific-engine changes. See [QC protocol](qc/README.md), [case catalog](qc/catalog.json), and [agent instructions](AGENTS.md). Archived SN2 vacuum comparisons pass and solvent angular checks fail as before; new molecular smoke interrupted externally. Stage 5 remains open; no stable release.

## R31.2-ERI — experimental performance candidate
`engine/adts-r312` selects the optimized native Coulomb ERI kernel, while `engine/adts` retains the R30 path. No input or local OPTTS change. Native SN2 HF/80-AO median E/g 69.35 -> 46.21 s (33.4% reduction, three repetitions each); max gradient difference 6.82e-9 Eh/bohr. Final QC selected NH3 OPTTS and SN2 ENGRAD passed, including frozen PySCF comparison. See [technical report](docs/R31_2_ERI.md), [candidate usage](README_R312.md), and [evidence](benchmarks/R31_2_ERI). No stable release; LC and solvent unchanged.
