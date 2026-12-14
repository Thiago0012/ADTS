# ADTS — Adaptive Transition State Search

**R20 executable source / R21–R22 documentation archive (14 December 2026).** Stages 1–3: native solvation, SCF/DFT quadrature, electron repulsion integrals and analytical gradients. Not a production-qualified release or a completed BFE implementation.

## R22 continuity
- [R21 molecular mathematics](docs/R21_MATH.md) · [R22 molecular mathematics](docs/R22_MATH.md)
- [R21 evidence](benchmarks/R21_MATH/results.json) · [R22 evidence](benchmarks/R22_MATH/results.json)
- [Updated roadmap (nine stages)](ROADMAP.md) · [LaTeX roadmap addendum](docs/manual/roadmap-r22-addendum.tex)

This branch contains original R21/R22 text reports and recorded numerical results, but not the R21/R22 executable source or editable R22 manual ZIP. Do not run the R20 executable expecting R22 tasks. The existing R20 manual is preserved unchanged. Stage 5 is open for discussion and audit; BFE and APR remain planned research.

## Start here
- [Scientific reference manual (PDF, Portuguese)](docs/manual/ADTS_Manual_Cientifico_Vol_I_R20.pdf) · [editable LaTeX](docs/manual/main.tex) · [compilation instructions](docs/manual/README.md)
- [Project status](PROJECT_STATUS.md) · [Roadmap](ROADMAP.md) · [Revision index](docs/REVISIONS_R15_R20.md)
- [Stage 1: GC1](docs/R15_SOLV.md), [GC2](docs/R16_SOLV.md), [qualification](docs/R16_SOLV_qualification.md)
- [Stage 2: SCF](docs/R17_SCF.md), [second order / stability / quadrature](docs/R18_SCF.md)
- [Stage 3: ERIs](docs/R19_ERI.md), [derivative control](docs/R20_ERI.md)
- [BFE research hypothesis](research/ADTS_BFE.md) · [Benchmarks](benchmarks/README.md)

`engine/` contains the preserved historical source and cumulative R20 native engine. From `engine/`, install the requirements in a compatible Python environment and run `./adts --version`, `./adts eritest`, or `./adts input.inp --plan`. See the manual for input profiles and standalone instructions. This public source snapshot intentionally excludes private reaction geometries, wavefunctions, full runtime binaries and some historical fixtures; selected tests need authorized private data. The original standalone R14 and cumulative R20 overlay are separate distribution artifacts, not provided by this source-only repository. `main` remains the R14 baseline until an explicit integration decision.

Versions 0.27–0.32 identify internal development packages. The proposed public v0.27 after stage 5 is a separate future release designation. No release tag is created here.

Publication note: public visibility is not a license. No new license is granted. Review ownership, permissions and third-party licensing before redistribution of binaries or third-party assets.
