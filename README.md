# ADTS — Adaptive Transition State Search

Research development snapshot of the independent electronic structure and reaction pathway engine, v0.26 (R14), 12 December 2026. This repository staging package is for scientific code review, not a certified binary release.

## Start here
- [Project status](PROJECT_STATUS.md) — evidence, limitations and next steps.
- [Architecture](docs/ADTS_R14_Especificacao_Arquitetura.md) and [R14 report](docs/ADTS_RELATORIO_R14_v0.26.md).
- [BFE hypothesis](research/ADTS_BFE.md) — proposal, not implemented.
- [Independent review instructions](ai_reviews/REVIEW_REQUEST.md).
- [Benchmark](benchmarks/README.md).

`engine/` preserves the original source layout (including legacy modules required by imports). This is a selected source snapshot: not every historical fixture, external research geometry or raw output is included. Some historical tests require those omitted data. The standalone runtime used at NPAD is not included. See [distribution reference](distribution/README.md) for the original launch/installation/self-test and generic Slurm scripts, build metadata and provenance. `engine/adts --version` needs a compatible Python environment; see `engine/requirements.txt`. Do not overwrite the existing NPAD installation with this source snapshot.

Publication note: visibility is not a software license. No new license is granted by this package. Before redistribution, establish ownership, permissions and licensing for original work and third-party material. The standalone binary requires a separate license/provenance audit.
