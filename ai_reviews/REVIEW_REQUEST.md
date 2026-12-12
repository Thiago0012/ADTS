# Independent audit request for Claude / other reviewers

Read README, PROJECT_STATUS, R14 report, architecture and BFE hypothesis. Inspect R12/run_r14.py, oracle_r14.py, engine_r12.py, gradient_r12.py, gradient_r14.py, adjoint_r12.py, packed_eri_r12.py, solvent_r12.py, optimize_r12.py, report_r14.py and inherited modules.

1. Audit mathematical consistency of electronic energy and analytic gradient; identify evidence, assumptions, and falsifiable tests.
2. Profile or design controlled benchmarks for SCF/Fock, XC, Cholesky, adjoint, solvent; distinguish threading, memory and algorithmic limitations.
3. Assess BFE against prior art, define matching/branching, uncertainty and stopping criteria, and propose analytic tests.
4. Review output schemas, checkpointing, and failure reporting. Do not silently alter tolerances or substitute external engines.
5. Return severity-ranked findings with file/function evidence, tests and proposed patches. Use a separate branch and PR; do not claim unexecuted tests passed.
