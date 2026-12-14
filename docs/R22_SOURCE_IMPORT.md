# R21/R22 source restoration — 14 December 2026

## Scope
Original user-supplied integrated R21/v0.33 and R22/v0.34 archives, two cumulative standalone overlays, R21 NH3 evidence ZIP, R21 raw output files, input, documentation and results. This is source restoration, not a new scientific revision or public release. The previous documentation-only branch and main/R14 remain unchanged.

## Integrity
All five ZIPs pass CRC. Integrated manifest checks: R21 1855/1855, R22 1883/1883; standalone overlay: R21 237/237, R22 258/258; NH3 R21 evidence manifest: 73/73. No mismatches. 280 Python sources in R20 remain byte-identical in R21; all 294 R21 Python sources remain byte-identical in R22. The recorded R20 GitHub source manifest matches all 280 corresponding entries in the restored R22 inventory. All 29 newly added Python files and the selected supporting artifacts were imported as exact Git blobs; new source manifest is engine/PYTHON_R22_SHA256SUMS (309 Python files). SOURCE_SHA256SUMS at repository root is the historical R20 publication manifest, not a checksum of the updated entire repository.

## Local regression
Using NumPy 2.3.5, SciPy 1.17.0 and Numba 0.65.1, both launchers reported the expected revision, and mathtest/networktest returned exit status 0 for R21 and R22. This was run against the extracted original source, not a freshly cloned repository; no new molecular SCF calculation or NPAD benchmark. Tests demonstrate development-level numerical and network behavior, not exact IRC or physical qualification.

```sh
cd engine
sha256sum -c PYTHON_R22_SHA256SUMS
./adts-r20 --version
./adts-r21 --version
./adts --version
./adts mathtest
./adts networktest
```

See benchmarks/R22_MATH/source_import_audit.json for SHA-256 and sizes of all 10 original uploads, and benchmarks/R21_MATH/NH3_evidence_manifest.json for the R21 result manifest. Selected reimport test logs are archived; the full large R21 mathtest log, original ZIPs, raw logs, and standalone runtimes are not mirrored to the public source tree. Keep original private artifacts. Reference files under distribution/R21_reference and distribution/R22_reference are extracted from the original overlays; applying them requires the complete original overlay and R14 distribution. No attempt to reconstruct a standalone runtime from an incomplete archive.

## Stage 5 continuity
R22 run_r22.py uses input_r21.py, oracle_r21.py and gradient_r20.py; oracle_r21.py delegates to engine_r20.py and gradient_r20.py. The integrated R22 driver still restricts packed execution to HF/PBE/PBE0 and rejects dispersion_s6. The prior energy audit remains applicable; R23 experimental scalar long-range Boys reference is not yet integrated into SCF. The next task is energy ledger and independent numerical regression, followed by dispersion and range-separated integrals. BFE and APR remain deferred. The original R22 LaTeX ZIP and PDF were not among the new uploads, so the historical manual remains unchanged.
