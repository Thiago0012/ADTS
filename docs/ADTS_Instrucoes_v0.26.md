# ADTS v0.26 — R14 | native output, reaction pathways and HPC preparation

**Research development release.** Independent HF/PBE/PBE0 engine, not a general ORCA input/output implementation. R14 keeps historical R12/R13 source files and adds a native driver, report, resource preflight and gradient blocking policy. Scientific validation of the complete Rota C and actual NPAD execution are still pending. The ADTS continuum is not SMD. A graph route is not automatically an IRC or MEP.

## 1. Install without replacing the previous version

Extract `ADTS_Motor_Integrado_v0.26.zip` under `~/programas_quimica` so that `adts` is inside `ADTS_Motor_Integrado_v0.26/`. Do not copy into the v0.25 installation. Required Python dependencies are in `requirements.txt` (NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1 and threadpoolctl >=3.5,<4). Tested here on Python 3.13.5, Linux x86-64. Check wheel compatibility for the target Python/GLIBC/CPU on your cluster.

To reuse the working v0.25 Python environment, if installed in the usual venv:

```bash
cd ~/programas_quimica/ADTS_Motor_Integrado_v0.26
bash instalar.sh --use-existing "$HOME/programas_quimica/ADTS_Motor_Integrado_v0.25/.venv/bin/python"
./adts --version
./adts doctor
```

If the older environment is elsewhere, inspect the old `.adts-python` file for its actual path or create a new environment using `bash instalar.sh` (requires package access). Offline installation is supported through `bash instalar.sh --offline /path/to/compatible/wheelhouse`; the wheelhouse itself is not bundled and offline installation from a wheelhouse has not been tested here. No sudo needed. The installer does not replace an existing `~/.local/bin/adts` link. Always use the explicit version path. It records the interpreter locally; do not transfer `.adts-python` or a venv from a different host.

## 2. Quick validation on Ubuntu

```bash
ADTS="$HOME/programas_quimica/ADTS_Motor_Integrado_v0.26/adts"
mkdir -p ~/calculos_ADTS/H2_v026
cp ~/programas_quimica/ADTS_Motor_Integrado_v0.26/examples/H2/H2.inp ~/calculos_ADTS/H2_v026/
cd ~/calculos_ADTS/H2_v026
"$ADTS" H2.inp --plan
"$ADTS" H2.inp
```

Use a fresh calculation directory. The previous v0.25 job may continue separately. Do not reuse v0.25 checkpoint files with v0.26: protocol identity includes code, input, coordinates and dependencies.

For Rota C, extract `Rota_C_v026_entrada.zip` in a new calculation location. It contains only `Rota_C.inp`, `RC.xyz`, `PC.xyz` (4 threads, 700 MiB/thread, unchanged chemistry). Run `"$ADTS" Rota_C.inp --plan`, then `"$ADTS" Rota_C.inp`. Full execution is expensive; see HPC recommendation below. To monitor:

```bash
tail -f Rota_C.out
# Structured technical events, including raw SCF_ITERATION tags:
tail -f Rota_C.logs/events.jsonl
```

The new human report uses readable labels instead of raw underscore event names. The technical event stream retains raw names and typed data. The driver writes the report; **never** redirect stdout to `Rota_C.out`. The report flag `--report-level NORMAL|VERBOSE|DEBUG` defaults to NORMAL. VERBOSE retains all phase progress; DEBUG also emits frequent raw disk and sampling events in the .out. All levels write events.jsonl.

## 3. Results and trajectories

Each stem owns its results and logs directories; different stems must not collide. Example:

```
Rota_C.inp / RC.xyz / PC.xyz          input (preserved)
Rota_C.out                           live English scientific report
Rota_C.summary.json                  structured job summary, including exit code
Rota_C.json                          legacy summary retained for compatibility
Rota_C.energies.csv                   electronic and gradient energies (Eh)
Rota_C.trj.xyz                        electronic evaluation geometries, NOT MEP
Rota_C.results/
    endpoints/END_000_RC/initial.xyz, final.xyz, properties.json
        sessions/<session>/optimization.trj.xyz, convergence.csv
    stationary_points/MIN_000/geometry.xyz, properties.json
    stationary_points/TS_000/geometry.xyz, properties.json,
        classification.freq, classification.hess
    mechanisms/PATH_<id>/path.json, profile.csv, stationary_points.xyz
        segments/SEG_000.json        relative references to native branches
    network/network.json, nodes.csv, edges.csv, paths.csv
    candidates/PAIR_..._CAND_.../geometry.xyz, properties.json,
        classification.freq, classification.hess, branch_00.trj.xyz, ...
    sampling/.../sampling.trj.xyz, sampling.csv, trace.trj.xyz, trace.csv
    manifest.json                    checksums for the exported snapshot
Rota_C.logs/events.jsonl              session-aware JSON lines, raw event fields
Rota_C.logs/error.traceback.txt       on error when available
.adts_work/Rota_C/                   protocol, input snapshot, E/g checkpoints
```

Files appear only when the corresponding calculation has produced evidence, with empty network tables possible during initialization. Single-geometry tasks also keep standard `.final.xyz`, `.grad`, `.freq`, `.hess` when applicable. `last_scf`/`last_gradient` record partial results. Optimization trajectories represent outer rechart cycles, not every accepted inner L-BFGS-B step. Electronic trajectories contain displaced/attempted geometries, not physical reaction paths. Coordinates exported as standard XYZ in angstrom; energy Eh and relative electronic energy kcal/mol. `.hess` is the ADTS projected mass-weighted representation, **not** ORCA Hessian format. Mode compatibility with external viewers has not been certified. A route's `stationary_points.xyz` is a discrete sequence, not a continuous trajectory; inspect separate referenced downhill branches and direction metadata in `path.json` and `segments/`. Branches are not globally certified IRC. Ranking is based on electronic bottleneck; not Gibbs free energy, rate, or exhaustive PES coverage. Paths are ranked per pair, with IDs scoped to a network snapshot. The synthetic tests are not physical chemical evidence.

Resume the same job with `"$ADTS" Rota_C.inp --resume`. The report and technical event log append a new session. Previous derived results are archived in `<stem>.logs/previous_results/` before a new result snapshot is produced; root summary/last files may reflect the current session. Only complete per-geometry E/g checkpoints (or standalone converged SP records) are reused, not the middle of a gradient, SCF iteration or optimizer. Replayed optimization and sampling output is session-separated. An interrupted run without final marker has unknown final status. A kill/timeout may leave scratch; do not delete active scratch. This is not a defense against malicious concurrent filesystem changes.

## 4. NPAD: deployment and controlled benchmark

Copy/extract the release in your authorized user directory. Determine Python modules, quota, partition availability and memory using the NPAD account. Do not run heavy work on the login node. Install dependencies in a compatible environment and run `adts doctor` (small JIT/write check; not a full calculation). `ADTS_SCRATCH` can point to an existing authorized writable scratch directory. The driver creates a private temporary directory below it. The default is `.adts_work/<stem>`. Completed checkpoints and scientific outputs stay in the persistent calculation directory. External scratch left by abrupt termination may require manual cleanup after checking the job is no longer active.

`ADTS_v026_NPAD.zip` contains `Rota_C_32/` (three input files and Slurm template) and `benchmark/` (same RC ENGRAD at 4, 8, 16, 32 threads with fixed 96000 MiB budget). It is a prepared template, not a confirmed NPAD configuration. `nprocs 32` plus `%maxcore 3000` requests 96000 MiB = 93.75 GiB internally. Slurm example requests 112G, one node and one multithreaded task, 32 CPUs/task, partition intel-128, walltime 2 days. Review all values with actual site policy and allocation. No MPI. Do not request 32 independent tasks.

Prefer one standalone ENGRAD benchmark before the full search. For example from `benchmark/t32/`, submit `sbatch --cpus-per-task=32 ../benchmark.slurm` after verifying availability. For the full search in `Rota_C_32/`, submit `sbatch Rota_C.slurm`. Use a new directory for each case. Set `ADTS_HOME` if the software was installed elsewhere. To use authorized external scratch, set `ADTS_SCRATCH` before `sbatch`; the path must be available on the compute node. `adts doctor` and `--plan` run in the allocated job before the calculation. The actual cluster environment has not been accessed or validated.

R14 adapts gradient tile/chunk to `min(block,max(16,2*threads))`, shrinking when the estimated work arrays exceed available budget. For block=128 it uses 16 at 4 threads, up to 64 at 32 threads. This removes the previous hard cap of 16 pivots for the two-electron loop, but no 32-thread speedup has been measured. Cholesky factors, adjoint and solvent data are still disk-backed; RAM caching, screening, electronic initial-guess reuse and Fock optimization remain future profiling work. No numerical tolerances or model are silently loosened. The effective memory limit is additionally constrained by available memory; this is a planning guard, not a hard RSS guarantee.

## 5. Validation evidence

See `R14_validation/`, especially the final test logs, `results.json`, synthetic network example and source integrity. Historical R13 tests remain in `R12/validation_r13/`. The 17-atom Rota C log from the user's actual v0.25 run shows the first complete energy+gradient in 11164.70 s. This establishes an execution benchmark, not an optimized endpoint nor a full reaction mechanism. A complete independent comparison to ORCA at an equivalent model and the complete Rota C reaction network remain necessary. No claim of universal 100% stability.
