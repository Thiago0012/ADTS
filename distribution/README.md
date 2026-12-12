# Distribution reference — v0.26 R14 Standalone Build 1

The `standalone_reference/` directory preserves selected original launch, installation, self-test and generic Slurm scripts and provenance metadata from the exact offline archive used at NPAD. It is **not** a runnable standalone installation: the private runtime, original full release manifest, third-party binaries and reaction geometries are not published here. The original BUILD_INFO reflects the build-time validation status; subsequent NPAD evidence is in PROJECT_STATUS.md.

The 186 engine Python files were compared byte for byte against the standalone tarball; all matched. Source installation is separate (`engine/instalar.sh` with compatible Python); do not use reference installer as a substitute for the original archive. Public binary distribution requires a separate license/provenance audit.
