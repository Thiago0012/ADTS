# Revision map

| Internal version | Revision | Main modules | Evidence |
|---|---|---|---|
| 0.27 | R15-SOLV | solvent_r15, solv_kernel_r15 | [report](R15_SOLV.md), [results](../benchmarks/R15_SOLV/results.json) |
| 0.28 | R16-SOLV | cavity_r16, surface_r16, nonpolar_r16 | [report](R16_SOLV.md), [results](../benchmarks/R16_SOLV/results.json), [qualification](R16_SOLV_qualification.md) |
| 0.29 | R17-SCF | scf_control_r17, grid_r17, grid_kernel_r17 | [report](R17_SCF.md), [results](../benchmarks/R17_SCF/results.json) |
| 0.30 | R18-SCF | orbital_r18, transport_r18, memory_r18, grid_r18 | [report](R18_SCF.md), [results](../benchmarks/R18_SCF/results.json) |
| 0.31 | R19-ERI | eri_kernel_r19, packed_eri_r19, gradient_r19 | [report](R19_ERI.md), [results](../benchmarks/R19_ERI/results.json) |
| 0.32 | R20-ERI | eri_control_r20, adjoint_r20, pivots_r20, gradient_r20 | [report](R20_ERI.md), [results](../benchmarks/R20_ERI/results.json) |

Original numerical source files are preserved. Revision documents identify which data are synthetic, frozen-density, integrated, or pending. Historical tests requiring private structures or NPZ seeds are included as source only, not promised to run without authorized inputs. `benchmarks/input_templates` contains generic inputs, not evidence of NPAD execution. `SOURCE_SHA256SUMS` describes the consolidated public tree, not the original private source archive.
