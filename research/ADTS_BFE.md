# Bidirectional Front Exploration (BFE) — research hypothesis

Grow populations of fronts from RC and PC. Advance along a unit exploration tangent t and relax transverse to it: dq = alpha*t - beta*(I - t*t^T)*grad V. Match using aligned RMSD, atom mapping, internal coordinates, connectivity, energetic and gradient consistency; a match is only a candidate, not a saddle. Refine to grad V ~ 0 with exactly one negative internal Hessian eigenvalue and verify both descending connections. Branch into neighboring basins and learn local PES approximations using accumulated energies/gradients, trust regions and uncertainty; never label interpolated data as quantum results.

Minimax path ranking: B(path) = max V(path) - V(RC). This is an electronic barrier, not a kinetic dominance proof. Sublevel-set connectivity motivates basin expansion; a complete grid in 45 internal dimensions is intractable. Avoid novelty claims: compare with GSM/FSM, NEB, GRRM/AFIR, disconnectivity graphs and surrogate-assisted methods.

Proposed validation: Muller-Brown, Himmelblau and analytic multi-route landscapes; count distinct verified saddles and mechanisms, false positives, missed known paths, evaluations and uncertainty. Then use small quantum benchmarks, and only then the real system. Keep experimental BFE separate from R14.
