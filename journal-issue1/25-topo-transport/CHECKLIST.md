# Reporting checklist: ADEMP (simulation) and honest fit

Prepared 9 December 2026 by an AI agent (Claude). Not independently reviewed.

No published guideline fits the whole article. ADEMP (Morris, White, Crowther, Stat Med 2019, doi:10.1002/sim.8086) covers the simulation. The real-data part and the software validation have no applicable checklist (TRIPOD, STARD and PRISMA do not apply and were not used).

| ADEMP item | Where | Met? |
|---|---|---|
| Aims | Introduction (Aim) | Yes |
| Data-generating mechanisms: scenarios, parameters, seeds | Methods, Simulation; `code/03_simulate.py` (`CELLS`, `tau`, `draw_cloud`, `draw_targets`; SeedSequence([cell, rep])) | Yes |
| Factors varied | disc, annulus rho 0.3/0.5/0.7, two clusters; k 20/40; effect surface linear/curved | Yes (full factorial except gamma, which shares clouds) |
| Estimands | tau(x*) at a single modifier profile | Yes |
| Methods compared | M0 none, M1 hull, M2 hull or distance (no topology), M3 package certificate, M4 GAP label | Yes |
| Performance measures | proportion flagged (sensitivity, 1-specificity), bias, RMSE, coverage, secondary label | Yes |
| Monte Carlo SE | `results/sim_detection.csv` (SE from replicate-level means); not reported for bias/RMSE/coverage | Partly |
| Number of replicates and justification | 500 per cell, fixed in the plan; not derived from a precision target | Partly |
| Failures and non-convergence | REML non-convergence not tallied (field `tau2` saved only) | No |
| Pre-specification | time-stamped plan, two amendments, before any result (AI-authored) | Yes (not an external registration) |
| Expectations stated beforehand | PLAN.txt E1-E5; results agree with E1, E3, E4, E5; E2 (certificate equals hull) was wrong because of the distance rule | Yes |
| Code and data available | `code/`, `results/sim/` | Yes |
| Software and versions | Python 3.13; ripser 0.6.15, persim 0.4.3; R 4.6.0, metafor 5.0-1, metadat 1.6.0 | Partly (numpy/scipy/pandas versions not recorded) |
| Real data: sources, licence, eligibility rule | Methods, Real-data evaluation | Yes (rule refined once, disclosed) |
| External validation or replication | none | No |
| GUDHI parity | blocked by Windows Application Control; ripser parity instead | No |
