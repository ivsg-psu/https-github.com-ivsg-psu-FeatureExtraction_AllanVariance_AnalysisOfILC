# Long runs: AnalysisOfILC

One row per run over 5 minutes. Read this before starting any run: a run whose code, settings and inputs have not changed since its row is not repeated. Draw plots from the saved numbers.

| # | What | Code (commit) | Settings and random seed | Estimate | Start and end (ET) | Results | What they showed |
|---|---|---|---|---|---|---|---|
| 1 | Reset ILC, three behaviors at a reset (previous input, reference input, skipped as before the fix) | `scratch\claudeRun_w002_fullReset.m`, the same sums as `script_resetILC_InDrift_OutWhiteNoise` at 5f6286b, with `filter()` for the sample loop | 100 runs of 32768 iterations, drift 0.02, noise 0.0004, reset every 128, `rng('default')` | 45 min or less | 2026-12-25 00:25 to 00:43 (19 min) | `scratch\w002_fullReset_results.mat`; the first case also in `Data/20261225_InDrift0p02_OutWhite0p0004_Reset.mat` | The second and third cases match the two files of 2025 to about 16 decimals. The first, corrected, has no zeros; see `Documentation_AnalysisOfILC_resetFix.md`. |
| 2 | The seven error (MSE) files of 2025-02-09, in one pass | `scratch\claudeRun_w009_driftFiles.m`, the same sums as `script_classicalILC_InDrift_OutWhiteNoise_MSE` at 5f6286b; the six files with drift are weighted sums of one simulation | 100 runs of 32768 iterations, `rng('default')` | 1 to 2.5 hours, from the short version (300 iterations, 2 runs), which matches the script to about 14 digits | 2026-12-25 01:10 to 01:51 (41 min) | `scratch\w009_driftFiles_results.mat`; partial results every 10 runs in `w009_partial.mat` | All seven files are reproduced: the largest relative difference is 9e-15, over all 32768 iterations and both errors. This also confirms 100 runs and the labelled settings. |

`scratch` is `C:\Users\snb10\Desktop\Claude\Project_AnalysisOfILC\scratch`, on the computer PROTOWERPLUS, outside the repo.
