# Long runs: AnalysisOfILC

One row per run over 5 minutes. Read this before starting any run: a run whose code, settings and inputs have not changed since its row is not repeated. Draw plots from the saved numbers.

| # | What | Code (commit) | Settings and random seed | Estimate | Start and end (ET) | Results | What they showed |
|---|---|---|---|---|---|---|---|
| 1 | Reset ILC, three behaviors at a reset (previous input, reference input, skipped as before the fix) | `scratch\claudeRun_w002_fullReset.m`, the same sums as `script_resetILC_InDrift_OutWhiteNoise` at 5f6286b, with `filter()` for the sample loop | 100 runs of 32768 iterations, drift 0.02, noise 0.0004, reset every 128, `rng('default')` | 45 min or less | 2026-12-25 00:25 to 00:43 (19 min) | `scratch\w002_fullReset_results.mat`; the first case also in `Data/20261225_InDrift0p02_OutWhite0p0004_Reset.mat` | The second and third cases match the two files of 2025 to about 16 decimals. The first, corrected, has no zeros; see `Documentation_AnalysisOfILC_resetFix.md`. |

`scratch` is `C:\Users\snb10\Desktop\Claude\Project_AnalysisOfILC\scratch`, on the computer PROTOWERPLUS, outside the repo.
