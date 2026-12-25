# README_DATA.md
Last update: 2026-12-25, drafted with Claude

IVSG template: README_DATA v1.0 (2026-11-29)

## Description

These are the saved results of the iterative learning control (ILC) simulations by Satya Prasad, February 2025. The simulations take hours or a lot of memory, so the plot scripts load these files instead. Each file holds one structure, `data`.

**File names:** `<date>_InDrift<random walk coefficient>_OutWhite<noise power spectral density>`, with `p` for the decimal point. `InDrift0p02_OutWhite0p0004` means a random walk coefficient of 0.02 unit/sqrt(s) and a power spectral density of 0.0004 unit^2 s.

All files use the pseudo-random on/off reference (`flag_input = 2`) and the learning gain `gamma = 0.5`.

## Which script makes which file

| Files | Script in `Functions/` | Settings to change | Loaded by |
|---|---|---|---|
| `20250209_InDrift…_OutWhite….mat` (7 files) | `script_classicalILC_InDrift_OutWhiteNoise_MSE` | `random_walk_coefficient`, `power_spectral_density` | both plot scripts |
| `20250210_…_AVAR.mat` (6 files) | `script_classicalILC_InDrift_OutWhiteNoise_AVAR` | the same two | `script_plot_InDrift_OutWhiteNoise_AVAR` |
| `20250218_…_Reset.mat` ("Prev-reset") | `script_resetILC_InDrift_OutWhiteNoise`, **as it was before the fix of 2026-12-24** | `flag_reset_input = 1` | `script_plot_InDrift_OutWhiteNoise` |
| `20261225_…_Reset.mat` ("Prev-reset", corrected) | `script_resetILC_InDrift_OutWhiteNoise`, in a faster form (below) | `flag_reset_input = 1` | the demo `script_demo_AnalysisOfILC_resetLearning` |
| `20250219_…_Reset2.mat` ("Init-reset") | `script_resetILC_InDrift_OutWhiteNoise` | `flag_reset_input = 2` | `script_plot_InDrift_OutWhiteNoise` |

To make a file again, set `flag_save_data = 1` and a new `file_name` in the script. An existing file is never overwritten.

**Known issue:** `20250218_InDrift0p02_OutWhite0p0004_Reset.mat` holds 0 at the 255 iterations where the learning was reset (129, 257, 385, …). Those are missing values, not zero error. Use `20261225_InDrift0p02_OutWhite0p0004_Reset.mat` instead. See `Documents/Documentation_AnalysisOfILC_resetFix.md`.

## What is in the files

| Field | Size | Meaning |
|---|---|---|
| `number_of_iterations` | 1 | 32768 (MSE and reset files) |
| `true_error_mse` | 32768 x 1 | mean squared error without the noise and the drift |
| `tracking_error_mse` | 32768 x 1 | mean squared error as the controller sees it |
| `list_of_correlation_intervals` | 15 x 1 | 1, 2, 4 … 16384 iterations (AVAR files) |
| `length_of_iteration` | 1 | 7854 time samples (AVAR files) |
| `vec_tracking_avar` | 15 x 7854 | Allan variance of the tracking error, one column per time sample |
| `vec_true_avar` | 15 x 7854 | the same for the true error |

## How the table was checked (2026-12-24 and 2026-12-25)

- **AVAR files:** the tracking values at 12 of the 7854 time samples were computed again for all 6 files. They agree to about 13 digits.
- **MSE files (7):** all seven were computed again in full on 2026-12-25, with the labelled settings, 100 runs and 32768 iterations. They match to about 14 digits. That run used MATLAB's `filter` in place of the script's loop over the samples, and got the six files with drift from one simulation as weighted sums (the simulation is linear). On a short case it agrees with the script to about 14 digits. The log is `Documents/Claude/long_runs.md`.
- **Reset files:** both files of 2025 were computed again in full on 2026-12-25 (100 runs of 32768 iterations), and match to about 16 decimals. The same run made the corrected file, so the three differ only in what happens at a reset. That run used MATLAB's `filter` in place of the script's loop over the samples; on a short case the two agree to about 16 decimals.
