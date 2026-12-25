# The reset script skipped the iteration at each reset

**Status:** BUILT, 2026-12-25, drafted with Claude (work item W002). The corrected results are saved beside the old files; no old file is changed.

## Review now

Section 2 (how much the results change), then Q009 under "Open questions".

## 1. In short

- `script_resetILC_InDrift_OutWhiteNoise` left out the whole iteration at every reset. Its error was recorded as 0, and a log plot does not show a 0.
- It now simulates that iteration with the previous input, as its own comment says (Sean's answer to Q003).
- **One saved data file and two saved figures are affected**, all of the "Prev-reset" kind. None of them has been changed.
- The full simulation was run again with the correction. **The study's conclusion does not change:** averaged over all iterations, the true error is 0.00807 (it was 0.00808 without the missing values), against 0.00889 for Init-reset and 0.130 without a reset.

## 2. What changes

![True mean squared error over iterations 100 to 300, old saved data and new data. They differ only at the resets at 129 and 257 and for a few iterations after](../Images/resetFix_fullRunOldAndNew.png)

*Average of 100 runs, drift 0.02, noise 0.0004, the same random numbers in both.*

1. **At the reset** (129, 257, 385, …): the true error is now there. It equals that of the iteration before, because the input is the same.
2. **Just after it:** the script used to learn from the error measured before the reset, which still held the old drift. It now learns from the error measured at the reset, so the error drops faster:

   | Iterations after the reset | New true error, mean of the 255 resets | Old was higher by, mean | Largest |
   |---|---|---|---|
   | 0 | 0.00856 | missing | missing |
   | 1 | 0.00799 | 7.3 % | 10.7 % |
   | 2 | 0.00775 | 3.1 % | 4.5 % |
   | 3 | 0.00765 | 1.3 % | 2.0 % |
   | 4 | 0.00762 | 0.5 % | 0.9 % |
   | 5 | 0.00760 | 0.2 % | 0.4 % |
   | 6 and later | 0.0076 | under 0.1 % | under 0.2 % |

3. **Before the first reset:** nothing changes.

The first reset, closer (a short run, average of 10 runs):

![True mean squared error around the reset at iteration 129, before and after the fix. Before, iteration 129 is missing and the error at 130 to 133 is higher](../Images/resetFix_beforeAfter.png)

## 3. What is affected

| File | Affected? | How it was checked |
|---|---|---|
| `Data/20250218_InDrift0p02_OutWhite0p0004_Reset.mat` | **Yes**: 255 zeros, and the iterations after each reset | read |
| `Figures/ilc_TrueMSE_Reset` (`.fig`, `.eps`) | **Yes**: the "Reset ILC" curve | the `.fig` holds exactly this data |
| `Figures/ilc_TrueMSE_Reset2` (`.fig`, `.eps`) | **Yes**: the "Prev-reset ILC" curve only | the `.fig` holds exactly this data |
| `Data/20250219_…_Reset2.mat` ("Init-reset") | No: no zeros; it was made with the reference input at each reset | read |
| The 13 other data files | No: made by other scripts | see `Data/README_DATA.md` |
| `ilc_TrueMSE_…Var`, `ilc_TrackingMSE_…Var` figures | No | the `.fig` files hold only unaffected data |
| `ilc_avarReset_…` figures | No | their plot script loads only unaffected data; the large `.fig` files were not opened |
| The `ZeroDrift` figures | No: made by scripts without a reset | by their names and contents |

The `.eps` files were not opened; each is taken to match its `.fig`.

If Satya's thesis uses the "Prev-reset" curve, its values just after each reset are slightly too high, and the values at the resets are missing. On the scale of those figures the difference is hard to see.

**The new files, beside the old ones:** `Data/20261225_InDrift0p02_OutWhite0p0004_Reset.mat`, `Figures/ilc_TrueMSE_Reset_20261225` and `Figures/ilc_TrueMSE_Reset2_20261225` (each `.fig` and `.eps`), drawn by the repo's own plot script with the new file's name put in.

## 4. How to repeat the check

After `script_demo_AnalysisOfILC` has run once, `script_test_ILC_scripts` tests the reset in its case 90001. With the old skip put back in a copy of the script, that case fails.

**How the full run was made and checked.** The script itself would take hours, so the run (19 minutes) used MATLAB's `filter` in place of the loop over the samples, which does the same sums.
1. On a short case (300 iterations, 2 runs) it matched the script to about 16 decimals.
2. In the same full run, with the same random numbers, it also simulated the two cases saved in 2025: Init-reset, and Prev-reset with the old skip. Both match their files to about 16 decimals over all 32,768 iterations. So the new file differs from the old one only through the correction.

It is row 1 of `Documents/Claude/long_runs.md`.

## 5. Plan

After Sean's answer to Q009: point the plot script to the new file, or leave everything as it is.

## Tests for the user

(none: the code test of section 4 covers the fix)

## Open questions

- **Q009.** Should `script_plot_InDrift_OutWhiteNoise` load the corrected Prev-reset data from now on?
  - (A) Yes: Claude changes the file name in its two lines; the 2025 data and figures stay in the repo as the record. *Recommended*
  - (B) No: the plot script keeps drawing the 2025 data, as in the thesis work.

## Change log

- 2026-12-24 11:55 PM, Claude: written after the fix, following Sean's answer to Q003 (D005).
- 2026-12-25 12:24 AM, Sean Brennan, Q005 (run the corrected simulation in full, saved under new names?): "Q005 A: run it" (D007). Claude ran it from 12:25 to 12:44 AM, and added its results to sections 1 to 4.
