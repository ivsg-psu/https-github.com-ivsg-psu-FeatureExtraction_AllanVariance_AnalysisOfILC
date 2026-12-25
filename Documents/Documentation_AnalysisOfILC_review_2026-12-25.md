# Review page: the night of 2026-12-25

**Status:** for Sean Brennan's review, drafted with Claude. Branch `claude/2026-12-25-reset-rerun`, not merged.

## Review now

1. Section 1: the corrected reset results (then Q009).
2. Section 3: watch the three draft demos (T001).
3. `README.md`: is the purpose right, and is anything missing?
4. Q010: `CLAUDE.md`.

## 1. The corrected reset results

The reset script used to skip the iteration at each reset. It is corrected, and the full simulation was run once with it. **The study's conclusion does not change:** going on from the last input (Prev-reset) is still best.

| Case, drift 0.02 | True error, averaged over all iterations |
|---|---|
| No reset | 0.130 |
| Init-reset (start again) | 0.00889 |
| Prev-reset, 2025 file, without its missing values | 0.00808 |
| Prev-reset, corrected | 0.00807 |

![True mean squared error over iterations 100 to 300, old saved data and new data. They differ only at the resets and for a few iterations after](../Images/resetFix_fullRunOldAndNew.png)

The new data and figures are beside the old files. Details: [Documentation_AnalysisOfILC_resetFix.md](Documentation_AnalysisOfILC_resetFix.md).

## 2. The saved results of 2025, computed again

| Files | How checked | Result |
|---|---|---|
| 7 error (MSE) files | one full rerun, 41 minutes | all match, to about 14 digits |
| 2 reset files | one full rerun, 19 minutes | both match, to about 16 decimals |
| 6 Allan variance files | the tracking values at 12 of the 7854 time samples | all match, to about 13 digits |
| 6 `.fig` files with error curves from `Data/` | their lines against the data files | each curve is exactly its data file |

Not checked: the true-error values in the Allan variance files; the two large `ilc_avarReset` `.fig` files; all `.eps` files; and the four `ZeroDrift` figures, whose data are not saved.

## 3. The draft demos

Run `script_demo_AnalysisOfILC` from the repo root, and click each demo. Claude has seen a picture of every panel, but nobody has watched them on screen.

**Demo 1, learn a task by repeating it.** With a learning gain of 1.50, one of the four gains in the study's scripts, the error grows after the second try.

![The mean squared error at each try, for four learning gains](../Images/DemoExplanation_learnFromError_lastPanel.png)

**Demo 2, noise, drift, and how long to keep learning.** For a drift of 0.02 the Allan variance is lowest at 32 iterations, while the study resets every 128. The code does not say why; Satya's thesis may.

![The Allan variance for three drift sizes, with the lowest point of each marked](../Images/DemoExplanation_whenToReset_lastPanel.png)

**Demo 3, two ways to reset, and what each one costs.**

![The average true mean squared error without a reset, and with each way to reset](../Images/DemoExplanation_resetLearning_lastPanel.png)

## 4. The repo itself

- It follows the IVSG template v1.10: demo script with a menu, installer, `dependencies.json`. The seven study scripts were not rewritten.
- The Allan variance functions come from AllanVarianceClassLibrary (release AVAR_2026_12_25b). The four old copies are in `Archive/`, off the path.
- `script_demo_AnalysisOfILC` must now run once per MATLAB session, before the study scripts.

## 5. Plan

After Sean's answers: the plot script (Q009), `CLAUDE.md` (Q010), and changes to the demos and the README. Then the merge.

## Tests for the user

- **T001.** Watch the three demos. Setup:
  ```matlab
  close all; clear functions; clc
  script_demo_AnalysisOfILC
  ```
  Judge: is the pace right, is each panel's text clear to a student, and is anything ugly or crowded?

## Open questions

- **Q009.** Should `script_plot_InDrift_OutWhiteNoise` load the corrected Prev-reset data from now on?
  - (A) Yes: Claude changes the file name in its two lines; the 2025 data and figures stay in the repo as the record. *Recommended*
  - (B) No: the plot script keeps drawing the 2025 data, as in the thesis work.

- **Q010.** May Claude update the lines of `CLAUDE.md` that the night's work made out of date? The new text is in `Documents/Claude/work_queue.md`, "Set aside for Sean".
  - (A) Yes, on this branch, before the merge. *Recommended*
  - (B) No: Sean edits them.

## Change log

- 2026-12-25 1:53 AM, Claude: written at the end of the unattended work.
