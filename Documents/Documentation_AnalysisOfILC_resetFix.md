# The reset script skipped the iteration at each reset

**Status:** BUILT, 2026-12-24, drafted with Claude (work item W002); the saved data are not changed.

## Review now

Section 3 (which saved files are affected), then Q005 under "Open questions".

## 1. In short

- `script_resetILC_InDrift_OutWhiteNoise` left out the whole iteration at every reset. Its error was recorded as 0, and a log plot does not show a 0.
- It now simulates that iteration with the previous input, as its own comment says (Sean's answer to Q003).
- **One saved data file and two saved figures are affected**, all of the "Prev-reset" kind. None of them has been changed.
- The error drops faster after a reset than the saved data show. The change fades within about 7 iterations.

## 2. What changes

![True mean squared error around the reset at iteration 129, before and after the fix. Before, iteration 129 is missing and the error at 130 to 133 is higher](../Images/resetILC_beforeAfterFix.png)

*Average of 10 runs with the same random numbers, drift 0.02, noise 0.0004. The saved data average more runs, so their values differ a little.*

1. **At the reset** (129, 257, 385, …): the true error is now there. It equals that of the iteration before, because the input is the same.
2. **Just after it:** the script used to learn from the error measured before the reset, which still held the old drift. It now learns from the error measured at the reset. In this run the old error was 6.9 % too high at iteration 130, 2.7 % at 131, and under 0.1 % from 135 on. In single resets of a 2-run test the difference reached 21 %.
3. **Before the first reset:** nothing changes, to the last digit.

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

If a paper or thesis uses the "Prev-reset" curve, its values just after each reset are slightly too high, and the values at the resets are missing. The comparison with classical ILC should not change its direction: the fix lowers the reset error.

## 4. How to repeat the check

With `Functions` as the current folder, `script_test_ILC_scripts` tests the reset in its case 90001. With the old skip put back in a copy of the script, that case fails.

## 5. Plan

The full simulation (100 runs of 32,768 iterations) was not repeated. It would take roughly 1 to 3 hours, estimated from short runs. Whether to do it is Q005.

## Tests for the user

(none: the code test of section 4 covers the fix)

## Open questions

- **Q005.** Should Claude run the corrected reset simulation in full, to replace the affected "Prev-reset" data and figures?
  - (A) Yes, hidden, saved under new names beside the old files, so Sean can compare them before anything is replaced. *Recommended*
  - (B) No: the old files stay, with the known issue noted in the README and `Data/README_DATA.md`.

## Change log

- 2026-12-24 11:55 PM, Claude: written after the fix, following Sean's answer to Q003 (D005).
