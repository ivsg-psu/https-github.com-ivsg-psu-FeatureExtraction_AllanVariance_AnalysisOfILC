# Work queue: AnalysisOfILC   (updated 2026-12-24)
Next IDs: Q008 · S001 · W007 · D007 · T001 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms. Both accepted by Sean, 2026-12-24 (D004).*
- **G1 The published ILC results can be reproduced from this repo.** Done when: each data file and figure can be rebuilt by a named script, and the reset script's results are confirmed.
- **G2 A new reader can understand and run this repo.** Done when: the README describes this repo and its run steps have been followed once.

## Names
- **ILC**: iterative learning control; the controller repeats a task and corrects its input from the last try's error.
- **AVAR**: Allan variance, used here over iterations to choose when to reset the learning.
- **Prev-reset, Init-reset**: at a reset, the controller keeps its previous input, or starts again from the reference input.
- **AllanVarianceClassLibrary**: the IVSG repo that is the home of the shared `fcn_AVAR_` functions.

## Priorities
*As of: 2026-12-24 23:55*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The saved Prev-reset results match the corrected reset script
*The reset script skipped the iteration at each reset; it is fixed and tested. One saved data file and two saved figures still come from the old version.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `Data/20250218_InDrift0p02_OutWhite0p0004_Reset.mat`, and the Prev-reset curves in `Figures/ilc_TrueMSE_Reset` and `Figures/ilc_TrueMSE_Reset2`, miss the error at 255 resets and show it slightly too high just after. Details: `Documents/Documentation_AnalysisOfILC_resetFix.md`.
- **Why:** The figures compare the ways to reset, and the point of the reset is the one missing.
- **How:** Run the corrected script in full, hidden, saving under a new name; draw both figures again beside the old ones.
- **Then:** Sean compares, and decides whether the new files replace the old.
- **Next by:** Sean
- **Next:** Answer Q005 (run the full simulation?).
- **Sean's part:** Light: one answer, then a look at two figures
- **Duration:** Claude 1 to 3 hours of computing (estimated from short runs), Sean 10 min
- **Can start:** after Q005
- **Waits on:** Q005
- **As of:** 2026-12-24 23:55
- **ID:** W002

### #2 The README describes this repo
*Claude wrote a new README from the scripts, in place of the BreakDataIntoLaps copy. Both plot scripts, the test and the simulations (shortened) were run.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Sean reviews `README.md`: is the purpose right, and is anything missing? The paper or thesis is not named yet.
- **Why:** It is the first thing a visitor reads, and Claude could take the purpose only from the code.
- **How:** Read it in the pull request, with its two pictures.
- **Then:** Claude makes the changes; the merge finishes it.
- **Next by:** Sean
- **Next:** Review the README in the pull request, and answer Q006 (paper or thesis).
- **Sean's part:** Light: about 10 minutes of reading
- **Duration:** Claude 10 min for changes, Sean 10 min
- **Can start:** now
- **Waits on:** Sean's review
- **As of:** 2026-12-24 23:55
- **ID:** W001

### #3 The AVAR functions here match AllanVarianceClassLibrary, with its fixes
*Two faults in the copies are confirmed by a run. The Kit reports the first as fixed on the library's branch, not yet released; the second was sent to it as a request.*
- **Status:** Blocked
- **Goal:** G1
- **What:** (1) A wrong input to `fcn_AVAR_favar` stops with "Assertion failed" and not with its message. (2) With the debug flag on, three functions stop at an unset figure number. The copies are not compared with the library: reading its folder from here is not granted.
- **Why:** The copies must follow the library (D003). Normal use is not affected.
- **How:** Replace the 6 copies with the ones in the library's release, then run `script_test_ILC_scripts`.
- **Then:** Claude tells Sean if any result changes.
- **Next by:** AllanVarianceClassLibrary
- **Next:** Answer request REQ_AnalysisOfILC_W004, and name the release with the fixes.
- **Sean's part:** Unattended: none here
- **Duration:** Claude 10 min
- **Can start:** after the library's release
- **Waits on:** AllanVarianceClassLibrary: REQ_AnalysisOfILC_W004
- **As of:** 2026-12-24 23:55
- **ID:** W004

### #4 CLAUDE.md says what is true after this batch
*Some lines written at the setup are now out of date. Claude did not change that file on another session's message.*
- **Status:** Waiting
- **Goal:** G2
- **What:** In `CLAUDE.md`: the README line under Purpose, Tests and "Rebuilding the saved data" under Commands, the `Images/` folder and the test under Layout, "UNCONFIRMED" at Init-reset, and the Gotchas on saving and on zeros at a reset.
- **Why:** Every session reads this file first, and would be told there is no test.
- **How:** One small edit, on a `claude/` branch.
- **Then:** Sean sees it in the pull request.
- **Next by:** Sean
- **Next:** Answer Q007 (may Claude update these lines?).
- **Sean's part:** Light: one answer
- **Duration:** Claude 5 min, Sean 1 min
- **Can start:** after Q007
- **Waits on:** Q007
- **As of:** 2026-12-24 23:55
- **ID:** W006

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q005** Should Claude run the corrected reset ILC simulation in full (roughly 1 to 3 hours, hidden), since one saved data file and two saved figures come from the faulty version (W002)? (A) Yes, saved under new names beside the old files, so Sean can compare them before anything is replaced. (B) No: the old files stay, with the known issue noted in the README.
- **Q006** Which paper or thesis does the AnalysisOfILC code belong to? The README should name it (W001). It may also say why the drift is reset every 128 iterations; the scripts do not. (A) Sean names it. (B) None: the README stays as it is. (C) Ask Satya Prasad.
- **Q007** May Claude update the lines of this repo's `CLAUDE.md` that this batch made out of date, such as "Tests: none" (W006)? (A) Yes, on the same branch, before the merge. (B) No: Sean edits them.

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none; the reset fault (W002) is fixed and guarded by case 90001 of `Functions/script_test_ILC_scripts.m`

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **Q004** (may sessions here read the AllanVarianceClassLibrary folder?): withdrawn. The Kit did not put it to Sean, and access is not granted; W004 waits for the library's release instead.

## Finished (newest first)
- 2026-12-24 W003: `Data/README_DATA.md` says which script and settings make each data file, and the 3 simulation scripts have a save switch. Commit: see git log.
- 2026-12-24 W005: `Functions/script_test_ILC_scripts.m`, a quick test of the 5 simulation scripts; all cases pass, and the reset case fails when the old fault is put back. Commit: see git log.
- 2026-12-24 First session (skill bc-setup): `CLAUDE.md` filled in from the repo, records started; commit 1a2453d.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
