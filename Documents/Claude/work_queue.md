# Work queue: AnalysisOfILC   (updated 2026-12-24)
Next IDs: Q005 · S001 · W006 · D004 · T001 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms.*
- **G1 (draft) The published ILC results can be reproduced from this repo.** Done when: each data file and figure can be rebuilt by a named script, and the reset script's results are confirmed.
- **G2 (draft) A new reader can understand and run this repo.** Done when: the README describes this repo and its run steps have been followed once.

## Names
- **ILC**: iterative learning control; the controller repeats a task and corrects its input from the last try's error.
- **AVAR**: Allan variance, used here over iterations to choose when to reset the learning.
- **AllanVarianceClassLibrary**: the IVSG repo that is the home of the shared `fcn_AVAR_` functions.
- **BreakDataIntoLaps**: another IVSG repo, whose README was copied into this one.

## Priorities
*As of: 2026-12-24 23:26*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The reset script's results at each reset are confirmed or corrected
*At every reset the script skips the whole iteration, so nothing is simulated or recorded there. Found by reading; not run.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `Functions/script_resetILC_InDrift_OutWhiteNoise.m:91-94` uses `continue` at iterations 129, 257 and so on. Both error results stay 0 there, and a log plot leaves those points out. Iteration 130 then learns from the error of iteration 128, which still holds the drift from before the reset. The file's first line also names another script.
- **Why:** The figures comparing classical and reset ILC may miss the error at the reset itself, which is where a reset costs most.
- **How:** Small test: run a copy with 1 run and 512 iterations, and look at `true_error_mse([128 129 130 257])`; zeros at 129 and 257 confirm it. The same check on the two saved reset files shows whether the figures are affected.
- **Then:** Sean says what a reset should do; Claude fixes the script, and the reset data and figures are made again if needed.
- **Next by:** Sean
- **Next:** Answer Q003 (what a reset iteration should do) and Q002 (first goal).
- **Sean's part:** Light: one answer
- **Duration:** Claude 20 min for the test, Sean 5 min
- **Can start:** after Q002
- **Waits on:** Q002, Q003
- **As of:** 2026-12-24 23:26
- **ID:** W002

### #2 Each saved data file can be rebuilt by a committed script
*The plots load 15 saved files, but no script here writes them as it stands. Found by a search for save commands.*
- **Status:** Waiting
- **Goal:** G1
- **What:** The error (MSE) script and the reset script have no `save`; the AVAR script's is commented out (`Functions/script_classicalILC_InDrift_OutWhiteNoise_AVAR.m:159-163`). Settings are changed by hand for each file, and `Data/README_DATA.md` is an unfilled template, so which settings made which file is known only from the file names.
- **Why:** The kit's rule is that derived data must be reproducible; today a wrong file could not be noticed or replaced.
- **How:** Read the settings stored in the files, write them into `Data/README_DATA.md`, and add one switch that saves each case.
- **Then:** Sean decides whether any case is worth running again in full.
- **Next by:** Sean
- **Next:** Answer Q002 (first goal).
- **Sean's part:** Light: one answer, later a review
- **Duration:** Claude 30 min without the long runs, Sean 10 min
- **Can start:** after Q002
- **Waits on:** Q002
- **As of:** 2026-12-24 23:26
- **ID:** W003

### #3 The README describes this repo
*README.md is the BreakDataIntoLaps README, unchanged since the first commit. The code it describes was removed on 2024-01-13.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Title, purpose, clone address, demo script, functions, dependencies and pictures all belong to BreakDataIntoLaps; none of its functions or pictures is here.
- **Why:** A visitor is told this repo breaks driving data into laps, and to run a demo that does not exist.
- **How:** Replace it with a README for this repo, on the basis Sean picks.
- **Then:** Sean reviews and merges it.
- **Next by:** Sean
- **Next:** Answer Q001 (what the new README is based on).
- **Sean's part:** Light: one answer, then a review
- **Duration:** Claude 15 min, Sean 10 min
- **Can start:** after Q001
- **Waits on:** Q001
- **As of:** 2026-12-24 23:26
- **ID:** W001

### #4 The AVAR functions here match AllanVarianceClassLibrary, with its fixes
*Two small faults show in the copies here. The library's own session reports the first in its functions too. Found by reading; not run.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `Functions/fcn_AVAR_favar.m:65` expects "N >= 5" but the checker says "N >= 3" (`fcn_AVAR_checkInputsToFunctions.m:220`), so a wrong input stops with "Assertion failed". With the debug flag on (it is off), `fcn_AVAR_favar`, `fcn_AVAR_avarRandomWalk` and `fcn_AVAR_avarWhiteNoise` plot to `fig_num`, which is not set then.
- **Why:** The copies must follow the library; the two are not yet compared. The library also reports wrong results for interval lists that start at 4 or higher; the scripts here start at 1, so that does not touch them.
- **How:** Compare the 6 copies with the library once reading it is approved. Small test for the message: call `fcn_AVAR_favar([1;2],1)`.
- **Then:** Differences go to the library as a change request; the copies here are replaced after its release.
- **Next by:** Sean
- **Next:** Answer Q004 (may sessions here read the library's folder?).
- **Sean's part:** Light: one answer and one line in `CLAUDE.local.md`
- **Duration:** Claude 10 min, Sean 5 min
- **Can start:** after Q004
- **Waits on:** Q004
- **As of:** 2026-12-24 23:26
- **ID:** W004

### #5 A quick test shows the simulations still give the same results
*This repo has no test at all; the headers of 5 functions name test scripts that are not here.*
- **Status:** Someday
- **Goal:** G1
- **What:** One small, fast test of the ILC loop with a known answer. Tests of the `fcn_AVAR_` functions belong to their home library.
- **Why:** Any fix to the reset script needs something that shows the rest did not change.
- **How:** The no-noise, no-drift case with few iterations: the error should fall from one iteration to the next.
- **Then:** Claude runs it before each commit that changes a script.
- **Next by:** Claude
- **Next:** Write the test when work on the scripts begins.
- **Sean's part:** Unattended: none
- **Duration:** Claude 15 min
- **Can start:** someday
- **As of:** 2026-12-24 23:26
- **ID:** W005

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q001** What should the new README of AnalysisOfILC be based on? Today's is a copy of the BreakDataIntoLaps README (W001). (A) Claude writes it from the scripts and Sean reviews it. (B) Sean or Satya Prasad supplies the text, such as from the paper or thesis. (C) Only a short correct README now, the full one later.
- **Q002** What is the first goal for AnalysisOfILC? The answer confirms or replaces draft goals G1 and G2; please also name the paper or thesis this code belongs to, if any. (A) Reproducible results: check the reset script, then the saved data (W002, W003). (B) The README first (W001). (C) Keep the repo as a finished record: only the README is corrected.
- **Q003** What should the reset ILC script do in the iteration where it resets? Today it skips that iteration, so its error is recorded as 0 (W002). (A) Simulate it with the previous input and record its error, as the comment in the script says. (B) Simulate it starting again from the reference input. (C) Skipping is intended: mark the point as "no data" (NaN) instead of 0.
- **Q004** May sessions in AnalysisOfILC read the AllanVarianceClassLibrary folder, to compare the 6 copied `fcn_AVAR_` functions with their home (W004)? (A) Yes, read only: Sean adds its path to the Approved folders in this repo's `CLAUDE.local.md`. (B) No: AllanVarianceClassLibrary's own session compares them.

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none shown by a test yet; suspected ones are in W002 and W004

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*

## Finished (newest first)
- 2026-12-24 First session (skill bc-setup): `CLAUDE.md` filled in from the repo, records started; commit: see git log.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
