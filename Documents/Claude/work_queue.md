# Work queue: AnalysisOfILC   (updated 2026-12-25)
Next IDs: Q011 · S001 · W011 · D011 · T002 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms. Both accepted by Sean, 2026-12-24 (D004).*
- **G1 The published ILC results can be reproduced from this repo.** Done when: each data file and figure can be rebuilt by a named script, and the reset script's results are confirmed.
- **G2 A new reader can understand and run this repo.** Done when: the README describes this repo and its run steps have been followed once.

## Names
- **ILC**: iterative learning control; the controller repeats a task and corrects its input from the last try's error.
- **AVAR**: Allan variance, used here over iterations to choose when to reset the learning.
- **Prev-reset, Init-reset**: at a reset, the controller keeps its previous input, or starts again from the reference input.
- **AllanVarianceClassLibrary**: the IVSG repo that is the home of the shared `fcn_AVAR_` functions; installed into `Utilities/`.
- **The night's rules**: `Requests\_Kit\UNATTENDED_2026-12-25.md`: work alone, one branch (`claude/2026-12-25-reset-rerun`), no merge until Sean is back.

## Priorities
*As of: 2026-12-25 01:02*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The error files of 2025 are confirmed by one full rerun
*Seven saved files fit their labelled settings, but the full simulation was never repeated. The short version is tested and matches the study script.*
- **Status:** Now
- **Goal:** G1
- **What:** The seven `Data/20250209_…` files, in one pass.
- **Why:** The thesis figures are drawn from them.
- **How:** `scratch\claudeRun_w009_driftFiles.m`, once, logged as row 2 of `long_runs.md`. To start it: write "no" in `scratch\w009_shortOnly.txt`.
- **Then:** `Data/README_DATA.md` says what was confirmed. No saved file changes.
- **Next by:** Claude
- **Next:** Start it when fewer than 5 MATLABs run on the computer.
- **Sean's part:** Unattended: none
- **Duration:** Claude 1 to 2.5 hours of computing (estimated)
- **Can start:** when the computer is less busy
- **As of:** 2026-12-25 01:02
- **ID:** W009

### #2 Sean decides how the corrected reset results are used
*The full simulation with the corrected script is done. The new data and figures are beside the old ones; the study's conclusion does not change.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Compare the old and new Prev-reset results, in `Documents/Documentation_AnalysisOfILC_resetFix.md`.
- **Why:** The 2025 file has no values at the 255 resets, and is up to 11 percent too high just after them.
- **How:** Read section 2 of that file, with its two pictures.
- **Then:** Claude points the plot script to the new file, or leaves it.
- **Next by:** Sean
- **Next:** Answer Q009.
- **Sean's part:** Light: 5 minutes of reading, one answer
- **Duration:** Claude 5 min, Sean 5 min
- **Can start:** now
- **Waits on:** Q009
- **As of:** 2026-12-25 01:02
- **ID:** W002

### #3 The three demos are clear to a new viewer
*Written and run hidden; Claude looked at a picture of every panel. Nobody has watched them on screen.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Learn from error; when to reset; two ways to reset. Marked "draft, not yet seen by Sean".
- **Why:** Pace, wording and looks can only be judged by a person.
- **How:** T001 below.
- **Then:** Claude makes the changes and takes the "draft" marks off.
- **Next by:** Sean
- **Next:** Do T001.
- **Sean's part:** Light: watch three demos
- **Duration:** Sean 10 min, Claude 15 min for changes
- **Can start:** now
- **Waits on:** T001
- **As of:** 2026-12-25 01:02
- **ID:** W008

### #4 The README is reviewed by Sean
*The new README was merged with MRG1; this branch adds the demo script, the demos and the library.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Is the purpose right, and is anything missing? The title of Satya's thesis is not in the repo, so the README does not give it.
- **Why:** Claude could take the purpose only from the code.
- **How:** Read `README.md` in the pull request.
- **Then:** Claude makes the changes.
- **Next by:** Sean
- **Next:** Read the README.
- **Sean's part:** Light: about 10 minutes of reading
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** Sean's review
- **As of:** 2026-12-25 01:02
- **ID:** W001

### #5 The library's input check no longer prints a warning
*`fcn_AVAR_avarRandomWalk` prints a long DebugTools warning once per session. The results are right.*
- **Status:** Blocked
- **Goal:** G2
- **What:** A type text in the library that DebugTools does not read in full. It shows in demo 2 and in one plot script.
- **Why:** A demo should print nothing, and a warning worries a new user.
- **How:** The fix belongs to the library.
- **Then:** The next release brings it here by itself, at the next run of the demo script.
- **Next by:** AllanVarianceClassLibrary
- **Next:** Answer REQ_AnalysisOfILC_W010.
- **Sean's part:** Unattended: none
- **Duration:** Claude 5 min to check
- **Can start:** after the library's next release
- **Waits on:** AllanVarianceClassLibrary: REQ_AnalysisOfILC_W010
- **As of:** 2026-12-25 01:02
- **ID:** W010

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q009** Should `script_plot_InDrift_OutWhiteNoise` load the corrected Prev-reset data (`20261225_…_Reset.mat`) from now on (W002)? (A) Yes: Claude changes the file name in its two lines; the 2025 data and figures stay in the repo as the record. (B) No: the plot script keeps drawing the 2025 data, as in the thesis work. Assumed for now: (B), nothing changed.
- **Q010** May Claude update the lines of `CLAUDE.md` that the night's work made out of date (listed under Set aside)? (A) Yes, on this branch, before the merge. (B) No: Sean edits them. Assumed for now: nothing changed.

### Set aside for Sean
*Steps left out during the night because they would prompt, or need a decision.*
- `CLAUDE.md`, waiting for Q010. New text for four places: **Commands**, "Demo: run `script_demo_AnalysisOfILC` from the repo root, once per MATLAB session and before the study scripts; it installs the library and opens a menu of 3 draft demos"; **Layout**, `DemoScripts/`, `Installer/`, `Archive/`, `dependencies.json` and the 3 `fcn_AnalysisOfILC_demo…` functions, in place of "No demo script, installer"; **Single sources** and **Related repos**, the library is installed, and only `fcn_AVAR_generateRandomWalk` and `fcn_AVAR_generateWhiteNoise` are this repo's own; **Gotchas**, "use `20261225_…_Reset.mat` in place of the 2025 file".

### Tests to run
*T-step ranges and the design file they are in.*
- **T001** Watch the three demos (W008). Setup: `close all; clear functions; clc`, then run `script_demo_AnalysisOfILC` from the repo root, and click each demo in its menu. Judge: is the pace right, is each panel's text clear to a student, and is anything ugly or crowded?

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none; the reset fault (W002) is fixed and guarded by case 90001 of `Functions/script_test_ILC_scripts.m`

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **W007, change list** (template v1.10; the repo had no template version before). All done on 2026-12-25:
  1. New `script_demo_AnalysisOfILC.m`: settings, the bootstrap block v1.8 word for word, the demo menu.
  2. New `dependencies.json`: AllanVarianceClassLibrary.
  3. New `Installer/fcn_DebugTools_autoInstallRepos.m`: a copy of the Templates repo's.
  4. New `Functions/fcn_AnalysisOfILC_demoPanels`, `_demoMenu`, `_demoIcon` and their tests: copies, renamed.
  5. New `DemoScripts/` (W008), with an explanation file and a picture per demo.
  6. `Functions/script_test_ILC_scripts.m` keeps its name: it tests scripts, not a function, and `CLAUDE.md` names it.
  7. `Images/`: pictures renamed after their use; `README_IMAGES.md` added.
  8. `.gitignore`: the demo menu's memory file.
  9. README: install steps, directories, dependencies, demos, release notes. Its own layout is kept.
  10. Not changed: the 7 study scripts (a record of finished work) and `Figures/`.
- **Q004** (may sessions here read the AllanVarianceClassLibrary folder?): withdrawn; W004 used the library's release instead.

## Finished (newest first)
- 2026-12-25 W004: the Allan variance functions come from AllanVarianceClassLibrary, release AVAR_2026_12_25 (Sean, Q008 A). Same results as the 4 copies, to the last bit; the copies are in `Archive/`. `fcn_AVAR_generateRandomWalk` and `fcn_AVAR_generateWhiteNoise` stay: the library does not have them.
- 2026-12-25 W007: the repo follows the IVSG template v1.10; commit 8eae350.
- 2026-12-25 W006: `CLAUDE.md` updated after the batch of 2026-12-24 (Sean, Q007 A); commit be7637c.
- 2026-12-24 W003: `Data/README_DATA.md` says which script and settings make each data file, and the 3 simulation scripts have a save switch; merged as 89bf67d.
- 2026-12-24 W005: a quick test of the 5 simulation scripts; all cases pass, and the reset case fails when the old fault is put back; merged as 89bf67d.
- 2026-12-24 First session (skill bc-setup): `CLAUDE.md` filled in from the repo, records started; merged as 89bf67d.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
