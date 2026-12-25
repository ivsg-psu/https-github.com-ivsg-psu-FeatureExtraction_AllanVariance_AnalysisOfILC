# Work queue: AnalysisOfILC   (updated 2026-12-25)
Next IDs: Q011 · S001 · W010 · D011 · T001 · B001 · L001 · R001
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
- **The night's rules**: `Requests\_Kit\UNATTENDED_2026-12-25.md`: work alone, one branch (`claude/2026-12-25-reset-rerun`), no merge until Sean is back.

## Priorities
*As of: 2026-12-25 00:42*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The saved Prev-reset results match the corrected reset script
*The full simulation with the corrected script is running (Sean, Q005 A).*
- **Status:** Now
- **Goal:** G1
- **What:** Save the new Prev-reset data and the two reset figures beside the old ones, with a comparison. Details: `Documents/Documentation_AnalysisOfILC_resetFix.md`.
- **Why:** The old file misses the error at 255 resets and shows it slightly too high just after.
- **How:** The run also repeats the two old saved cases; they must match before the new one is trusted.
- **Then:** Sean compares, and decides whether the new files replace the old.
- **Next by:** Claude
- **Next:** When the run ends, compare and save.
- **Sean's part:** Light: a look at two figures
- **Duration:** Claude 10 min after the run, Sean 10 min
- **Can start:** now
- **As of:** 2026-12-25 00:42
- **ID:** W002

### #2 The error files with drift are confirmed by one full rerun
*Six saved files fit their labelled settings, but the full simulation was never repeated.*
- **Status:** Now
- **Goal:** G1
- **What:** The six `Data/20250209_InDrift…` files with drift; the seventh, without drift, if it fits in the same time.
- **Why:** The thesis figures are drawn from them.
- **How:** The simulation is linear and the six share their random numbers, so one pass gives all six. Short version first; then once in full, logged in `long_runs.md`.
- **Then:** `Data/README_DATA.md` says what was confirmed.
- **Next by:** Claude
- **Next:** Write and time the short version once #1 has ended.
- **Sean's part:** Unattended: none
- **Duration:** Claude 40 min of computing (estimated)
- **Can start:** after #1's run
- **As of:** 2026-12-25 00:42
- **ID:** W009

### #3 The repo follows the current IVSG template (v1.10)
*It has no demo script, installer or dependency list yet. The change list is under Item notes, W007.*
- **Status:** Now
- **Goal:** G2
- **What:** Main demo script with the bootstrap and menu, `Installer/`, `dependencies.json`, the three demo functions with their tests, README sections. The study scripts are not rewritten.
- **Why:** Sean, 12:35 AM, in the Kit's chat: the repos should be "consistent with the template".
- **How:** Copies from the Templates repo, renamed; then the demo and all tests run hidden.
- **Then:** Sean reviews it in the merge.
- **Next by:** Claude
- **Next:** Make the copies.
- **Sean's part:** Light: part of the merge review
- **Duration:** Claude 30 min
- **Can start:** now
- **As of:** 2026-12-25 00:42
- **ID:** W007

### #4 Draft demos show what the learning controller does
*Three short demos, played as panels from the demo menu.*
- **Status:** Now
- **Goal:** G2
- **What:** (1) Learning removes the error. (2) Noise and drift, and when to reset, by Allan variance. (3) What happens at a reset.
- **Why:** The repo shows its results only as finished figures.
- **How:** Small computations or saved data, each under a minute; an explanation file and a last-panel picture for each.
- **Then:** Sean watches them. Until then they are marked "draft, not yet seen by Sean".
- **Next by:** Claude
- **Next:** Write them after #3.
- **Sean's part:** Light: watch three demos
- **Duration:** Claude 40 min, Sean 10 min
- **Can start:** after #3
- **As of:** 2026-12-25 00:42
- **ID:** W008

### #5 The AVAR functions come from AllanVarianceClassLibrary, not from copies
*Two faults in the copies are confirmed by a run and reported to the library. Sean is releasing the library tonight.*
- **Status:** Blocked
- **Goal:** G1
- **What:** List the library in `dependencies.json`, install it, compare the 6 copies with it, and stop using the copies. Sean allowed the download (Q008 A, D010).
- **Why:** The library is the home of these functions (D003).
- **How:** After the switch, the test and the demos run again.
- **Then:** The copies are proposed for removal; Claude deletes nothing.
- **Next by:** AllanVarianceClassLibrary
- **Next:** The release, and an answer to REQ_AnalysisOfILC_W004.
- **Sean's part:** Unattended: none
- **Duration:** Claude 20 min
- **Can start:** after the library's release
- **Waits on:** the Kit's message that the library is released
- **As of:** 2026-12-25 00:42
- **ID:** W004

### #6 The README is reviewed by Sean
*Merged on 2026-12-25 with MRG1. Sean's reading of it is not on record yet.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Is the purpose right, and is anything missing? The title of Satya's thesis is not in the repo, so the README does not give it.
- **Why:** Claude could take the purpose only from the code.
- **How:** Read `README.md` on GitHub.
- **Then:** Claude makes the changes.
- **Next by:** Sean
- **Next:** Read the README, with the changes of this branch.
- **Sean's part:** Light: about 10 minutes of reading
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** Sean's review
- **As of:** 2026-12-25 00:42
- **ID:** W001

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q009** Should `script_plot_InDrift_OutWhiteNoise` load the corrected Prev-reset data (`20261225_…_Reset.mat`) from now on (W002)? (A) Yes: Claude changes the file name in its two lines; the 2025 data and figures stay in the repo as the record. (B) No: the plot script keeps drawing the 2025 data, as in the thesis work. Assumed for now: (B), nothing changed.
- **Q010** May Claude update the lines of `CLAUDE.md` that the night's work made out of date (listed under Set aside)? (A) Yes, on this branch, before the merge. (B) No: Sean edits them. Assumed for now: nothing changed.

### Set aside for Sean
*Steps left out during the night because they would prompt, or need a decision.*
- `CLAUDE.md`, waiting for Q010. New text for three places: **Commands**, "Demo: run `script_demo_AnalysisOfILC` from the repo root; it opens a menu of 3 draft demos"; **Layout**, `DemoScripts/`, `Installer/`, `dependencies.json` and the 3 `fcn_AnalysisOfILC_demo…` functions, in place of "No demo script, installer"; **Gotchas**, "use `20261225_…_Reset.mat` in place of the 2025 file".

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none; the reset fault (W002) is fixed and guarded by case 90001 of the repo's test script

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **W007, change list** (template v1.10; the repo had no template version before):
  1. New `script_demo_AnalysisOfILC.m`: settings, the bootstrap block v1.8 word for word, the demo menu.
  2. New `dependencies.json`: `[]` for now; AllanVarianceClassLibrary after its release (W004).
  3. New `Installer/fcn_DebugTools_autoInstallRepos.m`: a copy of the Templates repo's.
  4. New `Functions/fcn_AnalysisOfILC_demoPanels`, `_demoMenu`, `_demoIcon` and their tests: copies, renamed.
  5. New `DemoScripts/` (W008).
  6. `Functions/script_test_ILC_scripts.m` keeps its name: it tests scripts, not a function, and `CLAUDE.md` names it.
  7. `Images/`: pictures renamed after their use; `README_IMAGES.md` added.
  8. `.gitignore`: the demo menu's memory file.
  9. README: install steps, directories, dependencies, demos, release notes. Its own layout is kept.
  10. Not changed: the 7 study scripts (a record of finished work), the 6 `fcn_AVAR_` copies (W004), `Figures/`.
- **Q004** (may sessions here read the AllanVarianceClassLibrary folder?): withdrawn. The Kit did not put it to Sean, and access is not granted; W004 uses the library's release instead.

## Finished (newest first)
- 2026-12-25 W006: `CLAUDE.md` updated after the batch of 2026-12-24 (Sean, Q007 A); commit be7637c.
- 2026-12-24 W003: `Data/README_DATA.md` says which script and settings make each data file, and the 3 simulation scripts have a save switch; merged as 89bf67d.
- 2026-12-24 W005: a quick test of the 5 simulation scripts; all cases pass, and the reset case fails when the old fault is put back; merged as 89bf67d.
- 2026-12-24 First session (skill bc-setup): `CLAUDE.md` filled in from the repo, records started; merged as 89bf67d.
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
