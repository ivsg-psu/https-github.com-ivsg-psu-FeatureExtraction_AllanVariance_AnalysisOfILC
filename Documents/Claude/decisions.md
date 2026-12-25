# Decisions: AnalysisOfILC
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-24 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-24 · Sean Brennan, relayed by the Kit's session (recorded 23:26 ET; not Sean's own words)
No private files in the AllanVariance repos, so the Never-open list is empty.  ← Kit Q316 A
Why: not given in the relay.
Affects: CLAUDE.md, Never open.

## D003 · 2026-12-24 · Sean Brennan, relayed by the Kit's session (recorded 23:26 ET; not Sean's own words)
AllanVarianceClassLibrary is the home of the shared `fcn_AVAR_` functions; copies in this repo follow it.  ← Kit Q322 A
Why: not given in the relay.
Affects: CLAUDE.md (Single sources, Related repos), W004, W005.

## D004 · 2026-12-24 by 23:45 ET · Sean Brennan, relayed by the Kit's session (clicked answers, not Sean's own words)
Both draft goals, G1 (reproducible results) and G2 (a new reader can understand and run the repo), are accepted. The paper or thesis is still open.  ← Q002 (Kit Q325, Q327)
Why: not given in the relay.
Affects: work_queue.md, Goals; Q006.

## D005 · 2026-12-24 by 23:45 ET · Sean Brennan, relayed by the Kit's session (clicked answers, not Sean's own words)
The reset script simulates the iteration at a reset with the previous input and records its error. Saved files are not changed before Sean has seen which ones are affected.  ← Q003 (A) (Kit Q325, Q327)
Why: it is what the script's comment says.
Affects: W002, `Functions/script_resetILC_InDrift_OutWhiteNoise.m`.

## D006 · 2026-12-24 by 23:45 ET · Sean Brennan, relayed by the Kit's session (clicked answers, not Sean's own words)
Claude writes a new README from the scripts, and Sean reviews it.  ← Q001 (A) (Kit Q325, Q327)
Why: not given in the relay.
Affects: W001, README.md.

## D007 · 2026-12-25 00:24 ET · Sean Brennan
"Q005 A: run it": the corrected reset simulation is run in full and saved under new names beside the old files; Sean compares before anything is replaced.  ← Q005
Affects: W002, Data/, Figures/.

## D008 · 2026-12-25 00:25 ET · Sean Brennan
"Q006 - this code is for Satya's thesis"  ← Q006
Affects: README.md, CLAUDE.md (Purpose), W001.

## D009 · 2026-12-25 00:25 ET · Sean Brennan
"Q007 (A)": Claude updates the lines of CLAUDE.md that the batch of 2026-12-24 made out of date, on the same branch, before the merge.  ← Q007
Affects: CLAUDE.md, W006.

## D010 · 2026-12-25 00:40 ET · Sean Brennan
Q008 "A: Yes, both": during the night, the IVSG installer may download the released AllanVarianceClassLibrary, and DebugTools, from GitHub into the git-ignored `Utilities/` folder.  ← Q008
Affects: W004, dependencies.json.

## D011 · 2026-12-25 02:41 ET · Sean Brennan
"Yes, update it": Claude updates `CLAUDE.md` for the night's work, on `claude/2026-12-25-reset-rerun`, before the merge.  ← Q010
Affects: CLAUDE.md.
