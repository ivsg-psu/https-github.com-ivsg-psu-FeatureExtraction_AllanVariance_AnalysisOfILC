# AnalysisOfILC   (project code ILCAN)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-24. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 🔁 AnalysisOfILC**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 🔁 AnalysisOfILC·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- (none: Sean Brennan, 2026-12-24)

## Git
- GitHub: ivsg-psu/https-github.com-ivsg-psu-FeatureExtraction_AllanVariance_AnalysisOfILC
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) No `LargeData/` folder yet.

## Purpose
Simulates iterative learning control (ILC: a controller that repeats the same task and corrects its input from the last try's error) on a small linear plant whose reference drifts from one iteration to the next (random walk) and whose output is measured with white noise. It compares classical ILC with ILC that is reset, and uses Allan variance (AVAR) over the iterations to choose when to reset. (from the script headers, `Functions/script_plot_InDrift_OutWhiteNoise.m:2-6`, and commit 293baef, "AVAR to predict when to reset ILC")
- The code is for Satya Prasad's thesis (Sean, D008).
- State: research scripts by Satya Prasad (February 2025); the reset script was corrected on 2026-12-24 (`Documents/Documentation_AnalysisOfILC_resetFix.md`).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (the kit's start-up hook, installed on each computer, shows Claude the top of the handoff and the open work at session start).
- Paths on this computer (where this repo is, Claude's work folder `Project_AnalysisOfILC`, git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_AnalysisOfILC_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- First, once per MATLAB session: `script_demo_AnalysisOfILC`, from the repo root. It installs the libraries of `dependencies.json` into `Utilities/`, sets the path, and opens a menu of 3 draft demos (skipped under `matlab -batch`). The study scripts, the plots and the tests need the path it sets.
- Lightest study script: `script_classicalILC_InZeroDrift_OutZeroNoise`, 20 iterations, no `fcn_` calls. (from that file)
- Plots from the saved data: `script_plot_InDrift_OutWhiteNoise` and `script_plot_InDrift_OutWhiteNoise_AVAR`, with `Functions/` as the current folder, because they add `'../Data'` to the path. (from `Functions/script_plot_InDrift_OutWhiteNoise.m:17`)
- Test: `script_test_ILC_scripts`; a few seconds, ends with ALL CASES PASSED. Run it before each commit that changes a script. It covers the 5 simulation scripts; tests of the library's `fcn_AVAR_` functions belong to AllanVarianceClassLibrary.
- Tests of the demo functions: `script_test_fcn_AnalysisOfILC_demoIcon`, `_demoMenu`, `_demoPanels` (about 90 s for the last); only after a change to those files.
- Rebuilding the saved data: `flag_save_data = 1` in the script and with the settings that `Data/README_DATA.md` lists; hours for the MSE and reset files. Read `Documents/Claude/long_runs.md` first: a run over 5 minutes is logged there and not repeated without a reason.

## Layout (only what differs from the profile's standard)
(from `git ls-files`)
- `Functions/`: 7 scripts (4 `script_classicalILC_…`, 1 `script_resetILC_…`, 2 `script_plot_…`), their test `script_test_ILC_scripts`, 2 `fcn_AVAR_generate…` functions, and 3 `fcn_AnalysisOfILC_demo…` functions with their tests (copies from the IVSG template v1.10, renamed).
- `DemoScripts/`: the demos of the menu, each with `Documents/Documentation_AnalysisOfILC_DemoExplanation_<topic>.md`.
- `Data/`: the `.mat` results, each described in `Data/README_DATA.md`. Names read `<date>_InDrift<random walk coefficient>_OutWhite<noise power spectral density>`, with `p` for the decimal point; the ending `_AVAR` marks Allan variance results, `_Reset` and `_Reset2` the reset runs.
- `Figures/`: the finished figures, `.eps` with `.fig` (or `.png`). `Images/` holds only the pictures shown in the README and in `Documents/`.
- `Archive/`: four old `fcn_AVAR_` copies, replaced by the library; not on the path.

## Single sources ("one list in one place")
- The shared `fcn_AVAR_` functions, their input types and error messages: AllanVarianceClassLibrary, installed into `Utilities/` (D003, D010).
- The libraries this repo needs: `dependencies.json`. The list of demos: `demoList` in `script_demo_AnalysisOfILC.m`.
- Not single: the plant (`A`, `B`, `C`, `D`), the reference input and the sampling values are repeated in all 5 ILC scripts; a change goes into each. (from `Functions/script_resetILC_InDrift_OutWhiteNoise.m` and the 4 `script_classicalILC_…` files)   <!-- Other files point to the list instead of copying it (example: "what never goes to the student repo: README.md, 'What stays in this repo'"). -->

## Conventions for this repo
- Units: time in s, sampling frequency 50 Hz, the signal in a generic `unit`; noise power spectral density in unit^2 s, random walk coefficient in unit/sqrt(s). No spatial axes. (from `Functions/script_resetILC_InDrift_OutWhiteNoise.m`, its first settings)
- Correlation intervals count iterations. The theory functions want correlation time, so the plot script divides by 50, the sampling frequency. (from `Functions/script_plot_InDrift_OutWhiteNoise_AVAR.m:52`)
- "True" error leaves out the measurement noise and the drift; "tracking" error holds both. (from the sample loop of `Functions/script_classicalILC_InDrift_OutWhiteNoise_MSE.m`)

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- AllanVarianceClassLibrary: home of the shared `fcn_AVAR_` functions, listed in `dependencies.json` (D003). A fix goes there as a change request, and comes back with its next release. It has no `fcn_AVAR_generateRandomWalk` or `fcn_AVAR_generateWhiteNoise`: those two are this repo's own, and they call the library's input checker.
- DebugTools: installed by the installer; no code here calls it directly. Templates: source of the bootstrap block, the installer and the demo functions; copy, never edit the block here.

## Glossary
- ILC: iterative learning control. Iteration: one full try of the task; sample: one time step inside it.
- AVAR, FAVAR: Allan variance, and the fast algorithm for it, which needs 2^p+1 data points. (from the help of `fcn_AVAR_favar`)
- Gamma: the learning gain, the share of the last error added to the input. (from `Functions/script_classicalILC_InZeroDrift_OutWhiteNoise.m:54`)
- PRBS: pseudo-random binary sequence, the on/off reference signal. (from the same file, line 8)
- C_rw, C_wn: in the figures, the random walk coefficient and the white noise's power spectral density.
- Init-reset, prev-reset: reset ILC that restarts from the reference input, or goes on from the previous input. (`flag_reset_input` in `Functions/script_resetILC_InDrift_OutWhiteNoise.m`; the names are from the legend in `Functions/script_plot_InDrift_OutWhiteNoise.m:137`, matched to the two saved files by their values at the resets)

## Gotchas
- What writes files when run: `script_demo_AnalysisOfILC` (`Utilities/`, where a newer release replaces the older folder, so never run it while another MATLAB uses the library; `Installer/`, when the installer updates itself; `Data/answersSoFar_AnalysisOfILC_demo.mat`, git-ignored), and the 3 `InDrift` simulation scripts with `flag_save_data = 1` (`file_name` in the current folder; an error if it exists).
- All 7 study scripts start with `clearvars`, `close all` and `clc`: they wipe the workspace and close every figure of the MATLAB they run in.
- Large runs: the MSE and reset scripts simulate 100 runs of 2^15 iterations of about 7,850 samples; the AVAR script holds two arrays of about 4 GB each. Lower `number_of_runs` and `number_of_iterations` for a trial. (computed from the settings of those scripts)
- The noise generators call `normrnd`, which needs the Statistics and Machine Learning Toolbox. (from `Functions/fcn_AVAR_generateWhiteNoise.m:110`)
- `Data/20250218_InDrift0p02_OutWhite0p0004_Reset.mat` holds 0 at its 255 resets: missing values from the script before its correction, not zero error. Use `Data/20261225_InDrift0p02_OutWhite0p0004_Reset.mat` instead. The plot script still loads the 2025 file (Q009).
