# FeatureExtraction_AllanVariance_AnalysisOfILC

When should a controller that learns from its own mistakes forget what it has learned? This repository simulates iterative learning control (ILC) with measurement noise and a drifting reference, and uses Allan variance to study when the learning should be reset.

## Table of Contents

- [About the Project](#about-the-project)
- [Getting Started](#getting-started)
- [Repo Structure](#repo-structure)
- [Dependencies](#dependencies)
- [Demos](#demos)
- [Scripts](#scripts)
- [Functions](#functions)
- [Saved Results](#saved-results)
- [Testing](#testing)
- [Release notes](#release-notes)
- [License](#license)
- [Contact](#contact)

## About the Project

Iterative learning control is for tasks that repeat, such as a robot making the same move again and again. After each try (an *iteration*), the controller corrects its input using the error it just measured. The simulations here start from the example in:

> K. L. Moore, Y. Chen and H.-S. Ahn, "Iterative Learning Control: A Tutorial and Big Picture View," Proceedings of the 45th IEEE Conference on Decision and Control, San Diego, CA, USA, 2006.

Two disturbances are added to it:

- **White noise** in the measured output, new at every time sample (*v* in the figure).
- **Drift** of the reference from one iteration to the next, a random walk (*w* in the figure).

![Block diagram of the learning controller and the plant, with the drift w added to the reference and the noise v added to the measured output](Figures/ilc_SystemRepresentation.png)

Learning lowers the error at first. After that the controller also follows the drift, and its true error grows. Resetting the drift and going on from there keeps the error low.

**Two errors are reported.** The *tracking* error is what the controller sees, with the noise and the drift in it. The *true* error compares the plant's output, without noise, with the reference, without drift.

**Allan variance** measures how much averages over a given number of iterations still change from one group to the next. In plot (b) below it first falls, as averaging removes noise, and then rises, as the drift takes over. With more drift, both the lowest Allan variance in (b) and the start of the growing error in (a) come after fewer iterations.

![Top: the true mean squared error against the iteration number for four amounts of drift. Bottom: the Allan variance against the correlation interval for the same four](Images/script_plot_InDrift_OutWhiteNoise_AVAR.png)

*Made by `script_plot_InDrift_OutWhiteNoise_AVAR` from the saved results. C_rw is the random walk coefficient.*

## Getting Started

You need MATLAB with the Statistics and Machine Learning Toolbox (the noise functions use `normrnd`), and an internet connection for the first run. The plot scripts and the test, which runs short versions of the simulations, were last run in R2025b.

1. Clone the repository:

   ```sh
   git clone https://github.com/ivsg-psu/https-github.com-ivsg-psu-FeatureExtraction_AllanVariance_AnalysisOfILC
   ```

   Git names the folder after the repository, with minus signs in it. The demo script warns about them, as they can cause errors in some MATLAB functions; add a folder name of your own, such as `AnalysisOfILC`, at the end of the command to avoid that.

2. In MATLAB, run `script_demo_AnalysisOfILC` from the root folder. The first time, it downloads the [libraries](#dependencies) into `Utilities`. It puts all folders on the path and opens a menu of short [demos](#demos). Run it once in each MATLAB session, before the study scripts.
3. To run the study scripts themselves, start with the simplest case, which takes a few seconds:

   ```matlab
   script_classicalILC_InZeroDrift_OutZeroNoise
   ```

4. To plot the saved results, make the `Functions` folder the current folder first; the plot scripts look for the data in `../Data`:

   ```matlab
   script_plot_InDrift_OutWhiteNoise
   script_plot_InDrift_OutWhiteNoise_AVAR
   ```

**Before you run a study script:** each one starts by clearing the workspace and closing all figures.

## Repo Structure

- `script_demo_AnalysisOfILC.m`: the demo script, run first
- `DemoScripts/`: the demos its menu runs
- `Functions/`: the study scripts, the noise and Allan variance functions, the functions that play the demos, and the tests
- `Data/`: the saved results that the plot scripts load; `Data/README_DATA.md` describes each file
- `Figures/`: the finished figures, as `.eps` and `.fig`
- `Images/`: the pictures shown in this README and in `Documents/`
- `Documents/`: notes and design documents
- `Archive/`: old code, kept as a record and not on the path
- `Installer/`: the function that downloads the libraries listed in `dependencies.json`
- `Utilities/`: made by the installer for those libraries; not part of the repository

## Dependencies

`dependencies.json` lists the IVSG library this repository needs:

- [AllanVarianceClassLibrary](https://github.com/ivsg-psu/FeatureExtraction_AllanVariance_AllanVarianceClassLibrary): the Allan variance functions.

The installer adds [DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools), which it needs itself. Both are downloaded as their latest release; without an internet connection, the installed release is used.

## Demos

`script_demo_AnalysisOfILC` opens a menu of these. Each plays as panels you can step through. They are drafts (2026-12-25), not yet reviewed.

| Demo | What it shows | Explanation |
|---|---|---|
| `script_demo_AnalysisOfILC_learnFromError` | a controller learns a task by repeating it | [learnFromError](Documents/Documentation_AnalysisOfILC_DemoExplanation_learnFromError.md) |
| `script_demo_AnalysisOfILC_whenToReset` | noise, drift, and how long learning helps | [whenToReset](Documents/Documentation_AnalysisOfILC_DemoExplanation_whenToReset.md) |
| `script_demo_AnalysisOfILC_resetLearning` | two ways to reset, and what each one costs | [resetLearning](Documents/Documentation_AnalysisOfILC_DemoExplanation_resetLearning.md) |

## Scripts

| Script | What it does | Size of the run |
|---|---|---|
| `script_classicalILC_InZeroDrift_OutZeroNoise` | ILC without noise or drift, for four learning gains | seconds |
| `script_classicalILC_InZeroDrift_OutWhiteNoise` | the same, with white noise | seconds |
| `script_classicalILC_InDrift_OutWhiteNoise_MSE` | mean squared error with noise and drift | 100 runs of 32,768 iterations: hours |
| `script_classicalILC_InDrift_OutWhiteNoise_AVAR` | Allan variance of the errors over the iterations | 1 run of 65,536 iterations: about 8 GB of memory |
| `script_resetILC_InDrift_OutWhiteNoise` | mean squared error when the drift is reset every 128 iterations | 100 runs of 32,768 iterations: hours |
| `script_plot_InDrift_OutWhiteNoise` | plots the saved mean squared errors | seconds |
| `script_plot_InDrift_OutWhiteNoise_AVAR` | plots the saved errors and Allan variances together | under a minute |

The settings are at the top of each script:

- `flag_input`: 1 for a sine reference, 2 for a pseudo-random on/off reference (used for the saved results)
- `gamma`: the learning gain
- `power_spectral_density` and `random_walk_coefficient`: the amounts of noise and drift
- `number_of_iterations` and `number_of_runs`: lower these for a quick look
- `flag_reset_input` (reset script): at a reset, 1 keeps the previous input ("Prev-reset" in the figures), 2 starts again from the reference ("Init-reset")
- `flag_save_data`: 1 saves the results under `file_name` in the current folder; an existing file is never overwritten

## Functions

Type `help` and a name for a function's inputs and outputs.

| Function | What it does | Where it is |
|---|---|---|
| `fcn_AVAR_favar` | Allan variance of regularly sampled data, by a fast algorithm | AllanVarianceClassLibrary |
| `fcn_AVAR_avarRandomWalk` | Allan variance of a random walk, from theory | AllanVarianceClassLibrary |
| `fcn_AVAR_checkInputsToFunctions` | checks the inputs of these functions | AllanVarianceClassLibrary |
| `fcn_AVAR_generateRandomWalk` | makes a random walk | `Functions/` |
| `fcn_AVAR_generateWhiteNoise` | makes white noise | `Functions/` |

Three more functions play the demos: `fcn_AnalysisOfILC_demoPanels`, `fcn_AnalysisOfILC_demoMenu` and `fcn_AnalysisOfILC_demoIcon`. They are copies from the IVSG template.

## Saved Results

`Data/README_DATA.md` lists which script and settings made each file.

**Known issue:** the "Prev-reset" results of 2025 (`20250218_…_Reset.mat`, and the figures `ilc_TrueMSE_Reset` and `ilc_TrueMSE_Reset2`) were made before a fault in the reset script was fixed, and have no values at the resets. The corrected results are beside them, with 20261225 in their names. `Documents/Documentation_AnalysisOfILC_resetFix.md` shows the difference.

## Testing

After `script_demo_AnalysisOfILC` has run once:

```matlab
script_test_ILC_scripts
```

It runs short versions of the five simulation scripts, checks them against known answers in a few seconds, and ends with `ALL CASES PASSED`. The demo functions have test scripts of their own, named `script_test_fcn_AnalysisOfILC_…`.

## Release notes

There is no release yet. The revision history in `script_demo_AnalysisOfILC.m` lists the changes in progress.

## License

Distributed under the MIT License. See `LICENSE` for more information.

## Contact

Sean Brennan - sbrennan@psu.edu

The simulations were written by Satya Prasad, as part of the work for Satya's thesis.
