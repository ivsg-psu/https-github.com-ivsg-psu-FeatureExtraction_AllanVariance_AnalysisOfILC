# FeatureExtraction_AllanVariance_AnalysisOfILC

When should a controller that learns from its own mistakes forget what it has learned? This repository simulates iterative learning control (ILC) with measurement noise and a drifting reference, and uses Allan variance to study when the learning should be reset.

## Table of Contents

- [About the Project](#about-the-project)
- [Getting Started](#getting-started)
- [Repo Structure](#repo-structure)
- [Scripts](#scripts)
- [Functions](#functions)
- [Saved Results](#saved-results)
- [Testing](#testing)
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

![Top: the true mean squared error against the iteration number for four amounts of drift. Bottom: the Allan variance against the correlation interval for the same four](Images/ilc_avarReset_DriftVar.png)

*Made by `script_plot_InDrift_OutWhiteNoise_AVAR` from the saved results. C_rw is the random walk coefficient.*

## Getting Started

You need MATLAB with the Statistics and Machine Learning Toolbox (the noise functions use `normrnd`). No other repository is needed. The plot scripts and the test, which runs short versions of the simulations, were last run in R2025b.

1. Clone the repository:

   ```sh
   git clone https://github.com/ivsg-psu/https-github.com-ivsg-psu-FeatureExtraction_AllanVariance_AnalysisOfILC
   ```

2. In MATLAB, make the `Functions` folder the current folder. The plot scripts look for the data in `../Data`, so they only work from there.
3. Run the simplest case, which takes a few seconds:

   ```matlab
   script_classicalILC_InZeroDrift_OutZeroNoise
   ```

4. Plot the saved results:

   ```matlab
   script_plot_InDrift_OutWhiteNoise
   script_plot_InDrift_OutWhiteNoise_AVAR
   ```

**Before you run a script:** each one starts by clearing the workspace and closing all figures.

## Repo Structure

- `Functions/`: the scripts, the noise and Allan variance functions, and the test
- `Data/`: the saved results that the plot scripts load; `Data/README_DATA.md` describes each file
- `Figures/`: the finished figures, as `.eps` and `.fig`
- `Images/`: the pictures shown in this README and in `Documents/`
- `Documents/`: notes and design documents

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

These six functions are copies. Their home is the IVSG repository AllanVarianceClassLibrary, where fixes are made. Type `help` and a name for its inputs and outputs.

| Function | What it does |
|---|---|
| `fcn_AVAR_favar` | Allan variance of regularly sampled data, by a fast algorithm |
| `fcn_AVAR_avarRandomWalk` | Allan variance of a random walk, from theory |
| `fcn_AVAR_avarWhiteNoise` | Allan variance of white noise, from theory |
| `fcn_AVAR_generateRandomWalk` | makes a random walk |
| `fcn_AVAR_generateWhiteNoise` | makes white noise |
| `fcn_AVAR_checkInputsToFunctions` | checks the inputs of the functions above |

## Saved Results

`Data/README_DATA.md` lists which script and settings made each file.

**Known issue:** the saved "Prev-reset" results were made before a fault in the reset script was fixed, and have no values at the resets. `Documents/Documentation_AnalysisOfILC_resetFix.md` shows the effect.

## Testing

With `Functions` as the current folder:

```matlab
script_test_ILC_scripts
```

It runs short versions of the five simulation scripts, checks them against known answers in a few seconds, and ends with `ALL CASES PASSED`.

## License

Distributed under the MIT License. See `LICENSE` for more information.

## Contact

Sean Brennan - sbrennan@psu.edu

The simulations were written by Satya Prasad, as part of the work for Satya's thesis.
