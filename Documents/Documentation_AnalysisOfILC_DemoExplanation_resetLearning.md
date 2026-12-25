# Demo: two ways to reset, and what each one costs

*Script `DemoScripts/script_demo_AnalysisOfILC_resetLearning.m`; it shows the saved results of the study, with the Prev-reset results of 2026-12-25. Menu option 3 of `script_demo_AnalysisOfILC`. **Draft, 2026-12-25: not yet seen by Sean Brennan.***

## How to run it

After `script_demo_AnalysisOfILC` has run once (it sets the path), type:
```
script_demo_AnalysisOfILC_resetLearning
```
To open it at the close-up of a reset, panel 5:
```
demoStartPanel = 5; script_demo_AnalysisOfILC_resetLearning
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal: keep the error low although the reference drifts | An empty plot of the true error against the iteration number |
| 2 of 7 | The setup: no reset, drift 0.02 | The error grows from 0.0076 to 0.28 |
| 3 of 7 | A reset every 128 iterations, starting again from the reference ("Init-reset") | A spike at every reset; from about iteration 1,000 they run together on this scale |
| 4 of 7 | The same resets, going on from the last input ("Prev-reset") | No spikes |
| 5 of 7 | A close-up of the first reset, iteration 129 | Starting again makes the error 9 times larger; it takes about 6 iterations to learn again |
| 6 of 7 | The error averaged over all iterations | Both resets are far below no reset |
| 7 of 7 | The summary | Going on from the last input is best |

## The idea

A reset takes the drift out: the reference is put back to where it was. The controller can then throw away what it has learned, or keep it. In this study the plant does not change, so what was learned is still good, and keeping it costs nothing.

```
if 1==flag_reset_input
    control_input = prev_control_input;   % Prev-reset: go on
else
    control_input = reference_input;      % Init-reset: start again
end
```

## The last panel

![The average true mean squared error of the three cases: 0.1302 without a reset, 0.0089 starting again, 0.0081 going on](../Images/DemoExplanation_resetLearning_lastPanel.png)

## Try this

- Change `closeUp` to `[250 270]`, to see the second reset.
- Compare with the results from before the script was corrected: load `20250218_InDrift0p02_OutWhite0p0004_Reset.mat` in place of `20261225_...`. The gaps at the resets are missing values.

## Where it is tested

`Functions/script_test_ILC_scripts.m`, case 90001, tests both ways to reset.
