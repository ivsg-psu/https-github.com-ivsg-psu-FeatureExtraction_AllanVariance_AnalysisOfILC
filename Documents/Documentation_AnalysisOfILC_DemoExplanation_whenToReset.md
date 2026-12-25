# Demo: noise, drift, and how long to keep learning

*Script `DemoScripts/script_demo_AnalysisOfILC_whenToReset.m`; it shows the saved results of the study, and `fcn_AVAR_avarRandomWalk`. Menu option 2 of `script_demo_AnalysisOfILC`. **Draft, 2026-12-25: not yet seen by Sean Brennan.***

## How to run it

After `script_demo_AnalysisOfILC` has run once (it sets the path), type:
```
script_demo_AnalysisOfILC_whenToReset
```
To open it at the Allan variance, panel 5:
```
demoStartPanel = 5; script_demo_AnalysisOfILC_whenToReset
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: how long should the controller learn? | An empty plot of the true error against the iteration number |
| 2 of 6 | The setup: noise, but no drift | The error falls to a floor near 0.0076 and stays there |
| 3 of 6 | A small drift, 0.02 | The error falls the same way, then grows |
| 4 of 6 (3 steps) | Three drift sizes | Triangles: from there on, the error stays above 1.5 times its lowest value |
| 5 of 6 (3 steps) | The Allan variance for the same three | Stars: the lowest point of each curve |
| 6 of 6 | The summary | Both the stars and the triangles come earlier with more drift |

## The idea

Learning over many iterations averages the noise away, but it also follows the drift. The Allan variance shows both. It compares the averages of neighboring groups of iterations: for short groups the noise makes them differ, for long groups the drift does. In between is a lowest point, the group length for which the average is most stable.

```
driftVariance = fcn_AVAR_avarRandomWalk(driftSize, intervals/samplingFrequency);
allanVariance = mean(savedTrackingAllanVariance, 2) + driftVariance;
[~, lowestIndex] = min(allanVariance);
```

The code divides the intervals by 50 because the function wants times, and the study treats one iteration as one sample at 50 Hz.

The lowest points (32, 16 and 8 iterations) and the start of the growing error (559, 27 and 12) come in the same order, but they are not the same numbers. The study resets every 128 iterations with a drift of 0.02; the code does not say how 128 was chosen.

## The last panel

![The Allan variance against the number of iterations averaged, for three drift sizes; the lowest point of each curve is marked with a star, at 32, 16 and 8 iterations](../Images/DemoExplanation_whenToReset_lastPanel.png)

## Try this

- Change `riseShown` to 1.1: the triangles move to where the error first grows by 10 percent for good.
- Change the first entries of `driftSizes` and `driftLabels` to `0.01` and `'0p01'`, to see a smaller drift.

## Where it is tested

This demo draws saved results. `Data/README_DATA.md` says how each file was checked.
