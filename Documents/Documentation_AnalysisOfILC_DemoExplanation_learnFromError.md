# Demo: learn a task by repeating it

*Script `DemoScripts/script_demo_AnalysisOfILC_learnFromError.m`; it shows iterative learning control (ILC) without noise or drift. Menu option 1 of `script_demo_AnalysisOfILC`. **Draft, 2026-12-25: not yet seen by Sean Brennan.***

## How to run it

After `script_demo_AnalysisOfILC` has run once (it sets the path), type:
```
script_demo_AnalysisOfILC_learnFromError
```
To open it at the tries, panel 4:
```
demoStartPanel = 4; script_demo_AnalysisOfILC_learnFromError
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal: follow a signal that jumps | An empty plot of the plant's output against time |
| 2 of 7 | The setup: the reference, an on/off signal | It switches at random moments, the same ones every run |
| 3 of 7 | The first try, with the reference itself as the input | The output overshoots at each jump, then settles too low |
| 4 of 7 (6 steps) | The tries one by one, with a gain of 0.50 | The dotted line is try 1; by try 6 the output is on the reference |
| 5 of 7 | The mean squared error at every try | A straight line on this scale: each try removes about the same share of the error |
| 6 of 7 | The same for four learning gains | 0.85 is fastest; with 1.50 the error grows |
| 7 of 7 | The summary | A gain can be too large |

## The idea

The task is repeated from the same starting point, so the error of one try tells the controller what to change in the next. It adds a share of the error, the learning gain, to its input. The plant's output follows its input one sample later, so each input learns from the error one sample ahead:

```
trackingError = reference - output;
input = input + learningGain*trackingError([2:numSamples numSamples]);
```

If the gain is too large, the correction overshoots: some fast changes in the signal are over-corrected at every try, and their error grows.

## The last panel

![The mean squared error at each try, for four learning gains: it falls fastest with a gain of 0.85 and grows with a gain of 1.50](../Images/DemoExplanation_learnFromError_lastPanel.png)

## Try this

- Change `learningGains` to `[1.2 1.3 1.4 1.5]`, to find where the error starts to grow.
- Change `samplesShown` to 400, to see more of the reference.

## Where it is tested

`Functions/script_test_ILC_scripts.m`, case 20001, tests the study script with the same plant, reference and gains.
