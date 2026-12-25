%% script_demo_AnalysisOfILC_learnFromError
% Demo: a controller repeats the same task, and after each try corrects its
% input with the error it just made (iterative learning control, ILC).
% There is no noise and no drift here.
%
% DRAFT, 2026-12-25: not yet seen by Sean Brennan.
%
% How to run: first run script_demo_AnalysisOfILC from the repo root (it
% puts this repo's folders on the path), then either choose this demo from
% its menu, or type:
%       script_demo_AnalysisOfILC_learnFromError
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_AnalysisOfILC_learnFromError
%
% It shows its work as panels in one figure, played by
% fcn_AnalysisOfILC_demoPanels: the text at the top narrates each panel,
% and the buttons along the bottom go back and forward, pause, and change
% speed. It prints nothing to the Command Window. It ends when the reader
% presses Close (or q, or Escape) or closes the figure.
%
% The plant, the reference and the learning gains are those of
% script_classicalILC_InZeroDrift_OutZeroNoise.
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script (W008)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2;              % how long each step shows while playing
secondsPerTry = 1;               % how long each try shows in panel 4
numTries = 20;                   % how many times the task is repeated
learningGains = [0.5 0.85 1.15 1.5]; % the share of the error added to the input
samplesShown = 120;              % the plots show the first samples only

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_AnalysisOfILC_demoPanels','file')
	error('Run script_demo_AnalysisOfILC first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: learn a task by repeating it', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The reference: an on/off signal that switches at random moments, the same
% one the study scripts use. A random stream of its own leaves the user's
% random numbers alone.
numSamples = 7854;
referenceStream = RandStream('mt19937ar', 'Seed', 0);
reference = mod(cumsum(rand(referenceStream, numSamples, 1) > 0.95), 2);

% The learning, for each gain
meanSquaredError = zeros(numTries, numel(learningGains));
for ith_gain = 1:numel(learningGains)
	[outputs, meanSquaredError(:,ith_gain)] = fcn_INTERNAL_learn(reference, learningGains(ith_gain), numTries);
	if 1 == ith_gain
		outputsFirstGain = outputs;
	end
end

% What the drawing function needs, in one structure
sceneData.SamplesShown = samplesShown;
sceneData.Reference = reference;
sceneData.Outputs = outputsFirstGain;
sceneData.MeanSquaredError = meanSquaredError;
sceneData.LearningGains = learningGains;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again. Panel 4 has
% one step per try.
triesShown = 6;
[~, bestGain] = min(meanSquaredError(end,:));
errorDrop = meanSquaredError(1,1)/meanSquaredError(triesShown,1);
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): follow a signal that jumps, by repeating the task and learning from each error'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): the reference, an on/off signal. Every try starts again from the same point'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: the first try uses the reference itself as the input. The output misses it'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: after each try, %.0f%% of the error is added to the input, one sample earlier', 100*learningGains(1))}, ...
	triesShown, secondsPerTry, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: the mean squared error at every try. By try %.0f it is %.0f times smaller', triesShown, errorDrop)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: the same, for four learning gains (the share of the error added to the input)'}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 7 (summary): repeating the task removes the error. After %.0f tries, the gain %.2f did best.', numTries, learningGains(bestGain)); ...
	sprintf('Notice: a gain can be too large. With %.2f, the error grows after the second try.', learningGains(meanSquaredError(end,:) > meanSquaredError(1,:))); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_AnalysisOfILC_demoPanels(panels, Goal=goalText, FigureTag='script_demo_AnalysisOfILC_learnFromError', StartPanel=startPanel);


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_learn
function [outputs, meanSquaredError] = fcn_INTERNAL_learn(reference, learningGain, numTries)
% Repeats the task numTries times. outputs has one column per try.
A = [-0.8 -0.22; 1 0]; % the plant: state(next) = A*state + B*input
B = [0.5; 1];
C = [1 0.5];           % output = C*state
numSamples = numel(reference);
outputs = zeros(numSamples, numTries);
input = reference;     % the first try uses the reference as its input
for ith_try = 1:numTries
	state = (reference(1)/sum(C.^2))*C'; % start with no error
	for ith_sample = 1:numSamples
		outputs(ith_sample, ith_try) = C*state;
		state = A*state + B*input(ith_sample);
	end
	trackingError = reference - outputs(:,ith_try);
	% The input acts one sample later, so each input learns from the error
	% one sample ahead (the last one learns from the last error)
	input = input + learningGain*trackingError([2:numSamples numSamples]);
end
meanSquaredError = mean((reference - outputs).^2, 1)';
end % Ends fcn_INTERNAL_learn

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_AnalysisOfILC_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage (1 the empty plot, 2 the reference, 3 the
% first try, 4 the tries one by one, 5 the error of each try, 6 the error
% for every gain) into cleared axes. At stage 4, stepIndex is the try.
stepLines = {};
grid(demoAxes,'on');

if stage <= 4
	samples = (0:sceneData.SamplesShown-1)';
	rows = samples + 1;
	xlim(demoAxes,[0 sceneData.SamplesShown]);
	ylim(demoAxes,[-0.6 1.6]);
	xlabel(demoAxes,'time step (samples)');
	ylabel(demoAxes,'plant output (unit)');
	if stage >= 2
		plot(demoAxes, samples, sceneData.Reference(rows), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 5, ...
			'DisplayName', 'Reference (the task)');
	end
	if 3 == stage
		tryNow = 1;
	else
		tryNow = stepIndex;
	end
	if 4 == stage && tryNow > 1
		plot(demoAxes, samples, sceneData.Outputs(rows,1), ':', 'Color', [0.85 0.4 0.1], 'LineWidth', 1.5, ...
			'DisplayName', 'Output, try 1');
	end
	if stage >= 3
		plot(demoAxes, samples, sceneData.Outputs(rows,tryNow), '-', 'Color', [0 0.35 0.75], 'LineWidth', 2, ...
			'DisplayName', sprintf('Output, try %.0f', tryNow));
	end
	if 4 == stage
		stepLines = {sprintf('Try %.0f: mean squared error %.5f', tryNow, sceneData.MeanSquaredError(tryNow,1))};
	end
	if stage >= 2
		legend(demoAxes);
	end
else
	lineColors = [0 0.35 0.75; 0.85 0.4 0.1; 0.2 0.6 0.2; 0.5 0.2 0.6];
	lineMarkers = {'o','s','^','d'};
	numGains = size(sceneData.MeanSquaredError,2);
	if 5 == stage
		numGains = 1;
	end
	for ith_gain = 1:numGains
		plot(demoAxes, 1:size(sceneData.MeanSquaredError,1), sceneData.MeanSquaredError(:,ith_gain), ...
			['-' lineMarkers{ith_gain}], 'Color', lineColors(ith_gain,:), 'LineWidth', 2, 'MarkerSize', 6, ...
			'DisplayName', sprintf('Gain %.2f', sceneData.LearningGains(ith_gain)));
	end
	set(demoAxes,'YScale','log');
	smallest = min(sceneData.MeanSquaredError(:));
	largest = max(sceneData.MeanSquaredError(:));
	ylim(demoAxes,[10^floor(log10(smallest)) 10^ceil(log10(largest))]);
	xlim(demoAxes,[1 size(sceneData.MeanSquaredError,1)]);
	xlabel(demoAxes,'try (iteration number)');
	ylabel(demoAxes,'mean squared error (unit^2)');
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene
