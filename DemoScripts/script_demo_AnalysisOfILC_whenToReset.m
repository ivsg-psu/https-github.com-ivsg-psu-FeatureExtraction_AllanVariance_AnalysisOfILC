%% script_demo_AnalysisOfILC_whenToReset
% Demo: with noise and a drifting reference, learning helps at first and
% hurts later. The Allan variance shows for how many iterations averaging
% still helps, which hints at when to reset the learning.
%
% DRAFT, 2026-12-25: not yet seen by Sean Brennan.
%
% How to run: first run script_demo_AnalysisOfILC from the repo root (it
% puts this repo's folders on the path), then either choose this demo from
% its menu, or type:
%       script_demo_AnalysisOfILC_whenToReset
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_AnalysisOfILC_whenToReset
%
% It shows its work as panels in one figure, played by
% fcn_AnalysisOfILC_demoPanels: the text at the top narrates each panel,
% and the buttons along the bottom go back and forward, pause, and change
% speed. It prints nothing to the Command Window. It ends when the reader
% presses Close (or q, or Escape) or closes the figure.
%
% It draws the saved results in Data (see Data/README_DATA.md), as
% script_plot_InDrift_OutWhiteNoise_AVAR does.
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
secondsPerStep = 3;                 % how long each step shows while playing
driftSizes = [0.02 0.1 0.2];        % random walk coefficients shown (unit/sqrt(s))
driftLabels = {'0p02','0p1','0p2'}; % the same, as the file names write them
samplingFrequency = 50;             % (Hz), as in the study scripts
riseShown = 1.5;                    % "growing" means this many times the lowest error

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_AnalysisOfILC_demoPanels','file') || ~exist('fcn_AVAR_avarRandomWalk','file')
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
goalText = sprintf('%s: noise, drift, and how long to keep learning', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The true error at every iteration, from the saved files
savedResults = load('20250209_InDrift0p0_OutWhite0p0004.mat');
errorNoDrift = savedResults.data.true_error_mse;
numIterations = numel(errorNoDrift);
numDrifts = numel(driftSizes);
errorWithDrift = zeros(numIterations, numDrifts);
growthStart = zeros(1, numDrifts);
allanVariance = cell(1, numDrifts);
bestInterval = zeros(1, numDrifts);
for ith_drift = 1:numDrifts
	savedResults = load(sprintf('20250209_InDrift%s_OutWhite0p0004.mat', driftLabels{ith_drift}));
	errorWithDrift(:,ith_drift) = savedResults.data.true_error_mse;

	% Where the error starts to grow: the last iteration before it stays
	% above riseShown times its lowest value
	lowestError = min(errorWithDrift(:,ith_drift));
	growthStart(ith_drift) = find(errorWithDrift(:,ith_drift) <= riseShown*lowestError, 1, 'last');

	% The Allan variance of the tracking error plus that of the drift, as
	% in the study's plot script, averaged over the samples of the task
	savedResults = load(sprintf('20250210_InDrift%s_OutWhite0p0004_AVAR.mat', driftLabels{ith_drift}));
	intervals = savedResults.data.list_of_correlation_intervals;
	driftVariance = fcn_AVAR_avarRandomWalk(driftSizes(ith_drift), intervals/samplingFrequency);
	allanVariance{ith_drift} = mean(savedResults.data.vec_tracking_avar(:,2:end), 2) + driftVariance;
	[~, lowestIndex] = min(allanVariance{ith_drift});
	bestInterval(ith_drift) = intervals(lowestIndex);
end
clear savedResults

% What the drawing function needs, in one structure
sceneData.ErrorNoDrift = errorNoDrift;
sceneData.ErrorWithDrift = errorWithDrift;
sceneData.DriftSizes = driftSizes;
sceneData.GrowthStart = growthStart;
sceneData.Intervals = intervals;
sceneData.AllanVariance = allanVariance;
sceneData.BestInterval = bestInterval;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again. Panels 4
% and 5 have one step per drift size.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): the controller now measures with noise, and the reference drifts. How long should it learn?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): noise only. The error falls, then stays at a floor: the noise is learned too'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: with a small drift (%.2f), the error falls the same way, then grows', driftSizes(1))}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: with more drift, it grows sooner. Triangles: the error stays above %.1f times its lowest value', riseShown)}, ...
	numDrifts, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: the Allan variance falls while averaging over more iterations removes noise, then rises with the drift'}, ...
	numDrifts, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): more drift, less time to learn: lowest Allan variance at %s iterations.', ...
	fcn_INTERNAL_listNumbers(bestInterval)); ...
	sprintf('Notice: the errors grow after iterations %s, in the same order.', fcn_INTERNAL_listNumbers(growthStart)); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_AnalysisOfILC_demoPanels(panels, Goal=goalText, FigureTag='script_demo_AnalysisOfILC_whenToReset', StartPanel=startPanel);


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

%% fcn_INTERNAL_listNumbers
function listText = fcn_INTERNAL_listNumbers(numbers)
% Whole numbers as text: "32, 16 and 8"
numberTexts = arrayfun(@(value) sprintf('%.0f', value), numbers, 'UniformOutput', false);
listText = [strjoin(numberTexts(1:end-1), ', ') ' and ' numberTexts{end}];
end % Ends fcn_INTERNAL_listNumbers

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
% Draws the scene up to a stage (1 the empty plot, 2 the error with noise
% only, 3 with the smallest drift, 4 with each drift, 5 and 6 the Allan
% variance) into cleared axes. At stages 4 and 5, stepIndex is how many
% drift sizes are shown.
stepLines = {};
lineColors = [0 0.35 0.75; 0.85 0.4 0.1; 0.5 0.2 0.6];
grid(demoAxes,'on');
set(demoAxes,'XScale','log','YScale','log');

if stage <= 4
	xlim(demoAxes,[1 1e5]);
	ylim(demoAxes,[1e-3 1e2]);
	xlabel(demoAxes,'iteration number');
	ylabel(demoAxes,'true mean squared error (unit^2)');
	if stage >= 2
		plot(demoAxes, 1:numel(sceneData.ErrorNoDrift), sceneData.ErrorNoDrift, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 3, ...
			'DisplayName', 'Noise only');
	end
	if 3 == stage
		numShown = 1;
	elseif 4 == stage
		numShown = stepIndex;
	else
		numShown = 0;
	end
	for ith_drift = 1:numShown
		plot(demoAxes, 1:size(sceneData.ErrorWithDrift,1), sceneData.ErrorWithDrift(:,ith_drift), '-', ...
			'Color', lineColors(ith_drift,:), 'LineWidth', 2, 'DisplayName', sprintf('Drift %.2f', sceneData.DriftSizes(ith_drift)));
		if 4 == stage
			growthStart = sceneData.GrowthStart(ith_drift);
			plot(demoAxes, growthStart, sceneData.ErrorWithDrift(growthStart,ith_drift), 'v', 'MarkerSize', 10, ...
				'MarkerFaceColor', lineColors(ith_drift,:), 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
		end
	end
	if 4 == stage
		stepLines = {sprintf('Drift %.2f: the error grows after iteration %.0f', ...
			sceneData.DriftSizes(numShown), sceneData.GrowthStart(numShown))};
	end
	if stage >= 2
		legend(demoAxes);
	end
else
	xlim(demoAxes,[1 1e5]);
	ylim(demoAxes,[1e-4 1e1]);
	xlabel(demoAxes,'correlation interval (iterations averaged)');
	ylabel(demoAxes,'Allan variance (unit^2)');
	if 5 == stage
		numShown = stepIndex;
	else
		numShown = numel(sceneData.DriftSizes);
	end
	for ith_drift = 1:numShown
		plot(demoAxes, sceneData.Intervals, sceneData.AllanVariance{ith_drift}, '.-', 'Color', lineColors(ith_drift,:), ...
			'LineWidth', 2, 'MarkerSize', 14, 'DisplayName', sprintf('Drift %.2f', sceneData.DriftSizes(ith_drift)));
		isBest = sceneData.Intervals == sceneData.BestInterval(ith_drift);
		plot(demoAxes, sceneData.Intervals(isBest), sceneData.AllanVariance{ith_drift}(isBest), 'p', 'MarkerSize', 16, ...
			'MarkerFaceColor', lineColors(ith_drift,:), 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
	end
	if 5 == stage
		stepLines = {sprintf('Drift %.2f: lowest at %.0f iterations (the star)', ...
			sceneData.DriftSizes(numShown), sceneData.BestInterval(numShown))};
	end
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene
