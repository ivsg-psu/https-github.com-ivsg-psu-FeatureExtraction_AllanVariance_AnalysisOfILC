%% script_demo_AnalysisOfILC_resetLearning
% Demo: when the reference drifts, taking the drift out every 128
% iterations keeps the error low. The controller can go on from its last
% input ("Prev-reset"), or start again from the reference ("Init-reset").
%
% DRAFT, 2026-12-25: not yet seen by Sean Brennan.
%
% How to run: first run script_demo_AnalysisOfILC from the repo root (it
% puts this repo's folders on the path), then either choose this demo from
% its menu, or type:
%       script_demo_AnalysisOfILC_resetLearning
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_AnalysisOfILC_resetLearning
%
% It shows its work as panels in one figure, played by
% fcn_AnalysisOfILC_demoPanels: the text at the top narrates each panel,
% and the buttons along the bottom go back and forward, pause, and change
% speed. It prints nothing to the Command Window. It ends when the reader
% presses Close (or q, or Escape) or closes the figure.
%
% It draws the saved results in Data (see Data/README_DATA.md). Its
% Prev-reset results are those of 2026-12-25, made after the reset script
% was corrected (Documents/Documentation_AnalysisOfILC_resetFix.md).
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
secondsPerStep = 3;      % how long each step shows while playing
resetEvery = 128;        % iterations between resets, as in the study script
closeUp = [120 150];     % the iterations shown around the first reset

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
goalText = sprintf('%s: two ways to reset, and what each one costs', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The true error at every iteration, from the saved files: drift 0.02,
% noise 0.0004, average of many runs
savedResults = load('20250209_InDrift0p02_OutWhite0p0004.mat');
errorClassical = savedResults.data.true_error_mse;
savedResults = load('20261225_InDrift0p02_OutWhite0p0004_Reset.mat');
errorPrevReset = savedResults.data.true_error_mse;
savedResults = load('20250219_InDrift0p02_OutWhite0p0004_Reset2.mat');
errorInitReset = savedResults.data.true_error_mse;
clear savedResults

% How much each way costs: the average over all iterations, and at the end
firstReset = resetEvery + 1;
averageErrors = [mean(errorClassical) mean(errorPrevReset) mean(errorInitReset)];
jumpInitReset = errorInitReset(firstReset)/errorInitReset(firstReset-1);

% What the drawing function needs, in one structure
sceneData.ErrorClassical = errorClassical;
sceneData.ErrorPrevReset = errorPrevReset;
sceneData.ErrorInitReset = errorInitReset;
sceneData.AverageErrors = averageErrors;
sceneData.CloseUp = closeUp;
sceneData.FirstReset = firstReset;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): keep the error low although the reference drifts, by resetting now and then'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): without a reset, the error grows from %.4f to %.2f over %.0f iterations', ...
	min(errorClassical), errorClassical(end), numel(errorClassical))}, 1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: the drift is taken out every %.0f iterations, and the controller starts again from the reference', resetEvery)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: the same resets, but the controller goes on from its last input'}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: a close-up of the first reset. Starting again makes the error %.0f times larger, for a few iterations', jumpInitReset)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: the error averaged over all iterations'}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 7 (summary): on average, a reset cut the error about %.0f times.', averageErrors(1)/averageErrors(2)); ...
	sprintf('Notice: going on from the last input is best: %.0f%% less error than starting again.', 100*(1-averageErrors(2)/averageErrors(3))); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_AnalysisOfILC_demoPanels(panels, Goal=goalText, FigureTag='script_demo_AnalysisOfILC_resetLearning', StartPanel=startPanel);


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

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_AnalysisOfILC_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage)
% Draws the scene up to a stage (1 the empty plot, 2 without a reset, 3
% Init-reset, 4 Prev-reset, 5 a close-up of the first reset, 6 the average
% errors as bars) into cleared axes.
stepLines = {};
colorClassical = [0.5 0.5 0.5];
colorInit = [0.85 0.4 0.1];
colorPrev = [0 0.35 0.75];
grid(demoAxes,'on');

if stage <= 5
	iterations = 1:numel(sceneData.ErrorClassical);
	if 5 == stage
		iterations = sceneData.CloseUp(1):sceneData.CloseUp(2);
		xlim(demoAxes, sceneData.CloseUp);
		lineStyle = '.-';
	else
		set(demoAxes,'XScale','log');
		xlim(demoAxes,[1 1e5]);
		lineStyle = '-';
	end
	set(demoAxes,'YScale','log');
	ylim(demoAxes,[5e-3 1]);
	xlabel(demoAxes,'iteration number');
	ylabel(demoAxes,'true mean squared error (unit^2)');
	if stage >= 2
		plot(demoAxes, iterations, sceneData.ErrorClassical(iterations), lineStyle, 'Color', colorClassical, 'LineWidth', 3, ...
			'MarkerSize', 14, 'DisplayName', 'No reset (classical)');
	end
	if stage >= 3
		plot(demoAxes, iterations, sceneData.ErrorInitReset(iterations), lineStyle, 'Color', colorInit, 'LineWidth', 1.5, ...
			'MarkerSize', 14, 'DisplayName', 'Init-reset: start again');
	end
	if stage >= 4
		plot(demoAxes, iterations, sceneData.ErrorPrevReset(iterations), lineStyle, 'Color', colorPrev, 'LineWidth', 1.5, ...
			'MarkerSize', 14, 'DisplayName', 'Prev-reset: go on');
	end
	if 5 == stage
		xline(demoAxes, sceneData.FirstReset, 'k--', 'reset', 'HandleVisibility', 'off');
	end
	if stage >= 2
		legend(demoAxes);
	end
else
	barColors = [colorClassical; colorInit; colorPrev];
	barValues = sceneData.AverageErrors([1 3 2]);
	for ith_bar = 1:3
		bar(demoAxes, ith_bar, barValues(ith_bar), 0.6, 'FaceColor', barColors(ith_bar,:));
		text(demoAxes, ith_bar, barValues(ith_bar), sprintf('%.4f', barValues(ith_bar)), ...
			'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
	end
	xlim(demoAxes,[0.4 3.6]);
	ylim(demoAxes,[0 1.15*max(barValues)]);
	set(demoAxes,'XTick',1:3,'XTickLabel',{'No reset','Init-reset','Prev-reset'});
	ylabel(demoAxes,'average true mean squared error (unit^2)');
end
end % Ends fcn_INTERNAL_drawScene
