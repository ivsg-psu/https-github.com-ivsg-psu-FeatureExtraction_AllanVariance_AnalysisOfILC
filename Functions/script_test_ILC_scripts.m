%% script_test_ILC_scripts
% Quick test of the 5 ILC simulation scripts in this folder. Each one is read
% as text, its long run is shortened (fewer iterations, runs and samples), and
% its results are checked against known answers. The scripts are not changed.
% The whole test takes well under a minute.
%
% How to run: first run script_demo_AnalysisOfILC from the repo root (it
% puts the folders and the AllanVarianceClassLibrary functions on the
% path), then type
%       script_test_ILC_scripts
% It ends with ALL CASES PASSED, or stops at the first failure.
%
% The fcn_AVAR_ functions are not tested here: their home, and the place for
% their tests, is the AllanVarianceClassLibrary repo.
%
% This script was written on 2026_12_24, drafted with Claude
% Questions or comments? sbrennan@psu.edu

%% REVISION HISTORY:
% 2026_12_24, drafted with Claude
% - In script_test_ILC_scripts
%   % * Wrote the test (W005), with the skipped reset as its BUG case (W002)
%
% 2026_12_25, drafted with Claude
% - In script_test_ILC_scripts
%   % * How to run: the demo script comes first, since four fcn_AVAR_
%   %   functions now come from AllanVarianceClassLibrary (W004)

%% TO-DO:
% (none)

%% Set up the workspace
close all

%% Code demos start here
% DEMO cases: 1XXXX
% (none: the scripts themselves are the demos)

%% Test cases start here
% TEST cases: 2XXXX

%% TEST case 20001: without noise or drift, learning removes the error
fprintf(1,'Case 20001: no noise, no drift\n');
noNoise = fcn_INTERNAL_runShortened('script_classicalILC_InZeroDrift_OutZeroNoise', ...
    {}, {'error_mse'});

% The first iteration has not learned yet, so its error does not depend on the
% learning gain. 0.0776418 is also the first value in the saved MSE data files.
assert(isequal(size(noNoise.error_mse),[20 4]));
assert(all(abs(noNoise.error_mse(1,:) - 0.0776418) < 1e-6));

% With the smallest gain (0.5), every iteration is better than the one before
assert(all(diff(noNoise.error_mse(:,1)) < 0));
assert(noNoise.error_mse(end,1) < 1e-3*noNoise.error_mse(1,1));

%% TEST case 20002: with white noise, the error falls to a floor
fprintf(1,'Case 20002: white noise, no drift\n');
whiteNoise = fcn_INTERNAL_runShortened('script_classicalILC_InZeroDrift_OutWhiteNoise', ...
    {}, {'true_error_mse','error_mse'});

% The first input holds no noise yet, so the first true error is the same as
% without noise. Later the noise that was learned keeps the error above zero.
assert(isequal(whiteNoise.true_error_mse(1,:), noNoise.error_mse(1,:)));
assert(whiteNoise.true_error_mse(end,1) < whiteNoise.true_error_mse(1,1));
assert(whiteNoise.true_error_mse(end,1) > noNoise.error_mse(end,1));

%% TEST case 20003: the MSE and AVAR scripts simulate the same thing
fprintf(1,'Case 20003: drift, MSE script against AVAR script\n');
shortRun = {'number_of_iterations = 2^15;','number_of_iterations = 2^8;'; ...
    'number_of_runs = 100;','number_of_runs = 1;'; ...
    '= 100*(2*pi*','= 5*(2*pi*'};
shortAvar = {'number_of_iterations = 2^16;','number_of_iterations = 2^8;'; ...
    '= 100*(2*pi*','= 5*(2*pi*'};
mseResults  = fcn_INTERNAL_runShortened('script_classicalILC_InDrift_OutWhiteNoise_MSE', ...
    shortRun, {'true_error_mse','tracking_error_mse'});
avarResults = fcn_INTERNAL_runShortened('script_classicalILC_InDrift_OutWhiteNoise_AVAR', ...
    shortAvar, {'true_error_mse','tracking_error_mse','vec_tracking_avar','list_of_correlation_intervals'});

% Same settings and same random numbers, so the results are equal to the bit
assert(isequal(mseResults.true_error_mse, avarResults.true_error_mse));
assert(isequal(mseResults.tracking_error_mse, avarResults.tracking_error_mse));
assert(isequal(avarResults.list_of_correlation_intervals, 2.^(0:6)'));
assert(size(avarResults.vec_tracking_avar,1)==7);
assert(all(isfinite(avarResults.vec_tracking_avar) & avarResults.vec_tracking_avar>=0,'all'));

%% TEST case 20004: flag_save_data writes the file, and never overwrites one
fprintf(1,'Case 20004: saving the results\n');
% For automatic testing only: a file name in the temporary folder
temporaryFile = [tempname '.mat'];
saveRun = [shortRun; {'flag_save_data = 0;','flag_save_data = 1;'; ...
    '"InDrift0p02_OutWhite0p0004.mat"',['"' temporaryFile '"']}];
fcn_INTERNAL_runShortened('script_classicalILC_InDrift_OutWhiteNoise_MSE', ...
    saveRun, {'true_error_mse'});
saved = load(temporaryFile);
assert(isequal(saved.data.true_error_mse, mseResults.true_error_mse));
assert(isequal(saved.data.number_of_iterations, 2^8));

flagStopped = false;
try
    fcn_INTERNAL_runShortened('script_classicalILC_InDrift_OutWhiteNoise_MSE', ...
        saveRun, {'true_error_mse'});
catch ME
    flagStopped = contains(ME.message,'never overwritten');
end
assert(flagStopped);
delete(temporaryFile) % made by this case, a few lines up

%% Fast mode tests
% FAST cases: 8XXXX
% (none: the scripts have no fast mode)

%% BUG cases
% BUG cases: 9XXXX

%% BUG case 90001: the iteration at a reset was skipped, so its error stayed 0
fprintf(1,'Case 90001: reset ILC, the iteration at a reset\n');
initRun = [shortRun; {'flag_reset_input = 1;','flag_reset_input = 2;'}];
prevReset = fcn_INTERNAL_runShortened('script_resetILC_InDrift_OutWhiteNoise', ...
    shortRun, {'true_error_mse','tracking_error_mse'});
initReset = fcn_INTERNAL_runShortened('script_resetILC_InDrift_OutWhiteNoise', ...
    initRun, {'true_error_mse','tracking_error_mse'});

% No iteration is left out
assert(all(prevReset.true_error_mse>0) && all(prevReset.tracking_error_mse>0));
assert(all(initReset.true_error_mse>0) && all(initReset.tracking_error_mse>0));

% The true error depends only on the input. At the reset (iteration 129) the
% previous input gives the error of iteration 128 again, and the reference
% input gives the error of iteration 1 again.
assert(isequal(prevReset.true_error_mse(129), prevReset.true_error_mse(128)));
assert(isequal(initReset.true_error_mse(129), initReset.true_error_mse(1)));

% Before the first reset, the two ways to reset are the same
assert(isequal(prevReset.true_error_mse(1:128), initReset.true_error_mse(1:128)));

%% Fail conditions
if 1==0
    % (none)
end

%% Finish
fprintf(1,'ALL CASES PASSED\n');

%% Functions follow
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Functions

%% fcn_INTERNAL_runShortened
function results = fcn_INTERNAL_runShortened(scriptName, replacements, resultNames)
% Runs a script from its text, inside this function, after replacing some of
% its settings. The caller's variables and figures are left alone.
%   scriptName:   name of the script, without .m
%   replacements: N x 2 cell array, {old text, new text}; each old text must
%                 be there exactly once, so a changed script is noticed
%   resultNames:  names of the script's variables to return, as fields

scriptFile = which(scriptName);
if isempty(scriptFile)
    error('%s is not on the path. Run script_demo_AnalysisOfILC first.', scriptName);
end
fid = fopen(scriptFile,'r','n','UTF-8');
scriptText = fread(fid,'*char')';
fclose(fid);

% Leave out the 3 lines that would clear this function and close every figure
standardLines = {'clearvars',''; 'close all',''; 'clc',''};
replacements = [standardLines; replacements];
for ithReplacement = 1:size(replacements,1)
    oldText = replacements{ithReplacement,1};
    if 1~=count(scriptText,oldText)
        error('"%s" should be in %s exactly once.', oldText, scriptName);
    end
    scriptText = strrep(scriptText,oldText,replacements{ithReplacement,2});
end

% Have the script put its results into one structure
results = struct;
for ithResult = 1:numel(resultNames)
    scriptText = sprintf('%s\nresults.%s = %s;', scriptText, resultNames{ithResult}, resultNames{ithResult});
end

figuresBefore = findall(groot,'Type','figure');
closeNewFigures = onCleanup(@() close(setdiff(findall(groot,'Type','figure'),figuresBefore)));
eval(scriptText);
clear closeNewFigures
end % Ends fcn_INTERNAL_runShortened
