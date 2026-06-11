%% example_explore_parameters.m
% =========================================================================
% Example driver for the adaptive VMD parameter exploration tool
% (vmd_adaptive_explorer.m, the auxiliary analysis script referenced in
% Text S2 of the manuscript).
%
% Workflow:
%   multi-station ACF files -> adaptive VMD decomposition within an
%   analysis band -> four target-band-free metrics over a K x alpha grid
%   -> recommended (K, alpha) starting point + cross-station stability
%   of the data-located mode centers (cf. Fig. 8a of the manuscript).
%
% Expected folder layout (everything inside examples/):
%
%   examples/
%     example_explore_parameters.m   % this script
%     vmd_adaptive_explorer.m        % exploration tool (or put it in ../tools)
%     data/daily/ZZ_ALxxx-ALxxx.txt  % single-station ACF files,
%                                    %   >= 3 stations recommended
%
% The cross-station stability metric needs at least 2 (ideally >= 3)
% stations; with a single station the score is driven by mode separation
% and reconstruction only.
%
% Outputs are written to examples/output/.
%
% Author : Bingfei Chu
% Version: 2026.06
% =========================================================================

clc; close all;

%% ------------------------------------------------------------------------
%  Path setup (all paths are relative to this script)
%  ------------------------------------------------------------------------
example_dir = fileparts(mfilename('fullpath'));
repo_root   = fileparts(example_dir);              % examples/ 的上一级即仓库根目录
addpath(genpath(fullfile(repo_root, 'src')));
addpath(fullfile(repo_root, 'tools'));
addpath(example_dir);

daily_dir = fullfile(example_dir, 'data', 'daily');
assert(isfolder(daily_dir), ...
    ['ACF data directory not found: %s\n', ...
     'Place the single-station ACF files (ZZ_ALxxx-ALxxx.txt) in ', ...
     'examples/data/daily/.'], daily_dir);

out_dir = fullfile(example_dir, 'output');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

fs = 50.0;                       % sampling rate of the ACFs (Hz)

%% ------------------------------------------------------------------------
%  Auto-scan available station IDs (or specify station_ids manually)
%  ------------------------------------------------------------------------
files = dir(fullfile(daily_dir, 'ZZ_AL*-AL*.txt'));
ids = [];
for kk = 1:numel(files)
    tok = regexp(files(kk).name, '^ZZ_AL(\d+)-AL(\d+)\.txt$', 'tokens');
    if ~isempty(tok) && strcmp(tok{1}{1}, tok{1}{2})
        ids(end+1) = str2double(tok{1}{1}); %#ok<SAGROW>
    end
end
station_ids = sort(unique(ids));
fprintf('Found %d single-station ACF files in %s\n', ...
        numel(station_ids), daily_dir);
assert(~isempty(station_ids), 'No ZZ_ALxxx-ALxxx.txt files found.');

if numel(station_ids) < 3
    warning(['Fewer than 3 stations found. The cross-station stability ', ...
             'metric will be unreliable; the recommendation will rely on ', ...
             'separation and reconstruction only.']);
end


%% ------------------------------------------------------------------------
%  Run the exploration
%  ------------------------------------------------------------------------

out = vmd_adaptive_explorer(daily_dir, station_ids, fs, ...
    'AnalysisBand', [1 4], ...
    'K_list',       [2 3 4 5], ...
    'Alpha_list',   [500 1000 2000 4000], ...
    'MuteEnd',      3.0, ...
    'TaperLen',     2.0, ...
    'EmptyModeThr', 0.01, ...
    'Weights',      [1 1 1], ...      % [separation stability reconstruction]
    'SaveDir',      out_dir, ...
    'Plot',         true, ...
    'Verbose',      true);

%% ------------------------------------------------------------------------
%  Results
%  ------------------------------------------------------------------------
fprintf('\n========== Adaptive parameter exploration result ==========\n');
fprintf('  Recommended K     : %d\n', out.best_K);
fprintf('  Recommended alpha : %g\n', out.best_alpha);
fprintf('  Composite score   : %.3f\n', out.best_score);
fprintf('===========================================================\n');
fprintf('Note: the "recommendation" is a decomposition-quality starting point.\n');
fprintf('      If the dominant centers are stable across several K, that\n');
fprintf('      stability is itself more convincing than any single optimal K\n');
fprintf('      (see the second output figure and Fig. S6 of the manuscript).\n');

save(fullfile(out_dir, 'explorer_results.mat'), 'out');
fprintf('\nResults saved to: %s\n', fullfile(out_dir, 'explorer_results.mat'));