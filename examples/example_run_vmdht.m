%% example_run_vmdht.m
% =========================================================================
% Minimal working examples of the VMD-HT dv/v workflow
%
% This script demonstrates the VMD-HT method on two data sets:
%
%   Example 1 (synthetic): a 2-D finite-difference coda pair whose current
%       waveform differs from the reference by a spatially uniform +0.05%
%       velocity increase. VMD-HT estimates dv/v in the 18-35 s coda
%       window, and the result is compared against the ground truth.
%
%   Example 2 (real data): daily ambient-noise autocorrelation functions
%       (ACFs) at station AL201 across the Anninghe fault zone, southwest
%       China (data from Sun et al., 2025, Natl. Sci. Rev.). VMD-HT
%       measures daily dv/v at 1-2 Hz in the 30-60 s lag window relative
%       to the all-day stacked reference, and the time series is plotted.
%
% Expected folder layout (everything inside examples/):
%
%   examples/
%     example_run_vmdht.m       % this script
%     dvv_vmd_hht.m             % VMD-HT core function (and dependencies)
%     synth_example.mat         % synthetic pair: seismo_base, seismo_monitor,
%                               %   time_axis, DELTAT, DVV_TRUE
%     ZZ_AL201-AL201.txt        % daily ACFs at AL201 ("Year: , Day:" blocks)
%
% All figures and results are written to examples/output/.
%
% Reference:
%   Chu, B., et al. (2026). Data-adaptive frequency partitioning for
%   coda-wave interferometry using variational mode decomposition and the
%   Hilbert transform. [Journal], doi: [DOI].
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

out_dir = fullfile(example_dir, 'output');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

fprintf('==========================================================\n');
fprintf('  VMD-HT examples: synthetic benchmark + station AL201\n');
fprintf('==========================================================\n\n');

%% ========================================================================
%  EXAMPLE 1 -- Synthetic coda with a known +0.05% perturbation
%  ========================================================================
fprintf('--- Example 1: synthetic coda (ground truth dv/v = +0.05%%) ---\n');

% --- Locate the synthetic data file -------------------------------------
synth_list = dir(fullfile(example_dir, 'synth*.mat'));
assert(~isempty(synth_list), ...
    'Synthetic data file (synth*.mat) not found in %s', example_dir);
synth_file = fullfile(example_dir, synth_list(1).name);
S = load(synth_file);   % seismo_base, seismo_monitor, time_axis, DELTAT, DVV_TRUE

fs_syn       = 1.0 / S.DELTAT;          % sampling rate (Hz)
dvv_true_pct = S.DVV_TRUE * 100;        % ground truth in percent

% --- VMD-HT parameters (synthetic configuration) ------------------------
syn.freq_band      = [0.5, 8.0];        % analysis band (Hz)
syn.lag_band       = [18.0, 35.0];      % coda window (s)
syn.K              = 5;                 % number of VMD modes
syn.alpha          = 1000;              % VMD bandwidth penalty
syn.n_cycles       = 3.0;               % phase-smoothing window (cycles)
syn.amp_percentile = 5.0;               % low-amplitude rejection (%)
syn.sigma_clip     = 3.0;               % MAD-based outlier clipping
syn.dvv_abs_max    = 2.0;               % physical |dv/v| bound (%)
syn.coherency_min  = 0.65;              % coherency threshold C_min

% --- Run VMD-HT ----------------------------------------------------------
res_syn = dvv_vmd_hht(S.seismo_base, S.seismo_monitor, fs_syn, S.time_axis, ...
    'FreqBand',      syn.freq_band, ...
    'LagBand',       syn.lag_band, ...
    'K',             syn.K, ...
    'Alpha',         syn.alpha, ...
    'NCycles',       syn.n_cycles, ...
    'AmpPercentile', syn.amp_percentile, ...
    'SigmaClip',     syn.sigma_clip, ...
    'DvvAbsMax',     syn.dvv_abs_max, ...
    'CoherencyMin',  syn.coherency_min, ...
    'Mode',          'coda', ...
    'Verbose',       false);

dvv_est = res_syn.dvv;                       % fused estimate (%)
err_abs = abs(dvv_est - dvv_true_pct);       % absolute error (%)

fprintf('  Ground truth : %+.5f %%\n', dvv_true_pct);
fprintf('  VMD-HT       : %+.5f %%\n', dvv_est);
fprintf('  Abs. error   : %.5f %%   (%.2f%% of the imposed change)\n\n', ...
        err_abs, 100 * err_abs / abs(dvv_true_pct));

% --- Collect per-mode scalars for plotting -------------------------------
n_valid = numel(res_syn.valid_imfs);
mode_fc  = arrayfun(@(r) r.f_c,    res_syn.valid_imfs);
mode_dvv = arrayfun(@(r) r.dvv,    res_syn.valid_imfs);
mode_en  = arrayfun(@(r) r.energy, res_syn.valid_imfs);
mode_w   = mode_en / sum(mode_en);           % energy weights (sum to 1)

% Sort modes by center frequency (low to high) for display
[mode_fc, isort] = sort(mode_fc);
mode_dvv = mode_dvv(isort);
mode_w   = mode_w(isort);

% --- Figure 1: per-mode estimates, fused result, and ground truth --------
fig1 = figure('Color', 'w', 'Position', [80, 80, 760, 420], ...
              'Name', 'Example 1: synthetic benchmark');
hold on;

yline(dvv_true_pct, '--k', 'LineWidth', 1.3, ...
      'DisplayName', sprintf('Ground truth (%+.5f%%)', dvv_true_pct));

% Per-mode scalar dv/v, marker size scaled by energy weight
for m = 1:n_valid
    ms = 6 + 14 * mode_w(m) / max(mode_w);
    plot(mode_fc(m), mode_dvv(m), 'o', ...
         'MarkerFaceColor', [0.20 0.50 0.75], 'MarkerEdgeColor', 'w', ...
         'MarkerSize', ms, 'HandleVisibility', 'off');
    text(mode_fc(m), mode_dvv(m), sprintf('   %.1f%%', 100 * mode_w(m)), ...
         'FontSize', 8, 'Color', [0.35 0.35 0.40], ...
         'VerticalAlignment', 'middle');
end
plot(NaN, NaN, 'o', 'MarkerFaceColor', [0.20 0.50 0.75], ...
     'MarkerEdgeColor', 'w', 'MarkerSize', 8, ...
     'DisplayName', 'Per-mode dv/v (marker size \propto energy weight)');

% Fused estimate as a horizontal reference across the band
yline(dvv_est, '-', 'Color', [0.70 0.23 0.28], 'LineWidth', 1.6, ...
      'DisplayName', sprintf('VMD-HT fused (%+.5f%%, err %.5f%%)', ...
                             dvv_est, err_abs));

xlabel('Mode center frequency (Hz)', 'FontWeight', 'bold');
ylabel('dv/v (%)', 'FontWeight', 'bold');
title(sprintf(['Synthetic benchmark: uniform +%.2f%% perturbation\n', ...
               'coda window %.0f-%.0f s,  K = %d,  \\alpha = %d'], ...
              dvv_true_pct, syn.lag_band(1), syn.lag_band(2), ...
              syn.K, syn.alpha));
legend('Location', 'best', 'FontSize', 9);
grid on; box on;

exportgraphics(fig1, fullfile(out_dir, 'example1_synthetic.png'), ...
               'Resolution', 300);

%% ========================================================================
%  EXAMPLE 2 -- Real data: daily dv/v at station AL201 (Anninghe fault)
%  ========================================================================
fprintf('--- Example 2: station AL201, daily ACFs, 1-2 Hz ---\n');

% --- Data file ------------------------------------------------------------
acf_file = fullfile(example_dir, 'ZZ_AL201-AL201.txt');
assert(isfile(acf_file), 'ACF data file not found: %s', acf_file);

fs_acf = 50.0;                           % sampling rate of the ACFs (Hz)

% --- VMD-HT parameters (real-data configuration) -------------------------
re.freq_band      = [1.0, 2.0];          % analysis band (Hz)
re.lag_band       = [30.0, 60.0];        % coda lag window (s)
re.mute_end       = 3.0;                 % mute around zero lag (s)
re.taper_len      = 2.0;                 % cosine taper length (s)
re.K              = 5;                   % number of VMD modes
re.alpha          = 1000;                % VMD bandwidth penalty
re.n_cycles       = 40.0;                % phase-smoothing window (cycles)
re.amp_percentile = 2.0;                 % low-amplitude rejection (%)
re.sigma_clip     = 3.0;                 % MAD-based outlier clipping
re.dvv_abs_max    = 3.0;                 % physical |dv/v| bound (%)
re.coherency_min  = 0.80;                % coherency threshold C_min

% --- Read the daily ACFs --------------------------------------------------
records = read_acf_blocks(acf_file);
n_days  = numel(records);
N_pts   = numel(records(1).trace);
T_max   = (N_pts - 1) / 2 / fs_acf;
t_full  = linspace(-T_max, T_max, N_pts);
mask_pos = t_full >= 0;
lags    = t_full(mask_pos);

% Build the positive-lag waveform matrix
traces = zeros(n_days, sum(mask_pos));
years  = zeros(n_days, 1);
jdays  = zeros(n_days, 1);
for i = 1:n_days
    tr = records(i).trace;
    n  = min(numel(tr), N_pts);
    full_trace      = zeros(1, N_pts);
    full_trace(1:n) = tr(1:n);
    traces(i, :)    = full_trace(mask_pos);
    years(i)        = records(i).year;
    jdays(i)        = records(i).day;
end

% Reference ACF: all-day mean, peak-normalized
ref = mean(traces, 1);
ref = ref / (max(abs(ref)) + eps);

% Per-day peak normalization
for i = 1:n_days
    traces(i, :) = traces(i, :) / (max(abs(traces(i, :))) + eps);
end

dates = datetime(years, 1, 1) + days(jdays - 1);

fprintf('  Loaded %d daily ACFs (%s to %s), positive lag 0-%.0f s\n', ...
        n_days, datestr(dates(1), 'yyyy-mm-dd'), ...
        datestr(dates(end), 'yyyy-mm-dd'), T_max);

% --- Daily VMD-HT measurements -------------------------------------------
dvv_daily = NaN(n_days, 1);
coh_daily = NaN(n_days, 1);

t_start = tic;
for i = 1:n_days
    try
        res = dvv_vmd_hht(ref, traces(i, :), fs_acf, lags, ...
            'FreqBand',      re.freq_band, ...
            'LagBand',       re.lag_band, ...
            'K',             re.K, ...
            'Alpha',         re.alpha, ...
            'NCycles',       re.n_cycles, ...
            'AmpPercentile', re.amp_percentile, ...
            'SigmaClip',     re.sigma_clip, ...
            'DvvAbsMax',     re.dvv_abs_max, ...
            'CoherencyMin',  re.coherency_min, ...
            'Mode',          'acf', ...
            'MuteEnd',       re.mute_end, ...
            'TaperLen',      re.taper_len, ...
            'Verbose',       false);
        dvv_daily(i) = res.dvv;
        if res.n_valid > 0
            coh_daily(i) = max(arrayfun(@(r) r.coherency, res.valid_imfs));
        end
    catch
        % Failed windows are kept as NaN (treated as missing measurements)
    end

    if mod(i, 10) == 0 || i == n_days
        fprintf('  [%3d/%3d]  dv/v = %+8.5f %%   (%.0f s elapsed)\n', ...
                i, n_days, dvv_daily(i), toc(t_start));
    end
end

ok = isfinite(dvv_daily);
fprintf('  Valid days  : %d / %d\n', sum(ok), n_days);
fprintf('  Mean dv/v   : %+.5f %%\n', mean(dvv_daily(ok)));
fprintf('  Std  dv/v   : %.5f %%\n\n', std(dvv_daily(ok)));

% --- Figure 2: daily dv/v time series ------------------------------------
fig2 = figure('Color', 'w', 'Position', [120, 120, 900, 380], ...
              'Name', 'Example 2: AL201 daily dv/v');
hold on;

plot(dates, dvv_daily, 'o-', 'Color', [0.20 0.50 0.75], ...
     'MarkerFaceColor', [0.20 0.50 0.75], 'MarkerSize', 3.5, ...
     'LineWidth', 1.1, ...
     'DisplayName', sprintf('VMD-HT  (mean %+.4f%%, \\sigma %.4f%%, N = %d)', ...
                            mean(dvv_daily(ok)), std(dvv_daily(ok)), sum(ok)));
yline(0, '--', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off');

xlabel('Date', 'FontWeight', 'bold');
ylabel('dv/v (%)', 'FontWeight', 'bold');
title(sprintf(['Station AL201, Anninghe fault zone -- daily dv/v from ', ...
               'ACF coda\n%.1f-%.1f Hz,  %.0f-%.0f s lag window,  ', ...
               'K = %d,  C_{min} = %.2f'], ...
              re.freq_band(1), re.freq_band(2), ...
              re.lag_band(1), re.lag_band(2), re.K, re.coherency_min));
legend('Location', 'best', 'FontSize', 9);
grid on; box on;

exportgraphics(fig2, fullfile(out_dir, 'example2_AL201_timeseries.png'), ...
               'Resolution', 300);

%% ------------------------------------------------------------------------
%  Save numerical results
%  ------------------------------------------------------------------------
save(fullfile(out_dir, 'example_results.mat'), ...
     'dvv_true_pct', 'dvv_est', 'err_abs', ...           % Example 1
     'mode_fc', 'mode_dvv', 'mode_w', 'syn', ...
     'dates', 'dvv_daily', 'coh_daily', 're', 'lags');   % Example 2

fprintf('All done. Figures and results saved to:\n  %s\n', out_dir);

%% ========================================================================
%  Local functions
%  ========================================================================
function records = read_acf_blocks(path)
% READ_ACF_BLOCKS  Parse daily ACF text file organized in blocks:
%   "Year: YYYY, Day: DDD" header followed by one amplitude per line,
%   with blocks separated by blank lines.

    records        = struct('year', {}, 'day', {}, 'trace', {});
    current_header = [];
    current_data   = [];

    fid = fopen(path, 'r');
    cleaner = onCleanup(@() fclose(fid));

    while ~feof(fid)
        line = strtrim(fgetl(fid));

        if isempty(line)
            if ~isempty(current_header) && ~isempty(current_data)
                records(end+1).year = current_header(1); %#ok<AGROW>
                records(end).day    = current_header(2);
                records(end).trace  = current_data(:)';
            end
            current_header = [];
            current_data   = [];
            continue
        end

        if startsWith(line, 'Year')
            tok = regexp(line, 'Year:\s*(\d+),\s*Day:\s*(\d+)', 'tokens');
            if ~isempty(tok)
                current_header = [str2double(tok{1}{1}), ...
                                  str2double(tok{1}{2})];
            end
            continue
        end

        val = str2double(line);
        if ~isnan(val)
            current_data(end+1) = val; %#ok<AGROW>
        end
    end

    % Flush the last block if the file does not end with a blank line
    if ~isempty(current_header) && ~isempty(current_data)
        records(end+1).year = current_header(1);
        records(end).day    = current_header(2);
        records(end).trace  = current_data(:)';
    end
end