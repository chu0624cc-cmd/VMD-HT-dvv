function result = vmd_adaptive_explorer(daily_dir, station_ids, fs, varargin)
%VMD_ADAPTIVE_EXPLORER  Target-band-free VMD parameter exploration for ACF coda.
%
%   Given multi-station autocorrelation-function (ACF) data, this tool lets
%   VMD place its mode centers freely inside an ANALYSIS BAND, sweeps a
%   K x alpha grid, and scores each setting with four PURELY DATA-DRIVEN
%   metrics to recommend a starting point for the decomposition:
%
%       S_sep    Mode separation     min adjacent center spacing / bandwidth    (higher = better)
%       S_stab   Cross-station       cross-station IQR of each center freq      (lower  = better, needs >= 2 stations)
%       S_recon  Reconstruction      residual energy of (sum of modes - signal) (lower  = better)
%       P_empty  Redundancy penalty  number of "empty" modes (energy share < thr)  (penalty)
%
%   KEY DESIGN
%   ----------
%   All four metrics are derived from the data and the decomposition itself;
%   none of them references a "target band" or "target center". This is the
%   only scoring scheme consistent with the claim of letting the data set
%   the partition. AnalysisBand is ONLY the analysis window (how wide a
%   band VMD may place centers within); it is NOT a target sub-band and does
%   not tell VMD where the centers should go.
%
%   The score intrinsically favors smaller K (large K tends to produce
%   crowded modes and empty modes). This is a consequence of the adaptive
%   philosophy, not a bug. The "recommendation" is a decomposition-quality
%   starting point and must be combined with physical judgment; if the
%   dominant centers are stable across different K, that stability itself is
%   more convincing than any single "optimal K" (cf. Fig. S6 of the
%   manuscript supplement).
%
%   SYNTAX
%       result = vmd_adaptive_explorer(daily_dir, station_ids, fs)
%       result = vmd_adaptive_explorer(daily_dir, station_ids, fs, Name, Value, ...)
%
%   REQUIRED INPUTS
%       daily_dir    Directory holding ZZ_ALxxx-ALxxx.txt files
%       station_ids  Vector of station IDs (multiple stations -> cross-station
%                    stability); e.g. 201:230
%       fs           Sampling rate (Hz)
%
%   NAME-VALUE PAIRS
%       'AnalysisBand'  Analysis band [fmin fmax] (Hz), default [1 4].
%                       NOT a target sub-band. [1 4] matches the broadband
%                       adaptive-partitioning analysis of Section 4.4.
%       'K_list'        Candidate K values, default [2 3 4 5]
%       'Alpha_list'    Candidate alpha values, default [500 1000 2000 4000]
%       'MuteEnd'       End of zero-lag peak muting (s), default 3.0
%       'TaperLen'      Cosine taper length after muting (s), default 2.0
%       'EmptyModeThr'  Energy-share threshold for an empty mode, default 0.01 (1%)
%       'Weights'       [w_sep w_stab w_recon] scoring weights, default [1 1 1]
%       'SaveDir'       If nonempty, both summary figures are saved (PNG)
%                       into this directory. Default '' (no saving).
%       'Plot'          Whether to plot, default true
%       'Verbose'       Whether to print progress, default true
%
%   OUTPUT (struct) result
%       .best_K .best_alpha .best_score
%       .score_matrix       [nK x nA] composite score
%       .sep_matrix .stab_matrix .recon_matrix .nempty_matrix
%       .fc_cross_station   containers.Map: key 'K%d_A%g' -> [nStation x K] center freqs
%       .station_ids .params
%
%   DEPENDENCIES
%       Signal Processing Toolbox (butter, filtfilt, hilbert).
%       No Statistics Toolbox required (IQR is computed locally).
%
%   NOTE ON VMD CORE
%       LOCAL_VMD_CORE below is a self-contained VMD implementation with
%       noise tolerance tau = 0, mirror extension, and uniform center-
%       frequency initialization (consistent with Text S1). If the main
%       dv/v pipeline (dvv_vmd_hht) uses a separate VMD function, replace
%       the LOCAL_VMD_CORE call with that function to guarantee an
%       identical decomposition.
%
%   Reference:
%       Chu, B., et al. (2026). Data-adaptive frequency partitioning for
%       coda-wave interferometry using variational mode decomposition and
%       the Hilbert transform. [Journal], doi: [DOI]. (Text S2)
%
%   Author : Bingfei Chu
%   License: MIT -- see LICENSE in the repository.

%% --- 0. Parse inputs --------------------------------------------------
p = inputParser;
addRequired(p, 'daily_dir',   @(x) ischar(x) || isstring(x));
addRequired(p, 'station_ids', @(x) isvector(x) && isnumeric(x));
addRequired(p, 'fs',          @(x) isscalar(x) && x > 0);
addParameter(p, 'AnalysisBand', [1 4]);
addParameter(p, 'K_list',       [2 3 4 5]);
addParameter(p, 'Alpha_list',   [500 1000 2000 4000]);
addParameter(p, 'MuteEnd',      3.0);
addParameter(p, 'TaperLen',     2.0);
addParameter(p, 'EmptyModeThr', 0.01);
addParameter(p, 'Weights',      [1 1 1]);
addParameter(p, 'SaveDir',      '');
addParameter(p, 'Plot',         true);
addParameter(p, 'Verbose',      true);
parse(p, daily_dir, station_ids, fs, varargin{:});
o = p.Results;

K_list     = o.K_list(:)';
alpha_list = o.Alpha_list(:)';
aband      = o.AnalysisBand;
nK = numel(K_list);
nA = numel(alpha_list);
vb = o.Verbose;
w  = o.Weights;

%% --- 1. Read multi-station reference waveforms ------------------------
% Each station yields one daily-stacked reference waveform; multiple
% stations -> multiple segments, used for the cross-station IQR stability
% metric.
if vb
    fprintf('Adaptive VMD parameter exploration (no target band)\n');
    fprintf('  Analysis band (NOT a target sub-band): %.2f ~ %.2f Hz\n', aband(1), aband(2));
    fprintf('  K candidates: %s    alpha candidates: %s\n', num2str(K_list), num2str(alpha_list));
    fprintf('  Number of stations: %d\n', numel(station_ids));
    fprintf('%s\n', repmat('=',1,68));
end

nSta = numel(station_ids);
ref_segments = cell(nSta,1);   % each cell: preprocessed reference waveform
time_ref = [];
for s = 1:nSta
    sid   = station_ids(s);
    fpath = fullfile(daily_dir, sprintf('ZZ_AL%d-AL%d.txt', sid, sid));
    if ~isfile(fpath)
        if vb, fprintf('  [skip] missing file: AL%d\n', sid); end
        continue;
    end
    [traces, lags] = local_read_acf(fpath, fs);
    if isempty(traces), continue; end

    ref = mean(traces, 1);                       % daily-stacked reference

    % Pre-filter to the analysis band (4th-order Butterworth,
    % consistent with the main pipeline)
    Wn = aband / (fs/2);
    [b,a] = butter(4, Wn, 'bandpass');
    ref = filtfilt(b, a, ref);

    % Mute the zero-lag peak + cosine taper (same logic as the main pipeline)
    ref = local_mute_zero_lag(ref, lags, o.MuteEnd, o.TaperLen);

    mx = max(abs(ref)); if mx>0, ref = ref/mx; end
    ref_segments{s} = ref;
    if isempty(time_ref), time_ref = lags; end
end
valid_seg = ~cellfun(@isempty, ref_segments);
ref_segments = ref_segments(valid_seg);
nSeg = numel(ref_segments);
assert(nSeg >= 1, 'No valid station waveform was read.');
if vb, fprintf('  Valid segments (stations): %d\n%s\n', nSeg, repmat('=',1,68)); end
if nSeg < 3 && vb
    fprintf(['  Note: fewer than 3 valid segments; the cross-station IQR stability\n', ...
             '        is unreliable and the score will be dominated by separation\n', ...
             '        and reconstruction. Consider passing more stations.\n']);
end

%% --- 2. K x alpha grid ------------------------------------------------
sep_mat    = nan(nK,nA);   % separation (higher = better)
stab_mat   = nan(nK,nA);   % cross-station IQR median (lower = better)
recon_mat  = nan(nK,nA);   % residual energy ratio (lower = better)
nempty_mat = nan(nK,nA);   % empty-mode count (lower = better)
score_mat  = nan(nK,nA);
fc_map     = containers.Map('KeyType','char','ValueType','any');

for i = 1:nK
    K = K_list(i);
    for j = 1:nA
        alpha = alpha_list(j);
        key = sprintf('K%d_A%g', K, alpha);

        fc_all   = nan(nSeg, K);   % K center freqs per segment (Hz, ascending)
        sep_all  = nan(nSeg, 1);   % min adjacent center spacing / mean bandwidth
        rec_all  = nan(nSeg, 1);   % residual energy ratio per segment
        nemp_all = nan(nSeg, 1);   % empty-mode count per segment

        for s = 1:nSeg
            sig = ref_segments{s};
            try
                imfs = local_vmd_core(sig, alpha, K);   % [K x N], sorted low -> high freq
            catch
                continue;
            end

            % Per-mode center frequency (energy-weighted, consistent with
            % Eq. 8 of the manuscript) + energy
            fc  = nan(1,K); eng = zeros(1,K);
            for k = 1:K
                try
                    fc(k)  = local_estimate_fc(imfs(k,:), fs);
                    eng(k) = sum(imfs(k,:).^2);
                catch
                end
            end
            [fc_sorted, ord] = sort(fc, 'ascend');
            eng_sorted = eng(ord);
            fc_all(s,:) = fc_sorted;

            % Separation: min adjacent center spacing / mean "effective
            % bandwidth" (analysis-band width / K used as the scale)
            if K >= 2 && all(isfinite(fc_sorted))
                min_gap   = min(diff(fc_sorted));
                bw_scale  = (aband(2)-aband(1)) / K;   % ideal evenly split bandwidth
                sep_all(s) = min_gap / (bw_scale + eps);
            else
                sep_all(s) = NaN;   % no "separation" concept for K = 1
            end

            % Reconstruction residual energy ratio
            recon  = sum(imfs,1);
            res    = sig - recon;
            rec_all(s) = sum(res.^2) / (sum(sig.^2) + eps);

            % Empty modes (energy share < threshold)
            eng_ratio  = eng_sorted / (sum(eng_sorted) + eps);
            nemp_all(s) = sum(eng_ratio < o.EmptyModeThr);
        end

        fc_map(key) = fc_all;

        % --- Aggregate across segments ---
        % Separation: cross-segment median
        sep_mat(i,j) = median(sep_all, 'omitnan');
        % Stability: cross-segment IQR of each mode center, then median
        % over modes (requires >= 2 segments)
        if nSeg >= 2
            iqr_per_mode = local_iqr(fc_all);       % [1 x K], toolbox-free
            stab_mat(i,j) = median(iqr_per_mode, 'omitnan');
        else
            stab_mat(i,j) = NaN;
        end
        recon_mat(i,j)  = median(rec_all,  'omitnan');
        nempty_mat(i,j) = median(nemp_all, 'omitnan');

        if vb
            fprintf('  K=%d a=%6g | sep=%.2f stab(IQR)=%.3fHz recon=%.2e empty=%.1f\n', ...
                K, alpha, sep_mat(i,j), stab_mat(i,j), recon_mat(i,j), nempty_mat(i,j));
        end
    end
end

%% --- 3. Normalize and combine into a score ---------------------------
% Normalize each metric to [0,1] across the whole grid, with "higher = better":
%   sep   : higher is better -> normalize directly
%   stab  : lower  is better -> negate then normalize (small IQR = stable)
%   recon : lower  is better -> negate then normalize
%   empty : lower  is better -> used directly as a subtractive penalty
nrm    = @(M) (M - min(M(:),[],'omitnan')) ./ ...
              (max(M(:),[],'omitnan') - min(M(:),[],'omitnan') + eps);

S_sep   = nrm(sep_mat);
S_stab  = 1 - nrm(stab_mat);      % small IQR -> high score
S_recon = 1 - nrm(recon_mat);     % small residual -> high score
P_emp   = nrm(nempty_mat);        % more empty modes -> higher penalty

% If stability is unavailable (single segment), drop that term
if all(isnan(stab_mat(:))), S_stab(:) = 0; end
S_sep(isnan(S_sep)) = 0;          % K = 1 row has no separation

score_mat = w(1)*S_sep + w(2)*S_stab + w(3)*S_recon - P_emp;

[bi,bj] = find(score_mat == max(score_mat(:)), 1, 'first');
best_K     = K_list(bi);
best_alpha = alpha_list(bj);
best_score = score_mat(bi,bj);

if vb
    fprintf('%s\n', repmat('=',1,68));
    fprintf('  Recommended (decomposition-quality starting point): K = %d, alpha = %g (score=%.3f)\n', ...
            best_K, best_alpha, best_score);
    fc_best = fc_map(sprintf('K%d_A%g', best_K, best_alpha));
    fc_med  = median(fc_best, 1, 'omitnan');
    fprintf('  Data-located center frequencies at this setting (cross-station median): %s Hz\n', ...
            num2str(round(fc_med,2)));
    fprintf('  Note: this is a suggestion, not a verdict. If the dominant centers are\n');
    fprintf('        stable across K, the result is insensitive to K, and that stability\n');
    fprintf('        is more convincing than any single "optimal K".\n');
end

%% --- 4. Visualization -------------------------------------------------
if o.Plot
    local_plot(K_list, alpha_list, aband, ...
               sep_mat, stab_mat, recon_mat, nempty_mat, score_mat, ...
               bi, bj, best_K, best_alpha, fc_map, o.SaveDir);
end

%% --- 5. Output --------------------------------------------------------
result.best_K        = best_K;
result.best_alpha    = best_alpha;
result.best_score    = best_score;
result.score_matrix  = score_mat;
result.sep_matrix    = sep_mat;
result.stab_matrix   = stab_mat;
result.recon_matrix  = recon_mat;
result.nempty_matrix = nempty_mat;
result.fc_cross_station = fc_map;
result.station_ids   = station_ids(valid_seg);
result.params        = o;
end  %% --- end of main function ---------------------------------------


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Visualization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot(K_list, alpha_list, aband, ...
                    sep_mat, stab_mat, recon_mat, nempty_mat, score_mat, ...
                    bi, bj, best_K, best_alpha, fc_map, save_dir) %#ok<INUSL>
nK = numel(K_list); nA = numel(alpha_list);
Klab = arrayfun(@num2str, K_list,     'UniformOutput', false);
Alab = arrayfun(@num2str, alpha_list, 'UniformOutput', false);

%% Figure 1: four metrics + composite score heatmaps
fig1 = figure('Name','Adaptive VMD parameter exploration - metric heatmaps', ...
       'Position',[80 120 1000 680], 'Color','w');
data  = {sep_mat, stab_mat, recon_mat, score_mat};
titl  = {'Mode separation (higher = better)', ...
         'Cross-station center IQR (Hz, lower = better)', ...
         'Reconstruction residual ratio (lower = better)', ...
         'Composite score (higher = better)'};
fmt   = {'%.2f','%.3f','%.1e','%.2f'};
for m = 1:4
    ax = subplot(2,2,m);
    imagesc(ax, data{m}); colorbar(ax);
    if m==2 || m==3, colormap(ax, flipud(parula)); else, colormap(ax, parula); end
    set(ax,'XTick',1:nA,'XTickLabel',Alab,'YTick',1:nK,'YTickLabel',Klab, ...
           'FontSize',9,'TickDir','out');
    xlabel(ax,'\alpha'); ylabel(ax,'K');
    title(ax, titl{m}, 'FontSize',10,'FontWeight','bold');
    for ii=1:nK, for jj=1:nA
        text(ax,jj,ii,sprintf(fmt{m},data{m}(ii,jj)), ...
             'HorizontalAlignment','center','FontSize',9,'Color','k');
    end; end
    if m==4
        hold(ax,'on');
        rectangle('Parent',ax,'Position',[bj-0.5,bi-0.5,1,1], ...
                  'EdgeColor','r','LineWidth',2.5); hold(ax,'off');
        title(ax,sprintf('Composite score | recommended K=%d, \\alpha=%g', best_K,best_alpha), ...
              'Color','r','FontWeight','bold');
    end
end
sgtitle('Adaptive VMD parameter exploration (no target band)','FontSize',13,'FontWeight','bold');

%% Figure 2: cross-station distribution of data-located center frequencies
%% at the recommended setting (cf. Fig. 8a of the manuscript)
fc_best = fc_map(sprintf('K%d_A%g', best_K, best_alpha));   % [nSeg x K]
fig2 = figure('Name','Recommended setting - cross-station adaptive center frequencies', ...
       'Position',[120 120 720 420],'Color','w');
ax = axes; hold(ax,'on');
nSeg = size(fc_best,1);
cols = lines(best_K);
for k = 1:best_K
    scatter(ax, 1:nSeg, fc_best(:,k), 36, cols(k,:), 'filled', ...
            'MarkerFaceAlpha',0.7, 'DisplayName', sprintf('Mode %d',k));
    med_k = median(fc_best(:,k),'omitnan');
    yline(ax, med_k, '--', 'Color', cols(k,:), 'HandleVisibility','off');
    text(ax, nSeg*0.98, med_k, sprintf(' %.2f Hz', med_k), ...
         'Color',cols(k,:),'FontWeight','bold','VerticalAlignment','bottom');
end
ylim(ax, aband + [-0.2 0.2]);
xlabel(ax,'Station (segment index)'); ylabel(ax,'Self-located center freq (Hz)');
title(ax, sprintf(['Data-located mode centers across stations ', ...
       '(K=%d, \\alpha=%g)\ndashed = cross-station median; centers set by the data, not prescribed'], ...
       best_K, best_alpha), 'FontSize',10);
legend(ax,'Location','best','Box','off'); grid(ax,'on'); hold(ax,'off');

%% Optional saving
if ~isempty(save_dir)
    if ~exist(save_dir, 'dir'); mkdir(save_dir); end
    exportgraphics(fig1, fullfile(save_dir, 'explorer_metric_heatmaps.png'), ...
                   'Resolution', 300);
    exportgraphics(fig2, fullfile(save_dir, 'explorer_center_frequencies.png'), ...
                   'Resolution', 300);
end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% VMD core (tau = 0, mirror extension, uniform center initialization;
%% consistent with Text S1. Replace this call with the pipeline's standalone
%% VMD function if available, to guarantee an identical decomposition.)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function u = local_vmd_core(signal, alpha, K)
    signal   = signal(:)';
    N        = numel(signal);
    f_mirror = [signal(end:-1:1), signal, signal(end:-1:1)];
    T        = numel(f_mirror);
    freqs    = (0:T-1)/T;
    pos_idx  = 2:floor(T/2)+1;
    freqs_pos= freqs(pos_idx);
    f_hat    = fft(f_mirror);
    f_hat_plus = zeros(1,T); f_hat_plus(1:floor(T/2)+1) = f_hat(1:floor(T/2)+1);
    omega    = ((0:K-1)/K)*0.5;
    u_hat_plus = zeros(K,T); lambda_hat = zeros(1,T);  % lambda kept at 0 (noise tolerance tau = 0)
    tol=1e-7; MaxIter=500;
    for n=1:MaxIter
        u_old = u_hat_plus;
        denom = 1 + alpha*(freqs - omega(:)).^2;
        for k=1:K
            sum_others = sum(u_hat_plus,1) - u_hat_plus(k,:);
            u_hat_plus(k,:) = (f_hat_plus - sum_others - lambda_hat/2)./denom(k,:);
            uk_pos = abs(u_hat_plus(k,pos_idx)).^2;
            omega(k) = (freqs_pos*uk_pos')/(sum(uk_pos)+eps);
        end
        du = u_hat_plus - u_old;
        if real(du(:)'*du(:))/T < tol, break; end
    end
    u = zeros(K,T);
    for k=1:K
        u_hat_k = u_hat_plus(k,:) + conj([u_hat_plus(k,1), fliplr(u_hat_plus(k,2:end))]);
        u(k,:) = real(ifft(u_hat_k));
    end
    u = u(:, N+1:2*N);

    % Sort modes by their converged center frequency (low -> high). The
    % converged omegas are not guaranteed to remain in initialization
    % order, so an explicit sort is required.
    [~, ord] = sort(omega, 'ascend');
    u = u(ord, :);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Energy-weighted center frequency (Eq. 8 of the manuscript)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function f_c = local_estimate_fc(imf, fs)
    dt = 1/fs;
    z  = hilbert(imf(:)');
    amp= abs(z);
    dp = diff(unwrap(angle(z)));
    inst_freq = [dp(1), 0.5*(dp(1:end-1)+dp(2:end)), dp(end)]/(2*pi*dt);
    ok = inst_freq>0.1 & inst_freq<fs/2;
    if ~any(ok), error('instantaneous frequency out of range'); end
    f_c = sum(inst_freq(ok).*amp(ok).^2)/(sum(amp(ok).^2)+eps);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Toolbox-free IQR along the first dimension, NaNs omitted
%% (replacement for iqr from the Statistics Toolbox; uses MATLAB's default
%% quantile convention with sample points at (0.5:n-0.5)/n)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function v = local_iqr(X)
    nC = size(X,2);
    v  = nan(1,nC);
    for c = 1:nC
        x = sort(X(isfinite(X(:,c)), c));
        n = numel(x);
        if n < 2, continue; end
        pts  = (0.5:n-0.5)/n;
        q75  = interp1(pts, x, 0.75, 'linear', x(end));
        q25  = interp1(pts, x, 0.25, 'linear', x(1));
        v(c) = q75 - q25;
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Zero-lag peak muting (hard mute of length MuteEnd, followed by a cosine
%% taper of length TaperLen over which the data is ramped 0 -> 1 and kept)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tr = local_mute_zero_lag(trace, time, mute_end, taper_len)
    tr = trace(:)'; time = time(:)';
    tr(time <= mute_end) = 0;
    tm = time > mute_end & time <= mute_end + taper_len;
    if any(tm)
        n = sum(tm);
        ramp = 0.5*(1 - cos(pi*(0:n-1)/n));
        tr(tm) = tr(tm).*ramp;
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Read an ACF file ("Year: , Day:" header blocks, one amplitude per line)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [traces, lags] = local_read_acf(fpath, fs)
    records = struct('trace',{});
    cur = [];
    fid = fopen(fpath,'r');
    cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if isempty(line)
            if ~isempty(cur), records(end+1).trace = cur(:)'; end %#ok<AGROW>
            cur = []; continue;
        end
        if startsWith(line,'Year'), continue; end
        v = str2double(line);
        if ~isnan(v), cur(end+1) = v; end %#ok<AGROW>
    end
    if ~isempty(cur), records(end+1).trace = cur(:)'; end
    if isempty(records), traces=[]; lags=[]; return; end
    Npts = numel(records(1).trace);
    Tmax = (Npts-1)/2/fs;
    tacf = linspace(-Tmax, Tmax, Npts);
    mask = tacf >= 0;
    lags = tacf(mask);
    nd = numel(records);
    traces = zeros(nd, sum(mask));
    for i=1:nd
        tr = records(i).trace;
        ft = zeros(1,Npts); ft(1:min(numel(tr),Npts)) = tr(1:min(numel(tr),Npts));
        traces(i,:) = ft(mask);
    end
end

