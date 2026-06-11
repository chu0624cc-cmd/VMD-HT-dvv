function result = dvv_vmd_hht(trace_ref, trace_cur, fs, time, varargin)
%% dvv_vmd_hht.m — VMD-HHT 地震波速变化测量 (诊断 + 模态配对版 v5)
%
%  与原版接口完全兼容. 关键参数:
%      'BandTolerance'   (默认 [0,0]) — 目标频带宽放; 决定 widened band
%      'PairTolerance'   (默认 inf)   — ref↔cur 配对额外距离上限. 设为 inf
%                                       时关闭, 完全靠 BandTolerance 控制
%      'SaveInternals'   (默认 false) — 是否保存诊断中间量
%
%  配对逻辑 (v5):
%      对每个落入 widened band 的 ref 模态, 在 cur 全部模态中搜索中心频率
%      最接近的那一个. 接受配对当且仅当:
%        (a) 该 cur 模态本身也落入 widened band  [必须]
%        (b) 配对距离 ≤ PairTolerance              [可选, 默认关闭]
%
%      多模态会自然分配到各自最近的 cur 模态 (例: ref [1.2, 1.47] + 
%      cur [0.9, 1.9] → 1.2↔0.9 + 1.47↔1.9), 无需 bipartite 匹配.
%
%  作者: Bingfei Chu  版本: 2026.05 v5

%% ── 参数解析 ─────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'trace_ref');
addRequired(p,  'trace_cur');
addRequired(p,  'fs');
addRequired(p,  'time');
addParameter(p, 'FreqBand',      [1.0, 3.0]);
addParameter(p, 'BandTolerance', [0, 0]);
addParameter(p, 'LagBand',       [20.0, 80.0]);
addParameter(p, 'K',             5);
addParameter(p, 'Alpha',         2000);
addParameter(p, 'NCycles',       3.0);
addParameter(p, 'AmpPercentile', 5.0);
addParameter(p, 'SigmaClip',     3.0);
addParameter(p, 'DvvAbsMax',     1.0);
addParameter(p, 'CoherencyMin',  0.5);
addParameter(p, 'Mode',          'coda');
addParameter(p, 'MuteEnd',       3.0);
addParameter(p, 'TaperLen',      2.0);
addParameter(p, 'Verbose',       true);
addParameter(p, 'SaveInternals', false);
addParameter(p, 'PairTolerance', inf);         
parse(p, trace_ref, trace_cur, fs, time, varargin{:});
o = p.Results;

if isscalar(o.BandTolerance)
    o.BandTolerance = [o.BandTolerance, o.BandTolerance];
end

trace_ref = o.trace_ref(:)';
trace_cur = o.trace_cur(:)';
time      = o.time(:)';
assert(numel(trace_ref) == numel(trace_cur) && ...
       numel(trace_ref) == numel(time), '三个输入长度必须一致');

vb = o.Verbose;

%% ── Step 1: VMD ─────────────────────────────────────────────
if vb, fprintf('[1/3] VMD 分解 (K=%d, α=%d)...\n', o.K, o.Alpha); end

band_low_eff  = o.FreqBand(1) - o.BandTolerance(1);
band_high_eff = o.FreqBand(2) + o.BandTolerance(2);
if vb && any(o.BandTolerance > 0)
    fprintf('   Target=[%.2f,%.2f]Hz, Tol=[%.2f,%.2f]Hz → widened=[%.2f,%.2f]Hz\n', ...
            o.FreqBand(1), o.FreqBand(2), o.BandTolerance(1), o.BandTolerance(2), ...
            band_low_eff, band_high_eff);
end

if strcmp(o.Mode, 'acf')
    trace_ref = mute_zero_lag(trace_ref, time, o.MuteEnd, o.TaperLen);
    trace_cur = mute_zero_lag(trace_cur, time, o.MuteEnd, o.TaperLen);
end

[imfs_ref, ~] = vmd_core(trace_ref, o.Alpha, o.K);
[imfs_cur, ~] = vmd_core(trace_cur, o.Alpha, o.K);

N_sig    = numel(time);
imfs_ref = imfs_ref(:, 1:N_sig);
imfs_cur = imfs_cur(:, 1:N_sig);

%% ── Step 2 ────────────────────────
if vb, fprintf('[2/3] 预筛 + ref↔cur 模态配对 (按频率最近)...\n'); end


K_cur  = size(imfs_cur, 1);
cf_cur = nan(1, K_cur);
for kk = 1 : K_cur
    try
        cf_cur(kk) = estimate_fc(imfs_cur(kk,:), fs);
    catch
        cf_cur(kk) = NaN;
    end
end

if vb
    fprintf('   cur 模态中心频率: ');
    fprintf('%.3fHz ', cf_cur);
    fprintf('\n');
end

imf_results    = struct([]);
n_candidate    = 0;
mode_internals = struct([]);
pair_log       = struct([]);

for k = 1 : size(imfs_ref, 1)
    [f_c, ifreq_ref, z_ref] = estimate_fc(imfs_ref(k,:), fs);


    if f_c < band_low_eff || f_c > band_high_eff
        if vb
            fprintf('   ref Mode%d: skip (f_c=%.3fHz 不在 widened band)\n', k, f_c);
        end
        continue
    end


    df_all = abs(cf_cur - f_c);
    df_all(isnan(df_all)) = inf;
    [df_min, k_cur] = min(df_all);


    if cf_cur(k_cur) < band_low_eff || cf_cur(k_cur) > band_high_eff
        if vb
            fprintf(['   ref Mode%d (f_c=%.3fHz): 最近 cur Mode%d ' ...
                     '(f_c=%.3fHz) 不在 widened band, skip\n'], ...
                    k, f_c, k_cur, cf_cur(k_cur));
        end
        plog.ref_k = k; plog.ref_fc = f_c;
        plog.cur_k = k_cur; plog.cur_fc = cf_cur(k_cur);
        plog.df = df_min; plog.status = 'reject_cur_out_of_band';
        if isempty(pair_log), pair_log = plog;
        else, pair_log(end+1) = plog; end
        continue
    end


    if isfinite(o.PairTolerance) && df_min > o.PairTolerance
        if vb
            fprintf(['   ref Mode%d: cur Mode%d 距离 Δ=%.3fHz > PairTol=%.2fHz, ' ...
                     'skip\n'], k, k_cur, df_min, o.PairTolerance);
        end
        plog.ref_k = k; plog.ref_fc = f_c;
        plog.cur_k = k_cur; plog.cur_fc = cf_cur(k_cur);
        plog.df = df_min; plog.status = 'reject_pair_too_far';
        if isempty(pair_log), pair_log = plog;
        else, pair_log(end+1) = plog; end
        continue
    end


    n_candidate = n_candidate + 1;

    if vb
        if k_cur == k
            tag = sprintf('paired with cur Mode%d (Δ=%.3fHz)', k_cur, df_min);
        else
            tag = sprintf('paired with cur Mode%d  ≠ k=%d (Δ=%.3fHz)', ...
                          k_cur, k, df_min);
        end
        fprintf('   ref Mode%d: f_c=%.3fHz  ✔ %s\n', k, f_c, tag);
    end

    try
        [res, details] = hht_single(imfs_ref(k,:), imfs_cur(k_cur,:), fs, time, ...
                                     ifreq_ref, z_ref, f_c, o);
        res.idx     = k;
        res.idx_cur = k_cur;
        res.f_c_cur = cf_cur(k_cur);
        res.df_pair = df_min;
        if isempty(imf_results), imf_results = res;
        else, imf_results(end+1) = res; end

        if o.SaveInternals
            details.mode_idx     = k;
            details.mode_idx_cur = k_cur;
            details.f_c_cur      = cf_cur(k_cur);
            details.df_pair      = df_min;
            if isempty(mode_internals), mode_internals = details;
            else, mode_internals(end+1) = details; end
        end

        plog.ref_k = k; plog.ref_fc = f_c;
        plog.cur_k = k_cur; plog.cur_fc = cf_cur(k_cur);
        plog.df = df_min; plog.status = 'accepted';
        if isempty(pair_log), pair_log = plog;
        else, pair_log(end+1) = plog; end

    catch ME
        if vb, fprintf('   ref Mode%d: 精筛失败 (%s)\n', k, ME.message); end
        plog.ref_k = k; plog.ref_fc = f_c;
        plog.cur_k = k_cur; plog.cur_fc = cf_cur(k_cur);
        plog.df = df_min; plog.status = sprintf('exception:%s', ME.message);
        if isempty(pair_log), pair_log = plog;
        else, pair_log(end+1) = plog; end
    end
end

%% ── Step 3:  ───────────────────────────
if vb, fprintf('[3/3] 精筛 + 融合...\n'); end

valid_imfs = filter_imfs(imf_results, o.DvvAbsMax, o.CoherencyMin, vb);

if isempty(valid_imfs)
    final_dvv = NaN;
elseif numel(valid_imfs) == 1
    final_dvv = valid_imfs(1).dvv;
else
    w         = [valid_imfs.energy];
    final_dvv = dot([valid_imfs.dvv], w) / sum(w);
end

if vb
    fprintf('   预筛通过:%d  精筛通过:%d  dv/v=%.5f%%\n', ...
            n_candidate, numel(valid_imfs), final_dvv);
end

%% ── 输出 ─────────────────────────────────────────────────────
dvv_series = {};
if ~isempty(valid_imfs)
    for k = 1 : numel(valid_imfs)
        dvv_series{k} = valid_imfs(k).dvv_series;
    end
end

result.dvv         = final_dvv;
result.dvv_series  = dvv_series;
result.valid_imfs  = valid_imfs;
result.imfs_ref    = imfs_ref;
result.imfs_cur    = imfs_cur;
result.cf_cur      = cf_cur;
result.pair_log    = pair_log;
result.n_candidate = n_candidate;
result.n_valid     = numel(valid_imfs);

if o.SaveInternals
    result.internals.modes          = mode_internals;
    result.internals.pair_tolerance = o.PairTolerance;
    result.internals.cf_cur         = cf_cur;
    result.internals.pair_log       = pair_log;
end

end


%% ════════════════════════════════════════════════════════════
%% vmd_core
%% ════════════════════════════════════════════════════════════
function [u, center_freqs] = vmd_core(signal, alpha, K)
    signal   = signal(:)';
    N        = numel(signal);
    f_mirror = [signal(end:-1:1), signal, signal(end:-1:1)];
    T        = numel(f_mirror);

    freqs     = (0:T-1) / T;
    pos_idx   = 2 : floor(T/2) + 1;
    freqs_pos = freqs(pos_idx);

    f_hat      = fft(f_mirror);
    f_hat_plus = zeros(1, T);
    f_hat_plus(1:floor(T/2)+1) = f_hat(1:floor(T/2)+1);

    omega      = ((0:K-1) / K) * 0.5;
    u_hat_plus = zeros(K, T);
    lambda_hat = zeros(1, T);

    tol = 1e-7;  MaxIter = 500;

    for n = 1 : MaxIter
        u_hat_old = u_hat_plus;
        denom = 1 + alpha * (freqs - omega(:)).^2;

        for k = 1 : K
            sum_others       = sum(u_hat_plus, 1) - u_hat_plus(k, :);
            u_hat_plus(k, :) = (f_hat_plus - sum_others - lambda_hat/2) ./ denom(k, :);
            uk_pos   = abs(u_hat_plus(k, pos_idx)).^2;
            omega(k) = (freqs_pos * uk_pos') / (sum(uk_pos) + eps);
        end

        du = u_hat_plus - u_hat_old;
        if real(du(:)' * du(:)) / T < tol, break; end
    end

    u = zeros(K, T);
    for k = 1 : K
        u_hat_k = u_hat_plus(k,:) + conj([u_hat_plus(k,1), fliplr(u_hat_plus(k,2:end))]);
        u(k, :) = real(ifft(u_hat_k));
    end
    u = u(:, N+1:2*N);
    u = u(end:-1:1, :);
    center_freqs = omega(end:-1:1);
end


%% ════════════════════════════════════════════════════════════
%% estimate_fc
%% ════════════════════════════════════════════════════════════
function [f_c, inst_freq, z] = estimate_fc(imf, fs)
    dt = 1 / fs;
    z  = hilbert(imf(:)');
    phase = unwrap(angle(z));
    amp   = abs(z);
    dp    = diff(phase);
    inst_freq = [dp(1), 0.5*(dp(1:end-1)+dp(2:end)), dp(end)] / (2*pi*dt);
    ok = inst_freq > 0.1 & inst_freq < fs/2;
    if ~any(ok), error('瞬时频率超出范围'); end
    f_c = sum(inst_freq(ok) .* amp(ok).^2) / (sum(amp(ok).^2) + eps);
end


%% ════════════════════════════════════════════════════════════
%% hht_single 
%% ════════════════════════════════════════════════════════════
function [res, details] = hht_single(ref_imf, cur_imf, fs, time, ifreq_ref, z_ref, f_c, o)
    dt       = 1 / fs;
    time     = time(:)';
    mask_roi = time >= o.LagBand(1) & time <= o.LagBand(2);

    z_cur     = hilbert(cur_imf(:)');
    dp_cur    = diff(unwrap(angle(z_cur)));
    ifreq_cur = [dp_cur(1), 0.5*(dp_cur(1:end-1)+dp_cur(2:end)), dp_cur(end)] / (2*pi*dt);

    ifreq = 0.5 * (ifreq_ref + ifreq_cur);
    ifreq(ifreq < 0.1 | ifreq > fs/2) = f_c;

    win     = max(round(o.NCycles / f_c * fs), 3);
    z_cross = z_ref .* conj(z_cur);
    h       = ones(1, win) / win;
    z_sm    = conv(real(z_cross), h, 'same') + 1i*conv(imag(z_cross), h, 'same');
    amp_sm  = abs(z_sm);

    z_roi     = z_sm(mask_roi);
    coherency = abs(sum(z_roi)) / (sum(abs(z_roi)) + eps);

    phase_wrapped   = angle(z_sm);
    phase_unwrapped = unwrap(angle(z_sm));
    dp = phase_wrapped;

    t_safe = time;
    t_safe(abs(t_safe) < 1e-10) = NaN;
    dvv_raw = -(dp ./ (2*pi*ifreq)) ./ t_safe * 100;

    dvv = dvv_raw;

    amp_lo = prctile(amp_sm, o.AmpPercentile);
    amp_hi = prctile(amp_sm, 100 - o.AmpPercentile);
    mask_amp = ~(amp_sm < amp_lo | amp_sm > amp_hi);
    dvv(~mask_amp) = NaN;
    dvv_after_amp = dvv;

    mu_g = median(dvv, 'omitnan');
    sd_g = 1.4826 * median(abs(dvv - mu_g), 'omitnan');
    mask_mad = isfinite(dvv) & abs(dvv - mu_g) <= o.SigmaClip * sd_g;
    dvv(~mask_mad) = NaN;
    dvv_after_mad = dvv;

    mw  = max(round(fs/f_c), 5);
    dvv = movmean(dvv, mw, 'omitnan');
    dvv_smoothed = dvv;

    dvv_roi = dvv(mask_roi);
    wgt     = amp_sm(mask_roi);%.^2

    mu_r = median(dvv_roi, 'omitnan');
    sd_r = 1.4826 * median(abs(dvv_roi - mu_r), 'omitnan');
    ok = isfinite(dvv_roi) & abs(dvv_roi - mu_r) <= o.SigmaClip * sd_r;

    if any(ok)
        scalar = sum(dvv_roi(ok) .* wgt(ok)) / sum(wgt(ok));
    else
        scalar = NaN;
    end

    res.f_c        = f_c;
    res.dvv        = scalar;
    res.dvv_series = dvv;
    res.dvv_raw    = dvv_raw;
    res.coherency  = coherency;
    res.amp_smooth = amp_sm;
    res.energy     = sqrt(sum(ref_imf.^2) * sum(cur_imf.^2));
    res.valid_pts  = sum(ok);

    details = struct();
    details.f_c             = f_c;
    details.win_smooth      = win;
    details.coherency       = coherency;
    details.imf_ref         = ref_imf;
    details.imf_cur         = cur_imf;
    details.amp_ref         = abs(z_ref);
    details.amp_cur         = abs(z_cur);
    details.ifreq_ref       = ifreq_ref;
    details.ifreq_cur       = ifreq_cur;
    details.ifreq_mean      = ifreq;
    details.amp_sm          = amp_sm;
    details.phase_wrapped   = phase_wrapped;
    details.phase_unwrapped = phase_unwrapped;
    details.dp_used         = dp;
    details.dvv_raw         = dvv_raw;
    details.dvv_after_amp   = dvv_after_amp;
    details.dvv_after_mad   = dvv_after_mad;
    details.dvv_smoothed    = dvv_smoothed;
    details.amp_lo          = amp_lo;
    details.amp_hi          = amp_hi;
    details.mu_global       = mu_g;
    details.sd_global       = sd_g;
    details.mw_movmean      = mw;
    details.mask_amp        = mask_amp;
    details.mask_mad        = mask_mad;
    details.mask_roi        = mask_roi;
    details.dvv_roi         = dvv_roi;
    details.wgt_roi         = wgt;
    details.mu_roi          = mu_r;
    details.sd_roi          = sd_r;
    details.mask_final_ok   = ok;
    details.final_scalar    = scalar;
end


%% ════════════════════════════════════════════════════════════
%% filter_imfs
%% ════════════════════════════════════════════════════════════
function valid = filter_imfs(imf_results, dvv_max, coh_min, verbose)
    valid = struct([]);
    if isempty(imf_results), return; end

    if verbose
        fprintf('   精筛条件: |dv/v|≤%.2f%%  C≥%.2f\n', dvv_max, coh_min);
    end

    for k = 1 : numel(imf_results)
        r  = imf_results(k);
        ok = ~isnan(r.dvv) && abs(r.dvv) <= dvv_max && r.coherency >= coh_min;
        if ok
            if isempty(valid), valid = r;
            else, valid(end+1) = r; end
        end
        if verbose
            tag = choose(ok, '✅', '❌');
            if isfield(r, 'idx_cur') && r.idx_cur ~= r.idx
                pair_tag = sprintf(' [ref%d↔cur%d]', r.idx, r.idx_cur);
            else
                pair_tag = '';
            end
            fprintf('   ref Mode%d [%s]%s  C=%.4f |dv/v|=%.4f%% → %.5f%%\n', ...
                    r.idx, tag, pair_tag, r.coherency, abs(r.dvv), r.dvv);
        end
    end
    if verbose
        fprintf('   通过: %d/%d\n', numel(valid), numel(imf_results));
    end
end

function s = choose(cond, a, b)
    if cond, s = a; else, s = b; end
end


%% ════════════════════════════════════════════════════════════
%% mute_zero_lag
%% ════════════════════════════════════════════════════════════
function tr = mute_zero_lag(trace, time, mute_end, taper_len)
    tr   = trace(:)';
    time = time(:)';
    tr(time <= mute_end) = 0;
    tm = time > mute_end & time <= mute_end + taper_len;
    if any(tm)
        n    = sum(tm);
        ramp = 0.5 * (1 - cos(pi*(0:n-1)/n));
        tr(tm) = tr(tm) .* ramp;
    end
end

%% ════════════════════════════════════════════════════════════
%   4：robust_unwrap 
%% ════════════════════════════════════════════════════════════
function dp_out = robust_unwrap(dp_raw, amp, percentile, mask_roi)

    dp_out  = dp_raw;
    roi_idx = find(mask_roi);
    if numel(roi_idx) < 4
        dp_out = unwrap(dp_raw);
        return
    end

    dp_roi = unwrap_seg(dp_raw(roi_idx), amp(roi_idx), percentile);
    dp_out(mask_roi)             = dp_roi;
    dp_out(1:roi_idx(1)-1)       = dp_roi(1);
    dp_out(roi_idx(end)+1:end)   = dp_roi(end);
end

function dp_out = unwrap_seg(dp, amp, pct)

    thresh = prctile(amp, max(pct, 20));
    vi     = find(amp > thresh);
    if numel(vi) < 4
        dp_out = unwrap(dp); return
    end

    dv     = dp(vi);
    gaps   = diff(vi);
    gthr   = median(gaps) * 3;
    cum    = 0;
    dvu    = dv;

    for j = 2 : numel(vi)
        d = dv(j) - dv(j-1);
        if gaps(j-1) <= gthr
            if d >  pi, cum = cum - 2*pi; end
            if d < -pi, cum = cum + 2*pi; end
        end
        dvu(j) = dv(j) + cum;
    end
    dp_out = interp1(vi, dvu, 1:numel(dp), 'linear', 'extrap');
end




