%% derive_rhodamine_ta_slope.m — TA-vs-rhodamine ratio from underway and/or AUV data
%
%  Implied-TA method (from underwaySignal.m), applied to each data source:
%    1. Background DIC: LIAR TA (S/O2/T, + bottle bias) and measured pH in
%       OUTSIDE-PATCH water -> CO2SYSv3 -> median DIC.
%    2. Implied TA at every point = CO2SYSv3(DIC_background, measured pH).
%    3. Regress implied TA on rhodamine -> slope [umol/kg per ppb].
%
%  Sources: 'underway' (ship), 'sp209', 'sp210', 'LRAUV'. All requested
%  sources are fit and stored in slope_table; SLOPE_SOURCE picks which one
%  becomes rho_ta_slope (the value glider_carbonate_pipeline.m uses).
%
%  ASSUMPTIONS (shared by all sources unless noted):
%   A1. Constant DIC. Any pH change relative to background is attributed to
%       added TA at fixed DIC. CO2 uptake raises DIC in the patch, so implied
%       TA is biased LOW as uptake proceeds; the AUV fit window is therefore
%       limited to AUV_WINDOW_D days after the release start.
%   A2. One background DIC per source (median of outside-patch points). This
%       absorbs each platform's absolute pH offset, but natural DIC/pH
%       variability (diel, tidal heave, water masses) becomes scatter in
%       implied TA, which dominates at the low rhodamine values AUVs saw.
%   A3. Underway: outside-patch = rho_shifted <= 1 ppb, whole record, as before.
%       AUVs: outside-patch = rhodamine < AUV_OUTSIDE ppb; points restricted
%       to depth <= AUV_ZMAX m (patch layer), post-release window only.
%   A4. AUV rhodamine and pH are taken as stored: gliders use data.opt.fl and
%       data.ph.pH_corrected from *_LocNESS.mat (18 s pH / 10 s SRF lags and
%       Amanda's calibration already applied; README 20 Aug 2026), ascent
%       only, with opt.fl interpolated onto data.ph.time (no shift, no
%       extrapolation). LRAUV uses rhodamine_adjusted and ph_adjusted from
%       lrauv_corrpH_2Dec26.mat.
%   A5. Glider O2 for LIAR: data.dox.oxumolkg interpolated onto data.ph.time.
%       LRAUV O2: oxumolkg_corr (corrected to sp209).
%   A6. Nutrients from the bottle depth fit (glider_carbonate_pipeline.m);
%       underway at depth 0.
%   A7. 95% CI from a cluster bootstrap by hour (resampling hours, not points,
%       because consecutive samples are not independent).
%
%  Output: data/rhodamine_ta_slope.mat with
%    rho_ta_slope, rho_ta_intercept, DIC_background, r2, n_fit  (selected source;
%       same variable names as before, so glider_carbonate_pipeline.m is unchanged)
%    slope_source, slope_table (all sources), fitdata (points for plotting)
%  Figure: figures/pipeline/all/all_rho_ta_slope_comparison.png
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';

% ---- options ---------------------------------------------------------------
if ~exist('SLOPE_SOURCE', 'var'), SLOPE_SOURCE = 'underway'; end   % which fit becomes rho_ta_slope
SOURCES        = {'underway', 'sp209', 'sp210', 'LRAUV'};          % which to fit
RHOD_OUTSIDE_PATCH = 1;      % ppb, underway outside-patch threshold (A3)
AUV_OUTSIDE    = 0.3;        % ppb, AUV outside-patch threshold (A3)
AUV_ZMAX       = 15;         % m (A3)
AUV_WINDOW_D   = 2.75;       % days after release start (A1); later data are dominated by CO2 uptake and noise
UW_WINDOW_D    = 2.75;       % days after release start for the underway fit (Inf = whole record, as before)
T0             = datenum(2025, 8, 13, 13, 13, 0);   % release start, UTC
BIAS_LIAR      = 4.3730;     % umol/kg, LIAR vs bottle TA (Table 2.4a)
N_BOOT         = 500;
BOTTLE_REF     = [5.14 0.25];   % bottle TA vs CTD rhodamine, rho > 0.5 ppb, 13-16 Aug (Oct 2026 reanalysis)
% per-block results (local bracketing background) from rhodamine_ta_block_slopes.m (block_points_matlab.mat)
UPPER_PANELS   = 'excess';      % 'excess': excess TA vs rho from the blocks, each block on its OWN local DIC
                                % 'implied': old view, implied TA at one constant DIC per platform (no block lines)
BLOCK_DIR      = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/TA_rhodamine_1Dec/profile_blocks';
BLOCK_TMAX_D   = AUV_WINDOW_D;  % only blocks centred within this many days of release are drawn
GOOD_RHOMAX    = 1;             % ppb, "good" AUV block: max rhodamine >= this ...
GOOD_RHOMAX_UW = 3.7;             % ppb, same cutoff for underway (ship) blocks
GOOD_TWO_SIDED = true;          % ... and background bracketed on both sides (ship always counts) ...
GOOD_POSITIVE  = true;          % ... and slope > 0 (note: screening on the slope itself biases the mean high)

SILICATE_A = 22.2876; PHOSPHATE_A = 1.5289; SILICATE_TAU = 169.08; PHOSPHATE_TAU = 83.57;
nut = @(a, tau, z) a * (1 - exp(-z / tau));
co2opts = {0, 0, 1, 10, 1, 2, 2};   % NH4, H2S, pH scale, K1K2 (LDK00), KSO4, KF, boron

if exist('LIAR', 'file') ~= 2,     error('LIAR not found on path (LIARv2).'); end
if exist('CO2SYSv3', 'file') ~= 2, error('CO2SYSv3 not found on path.'); end

rows = cell(0, 9); fitdata = struct();
for s = 1:numel(SOURCES)
    src = SOURCES{s};
    fprintf('\n--- %s ---\n', src);
    switch src
        case 'underway'
            tmp = load(fullfile(GDRIVE_DATA, 'underwayData.mat')); UW = tmp.data;
            UW.ph_corrected(UW.ph_flag ~= 2) = NaN;
            UW.salinity(UW.salinity_flag ~= 2) = NaN;
            UW.temperature(UW.temperature_flag ~= 2) = NaN;
            d = struct('lat', UW.latitude(:), 'lon', UW.longitude(:), 'z', zeros(numel(UW.rho_shifted), 1), ...
                       'S', UW.salinity(:), 'T', UW.temperature(:), 'O2', UW.oxygen_umol_kg(:), ...
                       'pH', UW.ph_corrected(:), 'rho', UW.rho_shifted(:), 't', UW.dn(:));
            use = d.t <= T0 + UW_WINDOW_D;                   % Inf -> whole record (pre-release kept for background)
            outside = d.rho <= RHOD_OUTSIDE_PATCH;
        case {'sp209', 'sp210'}
            mis = struct('sp209', '2507020902', 'sp210', '2508021001');
            d = loadGlider(fullfile(GDRIVE_DATA, [mis.(src) '_LocNESS.mat']));
            use = d.t >= T0 & d.t <= T0 + AUV_WINDOW_D & d.z <= AUV_ZMAX;
            outside = d.rho < AUV_OUTSIDE;
        case 'LRAUV'
            tmp = load(fullfile(GDRIVE_DATA, 'lrauv_corrpH_2Dec26.mat')); L = tmp.lrauv_raw;
            d = struct('lat', L.lat, 'lon', L.lon, 'z', L.depth, 'S', L.s, 'T', L.t, 'O2', L.oxumolkg_corr, ...
                       'pH', L.ph_adjusted, 'rho', L.rhodamine_adjusted, 't', L.dn);
            use = d.t >= T0 & d.t <= T0 + AUV_WINDOW_D & d.z <= AUV_ZMAX;
            outside = d.rho < AUV_OUTSIDE;
    end
    ok = use & isfinite(d.pH) & isfinite(d.S) & isfinite(d.T) & isfinite(d.rho);

    % 1. background DIC from LIAR TA + measured pH, outside-patch points
    bg = ok & outside & isfinite(d.O2);
    TA_L = LIAR([d.lon(bg) d.lat(bg) d.z(bg)], [d.S(bg) d.O2(bg) d.T(bg)], [1 6 7]) + BIAS_LIAR;
    [A, H] = CO2SYSv3(TA_L, d.pH(bg), 1, 3, d.S(bg), d.T(bg), d.T(bg), d.z(bg), d.z(bg), ...
        nut(SILICATE_A, SILICATE_TAU, d.z(bg)), nut(PHOSPHATE_A, PHOSPHATE_TAU, d.z(bg)), co2opts{:});
    A(A == -999) = NaN;
    DICbg = median(A(:, get_co2sys_col(H, {'TCO2', 'DIC'})), 'omitmissing');

    % 2. implied TA at fixed DIC
    [A, H] = CO2SYSv3(DICbg * ones(sum(ok), 1), d.pH(ok), 2, 3, d.S(ok), d.T(ok), d.T(ok), d.z(ok), d.z(ok), ...
        nut(SILICATE_A, SILICATE_TAU, d.z(ok)), nut(PHOSPHATE_A, PHOSPHATE_TAU, d.z(ok)), co2opts{:});
    A(A == -999) = NaN;
    TAi = A(:, get_co2sys_col(H, {'TAlk', 'TA'}));
    x = d.rho(ok); t = d.t(ok);
    f = isfinite(TAi) & isfinite(x); x = x(f); y = TAi(f); t = t(f);

    % 3. fit + cluster bootstrap by hour
    p = polyfit(x, y, 1);
    r2 = 1 - sum((y - polyval(p, x)).^2) / sum((y - mean(y)).^2);
    hr = floor(t * 24); [~, ~, g] = unique(hr); G = max(g);
    idxByHr = accumarray(g, (1:numel(g))', [], @(v) {v});
    bs = nan(N_BOOT, 1); rng(1);
    for b = 1:N_BOOT
        ii = vertcat(idxByHr{randi(G, G, 1)});
        pb = polyfit(x(ii), y(ii), 1); bs(b) = pb(1);
    end
    ci = prctile(bs, [2.5 97.5]);
    fprintf('DIC_bg = %.1f | slope = %.3f [%.3f, %.3f] | R2 = %.3f | n = %d (%d > 0.3 ppb)\n', ...
            DICbg, p(1), ci(1), ci(2), r2, numel(x), sum(x > 0.3));
    rows(end+1, :) = {src, p(1), ci(1), ci(2), p(2), r2, numel(x), sum(x > 0.3), DICbg}; %#ok<SAGROW>
    fitdata.(src) = struct('rho', x, 'TA_implied', y, 't', t, 'p', p);
end

slope_table = cell2table(rows, 'VariableNames', {'source', 'slope', 'ci_lo', 'ci_hi', ...
    'intercept', 'r2', 'n_fit', 'n_rho_gt_0p3', 'DIC_background'});
disp(slope_table)

% ---- selected source -> variables used downstream --------------------------
k = find(strcmp(slope_table.source, SLOPE_SOURCE), 1);
if isempty(k), error('SLOPE_SOURCE ''%s'' was not among SOURCES.', SLOPE_SOURCE); end
rho_ta_slope = slope_table.slope(k); rho_ta_intercept = slope_table.intercept(k);
DIC_background = slope_table.DIC_background(k); r2 = slope_table.r2(k); n_fit = slope_table.n_fit(k);
slope_source = SLOPE_SOURCE;
fprintf('\nrho_ta_slope = %.4f from %s\n', rho_ta_slope, slope_source);

outfile = fullfile(GDRIVE_DATA, 'rhodamine_ta_slope.mat');
save(outfile, 'rho_ta_slope', 'rho_ta_intercept', 'DIC_background', 'r2', 'n_fit', ...
     'slope_source', 'slope_table', 'fitdata');
fprintf('Saved %s\n', outfile);

% ---- comparison figure -----------------------------------------------------
FS = 16;                                   % minimum font size
srcs = slope_table.source; ns = numel(srcs);
isAUV = ~strcmp(srcs, 'underway');
C_PALE = [0.68 0.80 0.93]; C_DARK = [0.05 0.25 0.60];
hv = @(tf) ternary(tf, 'on', 'off');

% ---- block results: slopes (B) and points (BP) ---------------------------------
f = fullfile(BLOCK_DIR, 'block_points_matlab.mat');
if ~isfile(f), error('%s not found: run rhodamine_ta_block_slopes.m first.', f); end
tmp = load(f, 'B', 'BP', 'settings'); BLK = tmp.B; BPall = tmp.BP;
fprintf('Block results from %s (N_BR = %d, X = %s, TA = %s)\n', f, tmp.settings.N_BR, tmp.settings.X_COORD, tmp.settings.TA_METHOD);
BLK.source = strrep(BLK.platform, 'ship', 'underway');
BLK.two = strcmp(BLK.source, 'underway') | (BLK.n_before_or_nbg > 0 & BLK.n_after > 0);
BLK = BLK(isfinite(BLK.slope) & BLK.t_mid_d <= BLOCK_TMAX_D, :);
rhoCut = GOOD_RHOMAX * ones(height(BLK), 1); rhoCut(strcmp(BLK.source, 'underway')) = GOOD_RHOMAX_UW;
BLK.good = BLK.rho_max >= rhoCut & (BLK.two | ~GOOD_TWO_SIDED) & (BLK.slope > 0 | ~GOOD_POSITIVE);
disp(groupsummary(BLK(BLK.good, :), 'source', {'mean', 'std'}, 'slope'))
XP = table();   % points of the kept blocks
for i = 1:numel(BPall)
    src = strrep(BPall(i).platform, 'ship', 'underway');
    if ~any(strcmp(BLK.source, src) & BLK.block == BPall(i).block), continue, end
    q = BPall(i).pts; n = height(q);
    XP = [XP; table(repmat({src}, n, 1), repmat(BPall(i).block, n, 1), q.rho, q.TA_excess, q.t, ...
          'VariableNames', {'source', 'block', 'rho', 'TA_excess', 't'})]; %#ok<AGROW>
end

% ---- shared AUV axis limits (y spans the full LRAUV range) -----------------------
if strcmp(UPPER_PANELS, 'excess')
    ra = XP.rho(~strcmp(XP.source, 'underway')); yref = XP.TA_excess(strcmp(XP.source, 'LRAUV'));
else
    ra = []; for s = find(isAUV)', ra = [ra; fitdata.(srcs{s}).rho]; end %#ok<AGROW>
    yref = fitdata.LRAUV.TA_implied;
end
auvX = [min(0, min(ra)) max(ra) * 1.05];
auvY = [min(yref) max(yref)] + [-0.03 0.03] * (max(yref) - min(yref));

figure('Position', [60 60 1700 950]);
tl = tiledlayout(2, ns, 'TileSpacing', 'compact', 'Padding', 'compact');
if strcmp(UPPER_PANELS, 'excess')
    title(tl, sprintf(['Top: excess TA vs rhodamine, each block on its own local background DIC (blocks \\leq %.3g d; ' ...
          'dark = max rho \\geq %g ppb (underway %g), two-sided, slope > 0)'], BLOCK_TMAX_D, GOOD_RHOMAX, GOOD_RHOMAX_UW), 'FontSize', FS + 2)
else
    title(tl, sprintf(['TA:rhodamine slope from implied TA at constant DIC  ' ...
          '(AUVs: 0-%d m, %.3g d after release; underway: %.3g d)'], AUV_ZMAX, AUV_WINDOW_D, UW_WINDOW_D), 'FontSize', FS + 2)
end
for s = 1:ns
    ax = nexttile; hold on
    g = BLK(strcmp(BLK.source, srcs{s}), :);
    switch UPPER_PANELS
        case 'excess'
            q = XP(strcmp(XP.source, srcs{s}), :);
            scatter(q.rho, q.TA_excess, 40, q.t - T0, 'filled', 'MarkerFaceAlpha', 0.35, 'HandleVisibility', 'off')
            for j = find(~g.good)'     % each block: its own intercept and slope, over its own rho range
                plot([0 g.rho_max(j)], g.intercept(j) + g.slope(j) * [0 g.rho_max(j)], '-', 'Color', C_PALE, 'LineWidth', 1.8, ...
                     'HandleVisibility', hv(j == find(~g.good, 1)), 'DisplayName', sprintf('blocks (n = %d)', sum(~g.good)))
            end
            for j = find(g.good)'
                plot([0 g.rho_max(j)], g.intercept(j) + g.slope(j) * [0 g.rho_max(j)], '-', 'Color', C_DARK, 'LineWidth', 2.8, ...
                     'HandleVisibility', hv(j == find(g.good, 1)), 'DisplayName', sprintf('good blocks (n = %d)', sum(g.good)))
            end
            xx = linspace(0, max([q.rho; 1]), 50);
            if any(g.good)
                plot(xx, mean(g.slope(g.good)) * xx, '--', 'Color', C_DARK, 'LineWidth', 3, ...
                     'DisplayName', sprintf('mean of good: %.2f', mean(g.slope(g.good))))
            end
            plot(xx, BOTTLE_REF(1) * xx, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('bottle slope: %.2f', BOTTLE_REF(1)))
            yline(0, 'k:', 'HandleVisibility', 'off')
            if any(g.good), mtxt = sprintf('good-block mean %.2f (n = %d)', mean(g.slope(g.good)), sum(g.good));
            else, mtxt = 'no good blocks'; end
            title(sprintf('%s: %s', srcs{s}, mtxt), 'FontSize', FS)
            if s == 1, ylabel('Excess TA [\mumol kg^{-1}]'); end
            clim([0 BLOCK_TMAX_D])
        case 'implied'
            q = fitdata.(srcs{s});
            scatter(q.rho, q.TA_implied, 56, q.t - T0, 'filled', 'MarkerFaceAlpha', 0.4, 'HandleVisibility', 'off')
            xx = linspace(min(q.rho), max(q.rho), 50);
            plot(xx, polyval(q.p, xx), 'k-', 'LineWidth', 2.5, 'DisplayName', sprintf('fit: %.2f', q.p(1)))
            plot(xx, q.p(2) + BOTTLE_REF(1) * xx, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('bottle slope: %.2f', BOTTLE_REF(1)))
            title(sprintf('%s: %.2f [%.2f, %.2f], R^2 = %.2f', srcs{s}, slope_table.slope(s), ...
                  slope_table.ci_lo(s), slope_table.ci_hi(s), slope_table.r2(s)), 'FontSize', FS)
            if s == 1, ylabel('Implied TA [\mumol kg^{-1}]'); end
    end
    xlabel('Rhodamine [ppb]')
    if isAUV(s), xlim(auvX); ylim(auvY); end
    legend('Location', 'northwest', 'FontSize', FS - 2)
    set(ax, 'FontSize', FS); grid on
end
cb = colorbar; cb.Label.String = 'Days since release start'; cb.FontSize = FS;

% ---- bottom: single-DIC slope per platform + block slopes ------------------------
ax = nexttile([1 ns]); hold on
fill([0.5 ns+0.5 ns+0.5 0.5], BOTTLE_REF(1) + BOTTLE_REF(2)*[-1 -1 1 1], 'r', 'FaceAlpha', 0.15, ...
     'EdgeColor', 'none', 'DisplayName', 'bottle slope \pm1 SE')
yline(BOTTLE_REF(1), 'r--', 'LineWidth', 2, 'DisplayName', sprintf('bottle TA vs CTD rhodamine (%.2f)', BOTTLE_REF(1)))
errorbar(1:ns, slope_table.slope, slope_table.slope - slope_table.ci_lo, ...
         slope_table.ci_hi - slope_table.slope, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k', ...
         'LineWidth', 2, 'DisplayName', 'single-DIC slope, 95% CI')
for s = 1:ns
    g = BLK(strcmp(BLK.source, srcs{s}), :); xo = s + 0.25;
    scatter(xo * ones(sum(~g.good), 1), g.slope(~g.good), 60, C_PALE, 'filled', 'HandleVisibility', hv(s == 1), ...
            'DisplayName', sprintf('block slopes \\leq %.3g d', BLOCK_TMAX_D))
    scatter(xo * ones(sum(g.good), 1), g.slope(g.good), 80, C_DARK, 'filled', 'HandleVisibility', hv(s == 1), ...
            'DisplayName', sprintf('good blocks (max rho \\geq %g ppb; underway %g)', GOOD_RHOMAX, GOOD_RHOMAX_UW))
    if any(g.good)
        plot(xo + [-0.15 0.15], mean(g.slope(g.good)) * [1 1], '--', 'Color', C_DARK, 'LineWidth', 3, ...
             'HandleVisibility', hv(s == 1), 'DisplayName', 'mean of good blocks')
    end
end
yline(0, 'k:', 'HandleVisibility', 'off')
set(ax, 'XTick', 1:ns, 'XTickLabel', srcs, 'FontSize', FS); xlim([0.5 ns + 0.5])
ylabel('TA:rhodamine slope [\mumol kg^{-1} ppb^{-1}]'); grid on
legend('Location', 'best', 'FontSize', FS - 2)
title(sprintf('Single-DIC slopes (AUVs %.3g d, underway %.3g d) and block slopes', AUV_WINDOW_D, UW_WINDOW_D), 'FontSize', FS)
save_pipeline_fig(gcf, 'rho_ta_slope_comparison', 'all')

%% ── Local functions ───────────────────────────────────────────────────
function out = ternary(tf, a, b)
if tf, out = a; else, out = b; end
end

function d = loadGlider(f)
tmp = load(f, 'data'); dat = tmp.data;
c = struct('t', [], 'z', [], 'S', [], 'T', [], 'O2', [], 'pH', [], 'rho', [], 'lat', [], 'lon', []);
for i = 1:numel(dat.ph.time)
    tt = double(dat.ph.time{i}(:));
    if numel(tt) < 2 || isempty(dat.ph.pH_corrected{i}), continue, end
    a = dat.ph.phase{i}(:) == 0;
    n = sum(a); if n == 0, continue, end
    t0 = dat.time(i, 1) / 86400 + datenum(1970, 1, 1);
    c.t   = [c.t;   t0 + tt(a) / 86400];
    c.z   = [c.z;   dat.ph.depth{i}(a)];
    c.S   = [c.S;   dat.ph.s{i}(a)];
    c.T   = [c.T;   dat.ph.t{i}(a)];
    c.pH  = [c.pH;  dat.ph.pH_corrected{i}(a)];
    c.rho = [c.rho; onGrid(dat.opt.time{i}, dat.opt.fl{i}, tt(a))];
    c.O2  = [c.O2;  onGrid(dat.dox.time{i}, dat.dox.oxumolkg{i}, tt(a))];
    c.lat = [c.lat; repmat(mean(dat.lat(i, :), 'omitmissing'), n, 1)];
    c.lon = [c.lon; repmat(mean(dat.lon(i, :), 'omitmissing'), n, 1)];
end
d = c;
end

function v = onGrid(tsrc, vsrc, tq)
% interpolate onto pH times; no shift (lags already applied), no extrapolation
v = nan(numel(tq), 1);
if numel(tsrc) < 2 || numel(vsrc) ~= numel(tsrc), return, end
[tu, iu] = unique(double(tsrc(:))); vu = double(vsrc(iu)); ok = isfinite(tu) & isfinite(vu);
if sum(ok) >= 2, v = interp1(tu(ok), vu(ok), double(tq(:)), 'linear', NaN); end
end

function col = get_co2sys_col(headers, candidates)
col = [];
for c = 1:numel(candidates)
    idx = find(strcmpi(headers, candidates{c}), 1);
    if isempty(idx), idx = find(contains(lower(headers), lower(candidates{c})), 1); end
    if ~isempty(idx), col = idx; return, end
end
error('Could not find any of {%s} in CO2SYSv3 headers.', strjoin(candidates, ', '));
end
