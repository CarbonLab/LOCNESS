%% rhodamine_ta_block_slopes.m — TA:rhodamine slope per encounter block, local bracketing background
%
%  Implied-TA method of derive_rhodamine_ta_slope.m, but with a LOCAL background DIC per encounter
%  instead of one median per platform (which mapped background DIC variability into implied TA).
%  MATLAB port of TA_rhodamine_1Dec/profile_blocks/*.py (2 Dec 2026).
%
%  AUVs (sp209, sp210, LRAUV), 0-ZMAX m:
%    1. Profiles: glider ascent per dive; LRAUV half-yo (profile x phase).
%       Encounter profile = max rhodamine > THR_AUV, after release start T0.
%    2. Consecutive encounter profiles (gap <= GAP_H) form a block, capped at BLOCK_H.
%    3. Background: up to N_BR clean profiles (max rho <= THR_AUV) on each side of the block, within
%       BRACKET_H, within DMAX_KM of the patch centre (pre-release profiles allowed), and optionally
%       within DS of the block-mean salinity (DS = Inf turns the check off).
%    4. Each side: DIC = a + b*X on its profiles, X = X_COORD ('z','S','sigma0','const').
%       The before and after fits are blended linearly in time across the block.
%    5. Implied TA = CO2SYSv3(DIC_bg, pH); excess TA = implied TA - TA_bg; OLS of excess TA on rho.
%       95% CI: bootstrap resampling whole profiles within the block.
%  Ship (underway, rho_shifted): BLOCK_H blocks from T0; background = SHIP_BIN_MIN medians of clean
%    points (rho <= THR_SHIP, within DMAX_KM, |dS| <= DS) within the block +/- SHIP_PAD_H, interpolated
%    in time. CI: bootstrap over SHIP_BIN_MIN bins.
%  Patch centre: rho-weighted centroid of underway points with rho >= 0.5 x hourly max (hourly max
%    >= 0.5 ppb) in the study box, 3 h moving median, release position before T0, held constant
%    outside the track.
%  TA_bg: 'TAS' = pre-release bottle TA-S fit (43.96 S + 776.3; matches the Python figure) or
%    'LIAR' = LIARv2 [S O2 T] + BIAS_LIAR (matches derive_rhodamine_ta_slope.m). The choice
%    nearly cancels because the same TA_bg sets both DIC_bg and the excess-TA reference.
%
%  Outputs (OUTDIR): block_slopes_matlab.csv, block_points_matlab.mat (B, BP, settings), figure block_slopes_matlab.png; workspace keeps
%    B (block table), BP (per-block points), LOO (optional background skill), C (patch centre).
% =========================================================================

GDRIVE   = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS';
GDRIVE_DATA = fullfile(GDRIVE, 'data');
OUTDIR   = fullfile(GDRIVE, 'TA_rhodamine_1Dec', 'profile_blocks');

% ---- options (change and re-run) -------------------------------------------
T0          = datenum(2025, 8, 13, 13, 13, 0);   % release start, UTC
PLATFORMS   = {'sp209', 'sp210', 'LRAUV'};
THR_AUV     = 0.3;     % ppb, AUV clean / encounter threshold
THR_SHIP    = 1;       % ppb, ship clean threshold
ZMAX        = 15;      % m
N_BR        = 1;       % clean profiles per side
BRACKET_H   = 12;       % h, max reach of the bracket on each side
GAP_H       = 2;       % h, max gap between encounter profiles in one block
BLOCK_H     = 6;       % h, max block length (also ship block length)
DMAX_KM     = 10;      % km from patch centre for background data
DS          = Inf;     % salinity water-mass check, |S_profile - S_block| <= DS (Inf = off; 0.1 tested)
X_COORD     = 'z';     % background coordinate: 'z' | 'S' | 'sigma0' | 'const'
TA_METHOD   = 'LIAR';   % 'TAS' | 'LIAR'
BIAS_LIAR   = 4.3730;  % umol/kg
SHIP_PAD_H  = 3;       % h, ship background window either side of the block
SHIP_BIN_MIN = 30;     % min, ship background bins and bootstrap clusters
N_BOOT      = 500;
BOTTLE_REF  = [5.14 0.25];
DO_LOO      = false;   % leave-one-profile-out background skill (slow on LRAUV)
YLIM_PLOT   = [-25 30];
PLOT_BLOCK  = {'LRAUV', 1};   % {platform, block number} for the scatter figure; {} to skip

SILICATE_A = 22.2876; PHOSPHATE_A = 1.5289; SILICATE_TAU = 169.08; PHOSPHATE_TAU = 83.57;
nut = @(a, tau, z) a * (1 - exp(-z / tau));
co2opts = {0, 0, 1, 10, 1, 2, 2};   % NH4, H2S, pH scale, K1K2 (LDK00), KSO4, KF, boron
if exist('CO2SYSv3', 'file') ~= 2, error('CO2SYSv3 not found on path.'); end
if strcmp(TA_METHOD, 'LIAR') && exist('LIAR', 'file') ~= 2, error('LIAR not found on path.'); end
rng(1);

%% ---- underway: load, rho_shifted, patch centre ------------------------------
tmp = load(fullfile(GDRIVE_DATA, 'underwayData.mat')); UW = tmp.data;
uw = struct('t', UW.dn(:), 'lat', UW.latitude(:), 'lon', UW.longitude(:), 'S', UW.salinity(:), ...
            'T', UW.temperature(:), 'pH', UW.ph_corrected(:), 'rho', UW.rho_shifted(:), 'O2', UW.oxygen_umol_kg(:), 'z', zeros(numel(UW.dn), 1));
uw.pH(UW.ph_flag(:) ~= 2) = NaN; uw.S(UW.salinity_flag(:) ~= 2) = NaN; uw.T(UW.temperature_flag(:) ~= 2) = NaN;
inbox = uw.lat >= 42.3 & uw.lat <= 42.75 & uw.lon >= -69.8 & uw.lon <= -69.15;

r = inbox & uw.t >= T0 & isfinite(uw.rho) & isfinite(uw.lat);
[hrs, ~, g] = unique(floor(uw.t(r) * 24) / 24);
clat = nan(numel(hrs), 1); clon = clat; la = uw.lat(r); lo = uw.lon(r); rr = uw.rho(r);
for k = 1:numel(hrs)
    ii = g == k; m = max(rr(ii));
    if m < 0.5, continue, end
    s = ii & rr >= 0.5 * m;
    clat(k) = sum(la(s) .* rr(s)) / sum(rr(s)); clon(k) = sum(lo(s) .* rr(s)) / sum(rr(s));
end
k = isfinite(clat); C = table(hrs(k), movmedian(clat(k), 3), movmedian(clon(k), 3), 'VariableNames', {'t', 'lat', 'lon'});
rel = abs(uw.t - T0) <= 10 / 1440 & isfinite(uw.lat);
C = [table(T0 - 1/86400, mean(uw.lat(rel)), mean(uw.lon(rel)), 'VariableNames', {'t', 'lat', 'lon'}); C];
centre = @(t) deal(interp1(C.t, C.lat, min(max(t, C.t(1)), C.t(end))), interp1(C.t, C.lon, min(max(t, C.t(1)), C.t(end))));
fprintf('Release position %.4f N %.4f E; last centre fix %s\n', C.lat(1), C.lon(1), datestr(C.t(end)));

%% ---- point tables per platform ---------------------------------------------
D = struct();
k = inbox & isfinite(uw.pH) & isfinite(uw.S) & isfinite(uw.T) & isfinite(uw.rho);
D.ship = struct2table(structfun(@(v) v(k), uw, 'UniformOutput', false)); D.ship.prof = -ones(height(D.ship), 1);
D.ship.sigma0 = nan(height(D.ship), 1);
for p = PLATFORMS
    switch p{1}
        case {'sp209', 'sp210'}
            mis = struct('sp209', '2507020902', 'sp210', '2508021001');
            D.(p{1}) = loadGliderProfiles(fullfile(GDRIVE_DATA, [mis.(p{1}) '_LocNESS.mat']));
        case 'LRAUV'
            tmp = load(fullfile(GDRIVE_DATA, 'lrauv_corrpH_2Dec26.mat')); L = tmp.lrauv_raw;
            need = {'dn', 'lat', 'lon', 'depth', 's', 't', 'ph_adjusted', 'rhodamine_adjusted', 'oxumolkg_corr', 'sigma0', 'profile', 'phase'};
            have = need(cellfun(@(v) (istable(L) && ismember(v, L.Properties.VariableNames)) || (isstruct(L) && isfield(L, v)), need));
            if numel(have) < numel(need), error('lrauv_raw is missing: %s', strjoin(setdiff(need, have), ', ')); end
            ph_ = L.phase(:); keep = ph_ == 0 | ph_ == 1;
            D.LRAUV = table(L.dn(keep), L.lat(keep), L.lon(keep), L.depth(keep), L.s(keep), L.t(keep), ...
                L.ph_adjusted(keep), L.rhodamine_adjusted(keep), L.oxumolkg_corr(keep), L.sigma0(keep), ...
                2 * L.profile(keep) + ph_(keep), 'VariableNames', {'t', 'lat', 'lon', 'z', 'S', 'T', 'pH', 'rho', 'O2', 'sigma0', 'prof'});
    end
end
srcs = [PLATFORMS, {'ship'}];
for p = srcs
    d = D.(p{1});
    d = d(d.z <= ZMAX & isfinite(d.pH) & isfinite(d.S) & isfinite(d.T) & isfinite(d.rho) & isfinite(d.lat), :);
    d.z = max(d.z, 0);
    if ~strcmp(p{1}, 'ship')   % profile-mean position (LRAUV positions are dead-reckoned)
        [gp, ~] = findgroups(d.prof);
        mlat = splitapply(@mean, d.lat, gp); mlon = splitapply(@mean, d.lon, gp); d.lat = mlat(gp); d.lon = mlon(gp);
    end
    [cla, clo] = centre(d.t);
    d.dist_km = 6371 * hypot(deg2rad(d.lat - cla), deg2rad(d.lon - clo) .* cosd(cla));
    switch TA_METHOD
        case 'TAS',  d.TA_bg = 43.96 * d.S + 776.3;
        case 'LIAR', d.TA_bg = LIAR([d.lon d.lat d.z], [d.S d.O2 d.T], [1 6 7]) + BIAS_LIAR;
    end
    d.DIC = co2(d.TA_bg, d.pH, 1, d, nut, SILICATE_A, SILICATE_TAU, PHOSPHATE_A, PHOSPHATE_TAU, co2opts);
    D.(p{1}) = d;
    fprintf('%-6s %7d pts, %4.0f%% within %g km\n', p{1}, height(d), 100 * mean(d.dist_km <= DMAX_KM), DMAX_KM);
end

%% ---- AUV blocks -------------------------------------------------------------
rows = {}; BP = struct('platform', {}, 'block', {}, 'pts', {}); LOO = table();
for p = PLATFORMS
    d = D.(p{1});
    [gp, pid] = findgroups(d.prof);
    P = table(pid, splitapply(@median, d.t, gp), splitapply(@min, d.t, gp), splitapply(@max, d.t, gp), ...
        splitapply(@max, d.rho, gp), splitapply(@mean, d.S, gp), splitapply(@mean, d.dist_km, gp), ...
        'VariableNames', {'prof', 't', 't0', 't1', 'rmax', 'S', 'dist'});
    P = sortrows(P, 't'); P.clean = P.rmax <= THR_AUV;
    brk = @(ts, te, Sref, excl) brackets(P, ts, te, Sref, excl, N_BR, BRACKET_H, DMAX_KM, DS);

    if DO_LOO   % background skill on clean profiles: predict each from its neighbours
        cand = find(P.clean & P.dist <= DMAX_KM & P.t >= T0 - 1 & P.t <= T0 + 5);
        Xs = {'const', 'z', 'S', 'sigma0'}; acc = {};
        for c = cand'
            [b, a] = brk(P.t0(c), P.t1(c), P.S(c), P.prof(c));
            if isempty(b) && isempty(a), continue, end
            q = d(d.prof == P.prof(c), :);
            for x = Xs
                bg = background(q, d(ismember(d.prof, b), :), d(ismember(d.prof, a), :), x{1});
                ex = co2(bg, q.pH, 2, q, nut, SILICATE_A, SILICATE_TAU, PHOSPHATE_A, PHOSPHATE_TAU, co2opts) - q.TA_bg;
                acc(end+1, :) = {p{1}, P.prof(c), x{1}, sqrt(mean((q.DIC - bg).^2)), mean(ex), std(ex)}; %#ok<SAGROW>
            end
        end
        L1 = cell2table(acc, 'VariableNames', {'platform', 'prof', 'X', 'rmse_DIC', 'mean_excessTA', 'sd_excessTA'});
        LOO = [LOO; L1]; %#ok<AGROW>
        disp(groupsummary(L1, 'X', 'median', {'rmse_DIC', 'sd_excessTA'}))
    end

    % group encounter profiles into blocks
    E = P(~P.clean & P.t >= T0, :); blocks = {}; cur = [];
    for i = 1:height(E)
        if ~isempty(cur) && ((E.t0(i) - E.t1(cur(end))) * 24 > GAP_H || (E.t1(i) - E.t0(cur(1))) * 24 > BLOCK_H)
            blocks{end+1} = cur; cur = []; %#ok<SAGROW>
        end
        cur(end+1) = i; %#ok<SAGROW>
    end
    if ~isempty(cur), blocks{end+1} = cur; end %#ok<SAGROW>

    for k = 1:numel(blocks)
        ids = E.prof(blocks{k}); q = d(ismember(d.prof, ids), :);
        ts = min(q.t); te = max(q.t); [b, a] = brk(ts, te, mean(q.S), []);
        row = {p{1}, k, ts, te, (ts + te) / 2 - T0, numel(ids), height(q), sum(q.rho > THR_AUV), max(q.rho), ...
               mean(q.dist_km), numel(b), numel(a), NaN, NaN, NaN, NaN, NaN, NaN};
        if ~(isempty(b) && isempty(a))
            q.DIC_bg = background(q, d(ismember(d.prof, b), :), d(ismember(d.prof, a), :), X_COORD);
            q.TA_excess = co2(q.DIC_bg, q.pH, 2, q, nut, SILICATE_A, SILICATE_TAU, PHOSPHATE_A, PHOSPHATE_TAU, co2opts) - q.TA_bg;
            [row{13:18}] = fitBlock(q.rho, q.TA_excess, q.prof, N_BOOT);
            BP(end+1) = struct('platform', p{1}, 'block', k, 'pts', q); %#ok<SAGROW>
        end
        rows(end+1, :) = row; %#ok<SAGROW>
    end
end

%% ---- ship blocks ------------------------------------------------------------
d = D.ship; edges = T0:BLOCK_H/24:max(d.t);
for k = 1:numel(edges)
    ts = edges(k); te = ts + BLOCK_H / 24; q = d(d.t >= ts & d.t < te, :);
    if sum(q.rho > THR_SHIP) < 10, continue, end
    Sref = median(q.S(q.rho > THR_SHIP));
    bgp = d(d.t >= ts - SHIP_PAD_H/24 & d.t < te + SHIP_PAD_H/24 & d.rho <= THR_SHIP & d.dist_km <= DMAX_KM & abs(d.S - Sref) <= DS, :);
    row = {'ship', k, ts, te, ts + BLOCK_H/48 - T0, NaN, height(q), sum(q.rho > THR_SHIP), max(q.rho), ...
           mean(q.dist_km), height(bgp), NaN, NaN, NaN, NaN, NaN, NaN, NaN};
    if height(bgp) >= 10
        [gb, tb] = findgroups(floor(bgp.t * 1440 / SHIP_BIN_MIN));
        mb = splitapply(@median, bgp.DIC, gb); tb = (tb + 0.5) * SHIP_BIN_MIN / 1440;
        q.DIC_bg = interp1(tb, mb, min(max(q.t, tb(1)), tb(end)));
        q.TA_excess = co2(q.DIC_bg, q.pH, 2, q, nut, SILICATE_A, SILICATE_TAU, PHOSPHATE_A, PHOSPHATE_TAU, co2opts) - q.TA_bg;
        [row{13:18}] = fitBlock(q.rho, q.TA_excess, floor(q.t * 1440 / SHIP_BIN_MIN), N_BOOT);
        BP(end+1) = struct('platform', 'ship', 'block', k, 'pts', q); %#ok<SAGROW>
    end
    rows(end+1, :) = row; %#ok<SAGROW>
end

B = cell2table(rows, 'VariableNames', {'platform', 'block', 't_start', 't_end', 't_mid_d', 'n_prof', 'n_pts', ...
    'n_gt_thr', 'rho_max', 'dist_km', 'n_before_or_nbg', 'n_after', 'slope', 'intercept', 'se', 'ci_lo', 'ci_hi', 'slope_origin'});
disp(B(:, {'platform', 'block', 't_mid_d', 'rho_max', 'n_before_or_nbg', 'n_after', 'slope', 'ci_lo', 'ci_hi'}))
Bout = B; Bout.t_start = cellstr(datestr(B.t_start, 'yyyy-mm-dd HH:MM')); Bout.t_end = cellstr(datestr(B.t_end, 'yyyy-mm-dd HH:MM'));
writetable(Bout, fullfile(OUTDIR, 'block_slopes_matlab.csv'));
settings = struct('N_BR', N_BR, 'BRACKET_H', BRACKET_H, 'GAP_H', GAP_H, 'BLOCK_H', BLOCK_H, 'DMAX_KM', DMAX_KM, ...
    'DS', DS, 'X_COORD', X_COORD, 'TA_METHOD', TA_METHOD, 'THR_AUV', THR_AUV, 'THR_SHIP', THR_SHIP, 'ZMAX', ZMAX);
save(fullfile(OUTDIR, 'block_points_matlab.mat'), 'B', 'BP', 'settings', '-v7.3');   % read by derive_rhodamine_ta_slope.m

%% ---- figure: slopes vs time and vs block max rhodamine ---------------------
FS = 16;
col = struct('ship', [0 0 0], 'sp209', [0.88 0.54 0.12], 'sp210', [0.16 0.62 0.36], 'LRAUV', [0.11 0.42 0.66]);
figure('Position', [50 50 1800 720]); tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
xvars = {'t_mid_d', 'rho_max'}; xlabs = {'Days since release start', 'Block max rhodamine [ppb]'};
ttl = {'a) slope per encounter block (95% CI)', 'b) same, vs block max rhodamine'};
for j = 1:2
    ax = nexttile; hold on
    yregion(BOTTLE_REF(1) + BOTTLE_REF(2) * [-1 1], 'FaceColor', 'r', 'FaceAlpha', 0.15, 'HandleVisibility', 'off');
    yline(BOTTLE_REF(1), 'r--', 'LineWidth', 2, 'DisplayName', sprintf('bottle %.2f \\pm %.2f', BOTTLE_REF));
    yline(0, 'k:', 'HandleVisibility', 'off');
    for p = srcs
        g = B(strcmp(B.platform, p{1}) & isfinite(B.slope), :); if isempty(g), continue, end
        lo = g.slope - g.ci_lo; hi = g.ci_hi - g.slope;
        nb = ~isfinite(lo); lo(nb) = 1.96 * g.se(nb); hi(nb) = 1.96 * g.se(nb);
        x = g.(xvars{j}); c = col.(p{1});
        errorbar(x, g.slope, lo, hi, 'LineStyle', 'none', 'Color', c, 'LineWidth', 1.2, 'HandleVisibility', 'off');
        two = strcmp(p{1}, 'ship') | (g.n_before_or_nbg > 0 & g.n_after > 0);
        scatter(x(two), g.slope(two), 90, c, 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', p{1});
        scatter(x(~two), g.slope(~two), 90, 'w', 'filled', 'MarkerEdgeColor', c, 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    ylim(YLIM_PLOT); grid on; xlabel(xlabs{j}); title(ttl{j}, 'FontWeight', 'normal');
    if j == 1, ylabel('TA:rhodamine slope [\mumol kg^{-1} ppb^{-1}]'); legend('Location', 'southwest', 'NumColumns', 2); end
    if j == 2, set(ax, 'XScale', 'log'); end
    set(ax, 'FontSize', FS)
end
xlabel(tl, sprintf(['Open symbols: background on one side only. X = %s, TA = %s, DS = %g, N_{BR} = %d, ' ...
    'bracket %g h. Values outside the y-limits are clipped.'], X_COORD, TA_METHOD, DS, N_BR, BRACKET_H), 'FontSize', FS - 1);
exportgraphics(gcf, fullfile(OUTDIR, 'block_slopes_matlab.png'), 'Resolution', 150);

%% ---- optional: scatter of one block -----------------------------------------
if ~isempty(PLOT_BLOCK)
    i = find(strcmp({BP.platform}, PLOT_BLOCK{1}) & [BP.block] == PLOT_BLOCK{2}, 1);
    if isempty(i), warning('Block %s %d has no fit.', PLOT_BLOCK{:});
    else
        q = BP(i).pts; brow = B(strcmp(B.platform, PLOT_BLOCK{1}) & B.block == PLOT_BLOCK{2}, :);
        figure('Position', [80 80 900 700]); hold on
        scatter(q.rho, q.TA_excess, 40, q.z, 'filled', 'MarkerFaceAlpha', 0.6, 'HandleVisibility', 'off')
        xx = linspace(0, max(q.rho), 50);
        plot(xx, brow.intercept + brow.slope * xx, 'k-', 'LineWidth', 2.5, 'DisplayName', sprintf('fit %.2f [%.2f, %.2f]', brow.slope, brow.ci_lo, brow.ci_hi))
        plot(xx, brow.intercept + BOTTLE_REF(1) * xx, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('bottle %.2f', BOTTLE_REF(1)))
        cb = colorbar; cb.Label.String = 'Depth [m]'; set(gca, 'YDir', 'normal', 'FontSize', FS); grid on
        xlabel('Rhodamine [ppb]'); ylabel('Excess TA [\mumol kg^{-1}]'); legend('Location', 'northwest')
        title(sprintf('%s block %d, %s to %s', PLOT_BLOCK{:}, datestr(brow.t_start, 'dd mmm HH:MM'), datestr(brow.t_end, 'HH:MM')), 'FontWeight', 'normal')
    end
end

%% ── Local functions ───────────────────────────────────────────────────
function out = co2(par1, ~, par1type, d, nut, sa, st, pa, pt, opts)
% CO2SYSv3 with par1 = TA (type 1, returns DIC) or DIC (type 2, returns TA), par2 = pH
[A, H] = CO2SYSv3(par1, d.pH, par1type, 3, d.S, d.T, d.T, d.z, d.z, nut(sa, st, d.z), nut(pa, pt, d.z), opts{:});
A(A == -999) = NaN;
if par1type == 1, want = {'TCO2', 'DIC'}; else, want = {'TAlk', 'TA'}; end
j = find(ismember(lower(H), lower(want)), 1);
if isempty(j), error('CO2SYSv3 header %s not found.', want{1}); end
out = A(:, j);
end

function [b, a] = brackets(P, ts, te, Sref, excl, n, h, dmax, ds)
% clean, near-centre (and optionally same-salinity) profiles just before and after [ts te]
ok = P.clean & P.dist <= dmax & abs(P.S - Sref) <= ds & ~ismember(P.prof, excl);
ib = find(ok & P.t < ts & P.t >= ts - h/24); ia = find(ok & P.t > te & P.t <= te + h/24);
b = P.prof(ib(max(1, end-n+1):end)); a = P.prof(ia(1:min(n, end)));
end

function bg = background(q, bef, aft, X)
% DIC_bg at the block points: linear DIC-vs-X fit on each side, blended linearly in time
x = zeros(height(q), 1); if ~strcmp(X, 'const'), x = q.(X); end
if ~isempty(bef), [ab, bb] = sideFit(bef, X); fb = ab + bb * x; end
if ~isempty(aft), [aa, ba] = sideFit(aft, X); fa = aa + ba * x; end
if ~isempty(bef) && ~isempty(aft)
    w = min(max((q.t - mean(bef.t)) / (mean(aft.t) - mean(bef.t)), 0), 1);
    bg = (1 - w) .* fb + w .* fa;
elseif ~isempty(bef), bg = fb; else, bg = fa; end
end

function [a, b] = sideFit(s, X)
if strcmp(X, 'const') || height(s) < 5 || std(s.(X), 'omitnan') < 1e-6, a = median(s.DIC, 'omitnan'); b = 0; return, end
ok = isfinite(s.(X)) & isfinite(s.DIC); p = polyfit(s.(X)(ok), s.DIC(ok), 1); a = p(2); b = p(1);
end

function [s, i, se, lo, hi, s0] = fitBlock(x, y, grp, nboot)
ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok); grp = grp(ok);
p = polyfit(x, y, 1); s = p(1); i = p(2); s0 = sum(x .* y) / sum(x .^ 2); n = numel(x);
se = sqrt(sum((y - polyval(p, x)).^2) / (n - 2) / sum((x - mean(x)).^2));
[gid, ug] = findgroups(grp); G = numel(ug); lo = NaN; hi = NaN;
if G >= 3
    idx = accumarray(gid, (1:n)', [], @(v) {v}); bs = nan(nboot, 1);
    for k = 1:nboot
        ii = vertcat(idx{randi(G, G, 1)});
        if max(x(ii)) > min(x(ii)), pb = polyfit(x(ii), y(ii), 1); bs(k) = pb(1); end
    end
    ci = prctile(bs, [2.5 97.5]); lo = ci(1); hi = ci(2);
end
end

function d = loadGliderProfiles(f)
% ascent-only glider points with dive index, dive-mean position, opt.fl rhodamine and dox O2 on the pH grid
tmp = load(f, 'data'); dat = tmp.data;
c = struct('t', [], 'lat', [], 'lon', [], 'z', [], 'S', [], 'T', [], 'pH', [], 'rho', [], 'O2', [], 'sigma0', [], 'prof', []);
hasSig = isfield(dat.ph, 'sigma0');
for i = 1:numel(dat.ph.time)
    tt = double(dat.ph.time{i}(:));
    if numel(tt) < 2 || isempty(dat.ph.pH_corrected{i}), continue, end
    a = dat.ph.phase{i}(:) == 0; n = sum(a); if n == 0, continue, end
    t0 = dat.time(i, 1) / 86400 + datenum(1970, 1, 1);
    c.t   = [c.t;   t0 + tt(a) / 86400];
    c.lat = [c.lat; repmat(mean(dat.lat(i, :), 'omitmissing'), n, 1)];
    c.lon = [c.lon; repmat(mean(dat.lon(i, :), 'omitmissing'), n, 1)];
    c.z   = [c.z;   dat.ph.depth{i}(a)];
    c.S   = [c.S;   dat.ph.s{i}(a)];
    c.T   = [c.T;   dat.ph.t{i}(a)];
    c.pH  = [c.pH;  dat.ph.pH_corrected{i}(a)];
    c.rho = [c.rho; onGrid(dat.opt.time{i}, dat.opt.fl{i}, tt(a))];
    c.O2  = [c.O2;  onGrid(dat.dox.time{i}, dat.dox.oxumolkg{i}, tt(a))];
    if hasSig, sg = dat.ph.sigma0{i}(:); else, sg = nan(numel(tt), 1); end
    if numel(sg) == numel(tt), c.sigma0 = [c.sigma0; sg(a)]; else, c.sigma0 = [c.sigma0; nan(n, 1)]; end
    c.prof = [c.prof; repmat(i, n, 1)];
end
d = struct2table(c);
end

function v = onGrid(tsrc, vsrc, tq)
v = nan(numel(tq), 1);
if numel(tsrc) < 2 || numel(vsrc) ~= numel(tsrc), return, end
[tu, iu] = unique(double(tsrc(:))); vu = double(vsrc(iu)); ok = isfinite(tu) & isfinite(vu);
if sum(ok) >= 2, v = interp1(tu(ok), vu(ok), double(tq(:)), 'linear', NaN); end
end
