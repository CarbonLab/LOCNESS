%% surface_salinity_convergence.m — does agreement tighten as the
%  proximity window shrinks? (salinity and pH)
%
%  Sanity check for the proximity-matching approach used in
%  compare_surfdeep_pH.m: if s209/s210/LRAUV really are sampling the same
%  water as the ship when "near" it, they should agree better (smaller RMS
%  residual vs underway/bottle) as the distance/time window tightens. If it
%  doesn't tighten, the residual pH differences seen elsewhere may be about
%  sampling different water rather than real oceanographic signal.
%
%  Salinity is a raw CTD quantity, so that half of this script doesn't
%  touch or depend on ph_pipeline5.m / the k0 correction at all. The pH
%  half does — it reads <mission>_surfdeep_pH.mat, so run ph_pipeline5.m
%  once per mission first (mission = '2507020902' and '2508021001').
%
%  Two independent sweeps per variable: distance (holding time at DT_HOLD)
%  and time (holding distance at DIST_HOLD). Reported as RMS residual and
%  sample count N vs threshold — N always shrinks as the window tightens,
%  so a "convergence" built on a handful of points isn't trustworthy;
%  watch both.

set(groot, ...
'defaultAxesFontSize',20, ...
'DefaultLineLineWidth',2.5, ...
'defaultTextFontSize',20, ...
'defaultTextFontSizeMode','manual', ...
'defaultLegendFontSize',18, ...
'defaultLegendFontSizeMode','manual' ...
)

%% ── Config ─────────────────────────────────────────────────────────────
surf_min = 1;   surf_max = 7;    % near-surface depth bin [m], matches compare_surfdeep_pH.m

dist_hold = 3;        % km  — held fixed while sweeping time
dt_hold   = hours(2); % held fixed while sweeping distance

dist_sweep = [0.25 0.5 1 1.5 2 3 5 8];             % km
dt_sweep   = hours([0.25 0.5 1 1.5 2 3 4 6]);      % hr

% RMS at small N is unstable (one point can dominate it) — thresholds with
% fewer than N_FLOOR matches are left off the RMS/median lines (still shown
% in the N panel, with N_FLOOR marked, so you can see what got dropped and
% why). Set to 1 to effectively disable.
n_floor = 5;

lrauv_top_min_sep  = minutes(5);   % same ascent-segmentation params as compare_surfdeep_pH.m
lrauv_top_min_prom = 1;

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';

lrauv_file  = ['/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/' ...
               'Shared drives/NOPPmCDR/locness_data/lrauv/data_20260820/lrauv_corrected_20261201.csv'];
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');
uw_file     = fullfile(GDRIVE_DATA, '20260816_underway_phcorr.csv');

% CO2SYSv3 must be on path (read_bottle_csv.m needs it for Spec_pH_insitu)

%% ── Gliders: per-dive surface salinity, straight from _LocNESS.mat ───────
% Independent of ph_pipeline5.m — salinity doesn't need the k0 correction.
sal209 = glider_surface_salinity(fullfile(GDRIVE_DATA, '2507020902_LocNESS.mat'), surf_min, surf_max);
sal210 = glider_surface_salinity(fullfile(GDRIVE_DATA, '2508021001_LocNESS.mat'), surf_min, surf_max);

%% ── Gliders: per-dive surface pH, from ph_pipeline5.m's saved summary ────
tmp209 = load(fullfile(GDRIVE_DATA, '2507020902_surfdeep_pH.mat'));
tmp210 = load(fullfile(GDRIVE_DATA, '2508021001_surfdeep_pH.mat'));
ph209 = tmp209.surfdeep;
ph210 = tmp210.surfdeep;
ph209.time = datetime(ph209.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
ph210.time = datetime(ph210.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');

%% ── LRAUV: one mean per ascent, for both variables at once ───────────────
% NOTE: lrauv_corrected_20261201.csv renamed 'sal' -> 's' (confirmed
% against read_lrauv_polaris.m's header note) -- updated here and at the
% assets_sal.val reference below to match.
lrauv_raw = read_lrauv_polaris(lrauv_file);
lrauv = lrauv_ascent_means(lrauv_raw, {'s', 'ph_adjusted'}, surf_min, surf_max, ...
                            lrauv_top_min_sep, lrauv_top_min_prom);

%% ── Bottles + underway (reference pools) ──────────────────────────────
bottles = read_bottle_csv(bottle_file);
b_surf  = bottles(bottles.Depth >= surf_min & bottles.Depth <= surf_max, :);

UW = readtable(uw_file, 'VariableNamingRule', 'preserve');
UW.time = datetime(UW.time, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');
UW.pHext_tot_ph_calc = UW.pHext_tot_ph_calc;   % already converted to in-situ in the source file

uw_sal_ok = isfinite(UW.salinity);
uw_ph_ok  = isfinite(UW.Spec_pH25C);
b_sal_ok  = isfinite(b_surf.CTDSAL);
b_ph_ok   = isfinite(b_surf.Spec_pH_insitu);

ref_sal.time = [UW.time(uw_sal_ok);      b_surf.time(b_sal_ok)];
ref_sal.lat  = [UW.latitude(uw_sal_ok);  b_surf.Latitude(b_sal_ok)];
ref_sal.lon  = [UW.longitude(uw_sal_ok); b_surf.Longitude(b_sal_ok)];
ref_sal.val  = [UW.salinity(uw_sal_ok);  b_surf.CTDSAL(b_sal_ok)];

ref_ph.time = [UW.time(uw_ph_ok);           b_surf.time(b_ph_ok)];
ref_ph.lat  = [UW.latitude(uw_ph_ok);       b_surf.Latitude(b_ph_ok)];
ref_ph.lon  = [UW.longitude(uw_ph_ok);      b_surf.Longitude(b_ph_ok)];
ref_ph.val  = [UW.pHext_tot_ph_calc(uw_ph_ok); b_surf.Spec_pH_insitu(b_ph_ok)];

fprintf('Reference pool — salinity: %d underway + %d bottle; pH: %d underway + %d bottle\n', ...
        sum(uw_sal_ok), sum(b_sal_ok), sum(uw_ph_ok), sum(b_ph_ok));

%% ── Sweep + plot: salinity ────────────────────────────────────────────
assets_sal = struct('name', {'S209', 'S210', 'LRAUV'}, ...
                     'time', {sal209.time, sal210.time, lrauv.time}, ...
                     'lat',  {sal209.lat,  sal210.lat,  lrauv.lat}, ...
                     'lon',  {sal209.lon,  sal210.lon,  lrauv.lon}, ...
                     'val',  {sal209.sal,  sal210.sal,  lrauv.s});

[rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt] = run_sweep( ...
    assets_sal, ref_sal, dist_sweep, dt_hold, dt_sweep, dist_hold, n_floor);
plot_convergence('salinity', assets_sal, dist_sweep, dt_sweep, dist_hold, dt_hold, ...
    rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt, n_floor);

%% ── Sweep + plot: pH ──────────────────────────────────────────────────
assets_ph = struct('name', {'S209', 'S210', 'LRAUV'}, ...
                    'time', {ph209.time, ph210.time, lrauv.time}, ...
                    'lat',  {ph209.lat,  ph210.lat,  lrauv.lat}, ...
                    'lon',  {ph209.lon,  ph210.lon,  lrauv.lon}, ...
                    'val',  {ph209.pH_surf, ph210.pH_surf, lrauv.ph_adjusted});

[rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt] = run_sweep( ...
    assets_ph, ref_ph, dist_sweep, dt_hold, dt_sweep, dist_hold, n_floor);
plot_convergence('pH', assets_ph, dist_sweep, dt_sweep, dist_hold, dt_hold, ...
    rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt, n_floor);

%% ── Local functions ───────────────────────────────────────────────────
function [rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt] = run_sweep( ...
        assets, ref, dist_sweep, dt_hold, dt_sweep, dist_hold, n_floor)
    % Each point's nearest-in-time match is computed ONCE per sweep axis, at
    % the loosest cap, and then just re-thresholded by that match's own
    % recorded distance/dt below — never re-searched per threshold. Re-
    % searching at every threshold lets the selected reference point flip to
    % a different one (closer in time, farther in space) as soon as it
    % becomes admissible, which produces spurious non-monotonic jumps in RMS
    % that have nothing to do with real convergence.
    %
    % RMS and the median absolute residual are both reported: RMS squares
    % the residual, so one outlier at small N can dominate it; the median is
    % far less sensitive to that. Thresholds with fewer than N_FLOOR matches
    % get NaN'd out of both (N itself is still returned unmasked).
    n_asset  = numel(assets);
    dist_cap = max(dist_sweep);
    dt_cap   = max(dt_sweep);

    rms_vs_dist    = nan(numel(dist_sweep), n_asset);
    medabs_vs_dist = nan(numel(dist_sweep), n_asset);
    n_vs_dist      = nan(numel(dist_sweep), n_asset);
    rms_vs_dt      = nan(numel(dt_sweep),   n_asset);
    medabs_vs_dt   = nan(numel(dt_sweep),   n_asset);
    n_vs_dt        = nan(numel(dt_sweep),   n_asset);

    for a = 1:n_asset
        [r, d_actual, ~] = nearest_ref_full(assets(a).time, assets(a).lat, assets(a).lon, ...
                                             ref.time, ref.lat, ref.lon, ref.val, dist_cap, dt_hold);
        resid_all = assets(a).val - r;
        for k = 1:numel(dist_sweep)
            m = isfinite(resid_all) & d_actual <= dist_sweep(k);
            n_vs_dist(k, a) = sum(m);
            if n_vs_dist(k, a) >= n_floor
                rms_vs_dist(k, a)    = sqrt(mean(resid_all(m).^2, 'omitmissing'));
                medabs_vs_dist(k, a) = median(abs(resid_all(m)), 'omitmissing');
            end
        end

        [r, ~, dt_actual] = nearest_ref_full(assets(a).time, assets(a).lat, assets(a).lon, ...
                                              ref.time, ref.lat, ref.lon, ref.val, dist_hold, dt_cap);
        resid_all = assets(a).val - r;
        for k = 1:numel(dt_sweep)
            m = isfinite(resid_all) & dt_actual <= hours(dt_sweep(k));
            n_vs_dt(k, a) = sum(m);
            if n_vs_dt(k, a) >= n_floor
                rms_vs_dt(k, a)    = sqrt(mean(resid_all(m).^2, 'omitmissing'));
                medabs_vs_dt(k, a) = median(abs(resid_all(m)), 'omitmissing');
            end
        end
    end
end

function plot_convergence(varname, assets, dist_sweep, dt_sweep, dist_hold, dt_hold, ...
        rms_vs_dist, medabs_vs_dist, n_vs_dist, rms_vs_dt, medabs_vs_dt, n_vs_dt, n_floor)
    n_asset = numel(assets);
    clr = lines(n_asset);

    figure('Position', [50 50 1200 800]);
    tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Surface %s agreement vs proximity threshold  (o=RMS, x--=median|resid|, N\\geq%d)', ...
                       varname, n_floor), 'FontSize', 22)

    ax1 = nexttile; hold on
    for a = 1:n_asset
        plot(dist_sweep, rms_vs_dist(:, a),    'o-',  'Color', clr(a, :), 'DisplayName', assets(a).name)
        plot(dist_sweep, medabs_vs_dist(:, a), 'x--', 'Color', clr(a, :), 'HandleVisibility', 'off')
    end
    xlabel('distance threshold [km]'); ylabel(sprintf('%s residual', varname)); grid on
    legend('Location', 'best')
    title(sprintf('vs distance (time held at %.1f hr)', hours(dt_hold)))

    ax2 = nexttile; hold on
    for a = 1:n_asset
        plot(dt_sweep / hours(1), rms_vs_dt(:, a),    'o-',  'Color', clr(a, :), 'DisplayName', assets(a).name)
        plot(dt_sweep / hours(1), medabs_vs_dt(:, a), 'x--', 'Color', clr(a, :), 'HandleVisibility', 'off')
    end
    xlabel('time threshold [hr]'); ylabel(sprintf('%s residual', varname)); grid on
    legend('Location', 'best')
    title(sprintf('vs time (distance held at %.1f km)', dist_hold))

    ax3 = nexttile; hold on
    for a = 1:n_asset
        plot(dist_sweep, n_vs_dist(:, a), 'o-', 'Color', clr(a, :), 'DisplayName', assets(a).name)
    end
    yline(n_floor, 'k:', 'DisplayName', sprintf('N floor = %d', n_floor))
    xlabel('distance threshold [km]'); ylabel('N matched'); grid on
    legend('Location', 'best')

    ax4 = nexttile; hold on
    for a = 1:n_asset
        plot(dt_sweep / hours(1), n_vs_dt(:, a), 'o-', 'Color', clr(a, :), 'DisplayName', assets(a).name)
    end
    yline(n_floor, 'k:', 'DisplayName', sprintf('N floor = %d', n_floor))
    xlabel('time threshold [hr]'); ylabel('N matched'); grid on
    legend('Location', 'best')

    linkaxes([ax1 ax3], 'x')
    linkaxes([ax2 ax4], 'x')
end
