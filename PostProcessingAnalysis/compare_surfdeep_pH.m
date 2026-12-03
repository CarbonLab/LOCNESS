%% compare_surfdeep_pH.m — cross-platform surface/deep pH comparison
%
%  Compares post-correction (new k0) pH from the s209/s210 gliders against
%  LRAUV, underway, and bottle-cast pH (bottle/underway Spec_pH converted
%  to in-situ via CO2SYSv3):
%    surface : 2-10 m depth bin. s209/s210/LRAUV points are additionally
%              required to be within SURF_MAX_DIST_KM and SURF_MAX_DT of
%              some underway ship-track sample — otherwise they're not a
%              fair comparison to the ship's contemporaneous water.
%              Underway/bottle themselves are the reference, not filtered.
%    deep    : an isopycnal (sigma0 target set in ph_pipeline5.m, saved as
%              sigma_deep) rather than a fixed depth — s209 and s210 use
%              different fixed depths for their own k0 correction, so a
%              shared fixed depth isn't a fair cross-mission comparison.
%              Only dive pairs where s209 and s210 were within
%              DEEP_MAX_DIST_KM and DEEP_MAX_DT of EACH OTHER are shown —
%              a lone glider's deep value isn't a cross-platform check.
%              Bottle deep casts are shown independently (not paired).
%
%  Also produces:
%    Fig 2 — surface residuals: each asset (s209, s210, LRAUV) minus the
%            nearest-in-time underway/bottle Spec pH within the surface
%            proximity window.
%    Fig 3 — deep residual: s209 minus s210 at matched dive pairs.
%
%  Prerequisite: run ph_pipeline5.m once per mission first (once with
%  mission = '2507020902', once with mission = '2508021001') — each run
%  saves <mission>_surfdeep_pH.mat to GDRIVE_DATA below.

%% ── Config ─────────────────────────────────────────────────────────────
surf_min = 3;   surf_max = 7;    % near-surface depth bin [m]

surf_max_dist_km = 3;     surf_max_dt = hours(2);     % asset-to-ship-track
deep_max_dist_km = 8;   deep_max_dt = hours(6);   % glider-to-glider

% Everything reads/writes the Google Drive copy of LOCNESS/data, not the
% GitHub repo's local PostProcessingAnalysis/data/ — the two folders have
% near-identical contents/structure and drift out of sync silently.
GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';

lrauv_file  = ['/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/' ...
               'Shared drives/NOPPmCDR/locness_data/lrauv/data_20261202/lrauv_corrected_20261202.csv'];
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');
uw_file     = fullfile(GDRIVE_DATA, 'underwayData.mat');

% ESPER_TSO / CO2SYSv3 must be on path (same requirement as compare_esper_s209.m)

%% ── Glider surface/deep summaries (written by ph_pipeline5.m) ────────────
tmp209 = load(fullfile(GDRIVE_DATA, '2507020902_surfdeep_pH.mat'));
tmp210 = load(fullfile(GDRIVE_DATA, '2508021001_surfdeep_pH.mat'));
s209 = tmp209.surfdeep;
s210 = tmp210.surfdeep;

if ~isfield(tmp209, 'sigma_deep') || ~isfield(tmp210, 'sigma_deep')
    error(['surfdeep_pH.mat is missing sigma_deep/sigma_window — re-run ph_pipeline5.m ' ...
           '(mission = ''2507020902'' and ''2508021001'') with the isopycnal deep-bin ' ...
           'code before running this comparison.']);
end
if tmp209.sigma_deep ~= tmp210.sigma_deep
    warning('sigma_deep differs between saves: s209=%.3f, s210=%.3f — using s209''s value.', ...
            tmp209.sigma_deep, tmp210.sigma_deep);
end
sigma_deep   = tmp209.sigma_deep;
sigma_window = tmp209.sigma_window;

s209.time = datetime(s209.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
s210.time = datetime(s210.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');

% take out rhodamine > 1
d = s209.rhod < 1 ;
s209 = s209(d,:);
d = s210.rhod < 1 ;
s210 = s210(d,:);
%% ── LRAUV (one mean value per ascent) ─────────────────────────────────
% Raw high-rate sensor CSV (dn, hr, depth, ph, ph_adjusted, ...).
% read_lrauv_polaris.m handles the explicit column typing (see that file
% for why detectImportOptions can't be trusted here). lrauv_ascent_means.m
% segments by genuine ascents (shallow turning points in the depth record)
% rather than by continuous-in-time stretches inside the depth band — see
% that file for the "surface enough" / noise-suppression logic.
lrauv_top_min_sep  = minutes(5);   % min time between distinct ascent apexes
lrauv_top_min_prom = 1;            % min prominence [m] to count as a real apex

lrauv_raw = read_lrauv_polaris(lrauv_file);
fprintf('LRAUV: loaded %d rows from %s\n', height(lrauv_raw), lrauv_file);

% recalculate pH using new k0
% ── Load calibration ────────────────────────────────────────────────────
calfile = fullfile(GDRIVE_DATA, 'ph_cal_locness_corrected.csv');
opts = delimitedTextImportOptions('NumVariables', 11);
opts.DataLines     = [2, Inf];
opts.Delimiter     = ',';
opts.VariableNames = {'Mission','FETSN','k0','k2','fp_k0','fp_k1','fp_k2','fp_k3','fp_k4','fp_k5','fp_k6'};
opts.VariableTypes = {'string','string','double','double','double','double','double','double','double','double','double'};
opts.ExtraColumnsRule = 'ignore';
opts.EmptyLineRule    = 'read';
opts = setvaropts(opts, 'FETSN', 'WhitespaceRule', 'preserve');
opts = setvaropts(opts, 'FETSN', 'EmptyFieldRule',  'auto');
ph_cal   = readtable(calfile, opts);

k2     = ph_cal{1, 4};
Pcoefs = ph_cal{1, 6:11}';

% NOTE: lrauv_corrected_20261202.csv renamed pres->p, temp->t, sal->s
% (confirmed against read_lrauv_polaris.m's header note), and has no
% Vrse_adjusted column at all -- Vrse_lagged (the lag/response-time-
% corrected raw voltage) is used in its place per user confirmation, as
% the closest equivalent to what "adjusted" meant in the old pipeline.
k0_lrauv = -0.930783 ;
[~, lrauv_raw.ph_adjusted] = phcalc(lrauv_raw.Vrse_lagged, lrauv_raw.p, lrauv_raw.t, lrauv_raw.s, k0_lrauv, k2, Pcoefs);


% exclude rhodamine >= 1 ppb for the surface comparison only; lrauv_raw stays
% complete (overwriting it here cut 1,269 in-patch rows from saved files, 2 Dec 2026)
d = lrauv_raw.rhodamine < 1 ;

lrauv = lrauv_ascent_means(lrauv_raw(d,:), {'ph_adjusted'}, surf_min, surf_max, ...
                            lrauv_top_min_sep, lrauv_top_min_prom);
lrauv_time = lrauv.time;
lrauv_pH   = lrauv.ph_adjusted;
lrauv_lat  = lrauv.lat;
lrauv_lon  = lrauv.lon;


%% ── Bottles ───────────────────────────────────────────────────────────
bottles = read_bottle_csv(bottle_file);
% take out rhodamine > 1
d = bottles.Rhodamine < 0.5 ;
bottles = bottles(d,:);

b_surf = bottles(bottles.Depth >= surf_min & bottles.Depth <= surf_max & isfinite(bottles.pHext_tot_ph_calc), :);
b_deep = bottles(abs(bottles.sigma0 - sigma_deep) < sigma_window & isfinite(bottles.pHext_tot_ph_calc), :);

%% ── Underway discrete pH (ship's flow-through — surface only) ────────────
%UW = readtable(uw_file, 'VariableNamingRule', 'preserve');
tmpUW = load(uw_file);
UW = tmpUW.data;

UW = UW(~isnan(UW.Spec_pH25C), :);   % rows with discrete spec pH
fprintf('Underway: %d rows with Spec_pH25C\n', height(UW));

UW.time = datetime(UW.time, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');
UW.pHext_tot_ph_calc = UW.pHext_tot_ph_calc;   % already converted to in-situ in the source file
d = UW.rho_shifted <= 1;
UW.pHext_tot_ph_calc(~d) = NaN;   % already converted to in-situ in the source file

%% ── Surface: keep only points near the underway ship track ───────────────
% Underway/bottle are the reference (always "on the ship track" by
% definition) and are not filtered here.
ok209  = near_track(s209.time, s209.lat, s209.lon, UW.time, UW.latitude, UW.longitude, ...
                     surf_max_dist_km, surf_max_dt);
ok210  = near_track(s210.time, s210.lat, s210.lon, UW.time, UW.latitude, UW.longitude, ...
                     surf_max_dist_km, surf_max_dt);
okLRAUV = near_track(lrauv_time, lrauv_lat, lrauv_lon, UW.time, UW.latitude, UW.longitude, ...
                      surf_max_dist_km, surf_max_dt);

s209_surf_t  = s209.time(ok209);    s209_surf_pH  = s209.pH_surf(ok209);
s210_surf_t  = s210.time(ok210);    s210_surf_pH  = s210.pH_surf(ok210);
lrauv_surf_t = lrauv_time(okLRAUV); lrauv_surf_pH = lrauv_pH(okLRAUV);
lrauv_surf_lat = lrauv_lat(okLRAUV); lrauv_surf_lon = lrauv_lon(okLRAUV);

fprintf(['Surface, within %.1f km / %.1f hr of underway track: ' ...
         'S209 %d/%d, S210 %d/%d, LRAUV %d/%d\n'], ...
        surf_max_dist_km, hours(surf_max_dt), ...
        sum(ok209), numel(ok209), sum(ok210), numel(ok210), sum(okLRAUV), numel(okLRAUV));

%% ── Deep: keep only dive pairs where s209 and s210 were near each other ──
v209 = isfinite(s209.pH_deep);
v210 = isfinite(s210.pH_deep);
pairs = match_proximity(s209.time(v209), s209.lat(v209), s209.lon(v209), ...
                         s210.time(v210), s210.lat(v210), s210.lon(v210), ...
                         deep_max_dist_km, deep_max_dt);

s209_deep_idx = find(v209);  s209_deep_idx = s209_deep_idx(pairs.idx1);
s210_deep_idx = find(v210);  s210_deep_idx = s210_deep_idx(pairs.idx2);

s209_deep_t  = s209.time(s209_deep_idx);     s209_deep_pH  = s209.pH_deep(s209_deep_idx);
s210_deep_t  = s210.time(s210_deep_idx);     s210_deep_pH  = s210.pH_deep(s210_deep_idx);
deep_pair_t  = s209_deep_t + (s210_deep_t - s209_deep_t) / 2;
deep_resid   = s209_deep_pH - s210_deep_pH;

fprintf('Deep, matched s209-s210 dive pairs within %.1f km / %.1f hr: %d\n', ...
        deep_max_dist_km, hours(deep_max_dt), height(pairs));

%% ── Plot: surface comparison ─────────────────────────────────────────────
figure('Position', [50 50 1063 500]); hold on
plot(s209_surf_t,  s209_surf_pH,           'o', 'DisplayName', 'S209 (corrected)','linewidth',1.5)
plot(s210_surf_t,  s210_surf_pH,           'o', 'DisplayName', 'S210 (corrected)','linewidth',1.5)
plot(lrauv_surf_t, lrauv_surf_pH,          'o', 'DisplayName', 'LRAUV (surf, avg)','linewidth',1.5)
plot(UW.time,      UW.pHext_tot_ph_calc,      'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway Calc pH (in situ)')
plot(b_surf.time,  b_surf.pHext_tot_ph_calc,  'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle Calc pH (in situ)')
ylabel('pH_{total}'); xlabel('Date'); grid on; legend('Location', 'best')
title(sprintf('Surface (%d\x2013%d m, within %.1f km/%.1f hr of ship track)', ...
              surf_min, surf_max, surf_max_dist_km, hours(surf_max_dt)))
set(gca, 'FontSize', 18)
%% ── Plot: surface residuals vs nearest underway/bottle reference ─────────
ref_time = [UW.time;            b_surf.time];
ref_lat  = [UW.latitude;        b_surf.Latitude];
ref_lon  = [UW.longitude;       b_surf.Longitude];
ref_pH   = [UW.pHext_tot_ph_calc;  b_surf.pHext_tot_ph_calc];

resid209  = s209_surf_pH  - nearest_ref(s209_surf_t,  s209.lat(ok209), s209.lon(ok209), ...
                                         ref_time, ref_lat, ref_lon, ref_pH, surf_max_dist_km, surf_max_dt);
resid210  = s210_surf_pH  - nearest_ref(s210_surf_t,  s210.lat(ok210), s210.lon(ok210), ...
                                         ref_time, ref_lat, ref_lon, ref_pH, surf_max_dist_km, surf_max_dt);
residLRAUV = lrauv_surf_pH - nearest_ref(lrauv_surf_t, lrauv_surf_lat, lrauv_surf_lon, ...
                                         ref_time, ref_lat, ref_lon, ref_pH, surf_max_dist_km, surf_max_dt);

figure('Position', [80 80 900 800]);
tl2 = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, 'Surface residual vs nearest underway/bottle Calc pH', 'FontSize', 18)

bx1 = nexttile; hold on
plot(s209_surf_t, resid209, 'o', 'Color', [0 0.4470 0.7410])
plot_mean_line(s209_surf_t, resid209, [0 0.4470 0.7410])
yline(0, 'k:')
ylabel('\DeltapH'); grid on; title('S209')

bx2 = nexttile; hold on
plot(s210_surf_t, resid210, 'o', 'Color', [0.8500 0.3250 0.0980])
plot_mean_line(s210_surf_t, resid210, [0.8500 0.3250 0.0980])
yline(0, 'k:')
ylabel('\DeltapH'); grid on; title('S210')

bx3 = nexttile; hold on
plot(lrauv_surf_t, residLRAUV, 'o', 'Color', [0.4660 0.6740 0.1880])
plot_mean_line(lrauv_surf_t, residLRAUV, [0.4660 0.6740 0.1880])
yline(0, 'k:')
ylabel('\DeltapH'); xlabel('Date'); grid on; title('LRAUV')

linkaxes([bx1 bx2 bx3], 'x')
linkaxes([bx1 bx2 bx3], 'y')

%% ── Plot: deep comparison + deep residual (matched s209-s210 pairs) ──────
figure('Position', [120 120 1063 700]);
tl3 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl3, 'Deep pH — s209 vs s210 (corrected), matched pairs', 'FontSize', 18)

cx1 = nexttile; hold on
plot(s209_deep_t,  s209_deep_pH,           'o', 'DisplayName', 'S209 (corrected)')
plot(s210_deep_t,  s210_deep_pH,           'o', 'DisplayName', 'S210 (corrected)')
plot(b_deep.time,  b_deep.pHext_tot_ph_calc,  'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle Calc pH (in situ)')
ylabel('pH_{total}'); grid on; legend('Location', 'best')
title(sprintf('Deep (\\sigma_0 = %.2f \\pm %.2f kg/m^3, within %.1f km/%.1f hr of each other)', ...
              sigma_deep, sigma_window, deep_max_dist_km, hours(deep_max_dt)))

cx2 = nexttile; hold on
plot(deep_pair_t, deep_resid, 'o', 'Color', [0.4940 0.1840 0.5560])
plot_mean_line(deep_pair_t, deep_resid, [0.4940 0.1840 0.5560])
yline(0, 'k:')
ylabel('\DeltapH  (S209 - S210)'); xlabel('Date'); grid on
title(sprintf('Deep residual (n=%d)', height(pairs)))

linkaxes([cx1 cx2], 'x')

%% ── Summary stats ─────────────────────────────────────────────────────
fprintf('\n%-22s %8s %8s %8s\n', 'Source', 'n', 'mean', 'std');
report('S209 surf',       s209_surf_pH)
report('S210 surf',       s210_surf_pH)
report('LRAUV surf',      lrauv_surf_pH)
report('Underway surf',   UW.pHext_tot_ph_calc)
report('Calc bottle pH surf',     b_surf.pHext_tot_ph_calc)
report('S209 deep',       s209_deep_pH)
report('S210 deep',       s210_deep_pH)
report('Calc bottle pH deep',     b_deep.pHext_tot_ph_calc)
fprintf('\n%-22s %8s %8s %8s\n', 'Residual', 'n', 'mean', 'std');
report('S209 - ref',      resid209)
report('S210 - ref',      resid210)
report('LRAUV - ref',     residLRAUV)
report('S209 - S210 deep', deep_resid)

%% ── Local functions ───────────────────────────────────────────────────
function report(label, x)
    x = x(isfinite(x));
    fprintf('%-22s %8d %8.4f %8.4f\n', label, numel(x), mean(x), std(x));
end

function plot_mean_line(t, y, clr)
    % Horizontal line at the overall mean, spanning the series' own time
    % range, with the value labeled at the right end.
    ok = isfinite(y) & ~isnat(t);
    if ~any(ok), return; end
    m  = mean(y(ok));
    tt = [min(t(ok)) max(t(ok))];
    plot(tt, [m m], '-', 'Color', clr, 'LineWidth', 2, 'HandleVisibility', 'off')
    text(tt(2)-2, m+ m./100, sprintf('  mean=%.4f', m), 'Color', clr, 'FontSize', 14, ...
         'VerticalAlignment', 'bottom')
end

% haversine_km, near_track, nearest_ref, match_proximity now live as
% standalone functions (shared with surface_salinity_convergence.m).
