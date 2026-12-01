%% compare_underway_bottle_pH.m — underway discrete pH vs. bottle Spec pH
%
%  Focused two-source check: does the underway system's discrete pH
%  (pHext_tot_ph_calc) agree with the bottle-cast spectrophotometric pH
%  (Spec_pH, converted to in-situ T/P via read_bottle_csv.m)? Both are
%  independent of the gliders/LRAUV, so this isolates the underway-vs-
%  bottle agreement from compare_surfdeep_pH.m's broader multi-platform
%  comparison (which folds in S209/S210/LRAUV too).
%
%  Variable choice: pHext_tot_ph_calc, NOT Spec_pH25C/Spec_ph_insituT or
%  pHext_tot_spec_ph -- matches the convention already used everywhere
%  else in this repo (compare_surfdeep_pH.m, compare_esper_s209.m,
%  surface_salinity_convergence.m; compare_esper_s209.m's comment records
%  this was Adam's explicit guidance: use pHext_tot_ph_calc, not the raw
%  Spec pH columns).
%
%  Matching: both series are effectively "on the ship" (underway is
%  continuous flow-through at a fixed shallow intake; bottles are discrete
%  casts), so neither is treated as a fixed reference track the way
%  gliders are in compare_surfdeep_pH.m. Instead this pairs each surface
%  bottle to its nearest-in-space underway sample among candidates within
%  MAX_DT of it (match_proximity), analogous to the s209-vs-s210 deep-pair
%  matching in compare_surfdeep_pH.m.
%
%  Bottles are restricted to the surface bin (SURF_MIN-SURF_MAX m) since
%  the underway intake only samples near-surface water -- deep bottle
%  Spec_pH has no underway counterpart to compare against.
%
%  ASSUMPTIONS:
%   1. No rhodamine-patch masking is applied to the underway pH here.
%      Unlike the glider/AUV comparisons (compare_surfdeep_pH.m,
%      compare_surfdeep_carbonate.m), where rho_shifted <= RHOD_OUTSIDE_
%      PATCH is required because the glider/AUV and the ship are not
%      necessarily in the patch at the same time (so a patch-affected
%      underway sample isn't a fair reference for a glider/AUV point taken
%      outside it), here both the underway intake and the bottle cast are
%      literally the same ship at (nearly) the same place and time -- if
%      one is in the patch, so is the other. Patch-affected pairs are a
%      valid, useful part of this comparison, not a source of bias.
%   2. Bottle QC: Spec_pH_insitu is already NaN'd by read_bottle_csv.m
%      unless Spec_pH_Flag == 2 -- no additional filtering applied here.
%   3. "Reference" for the residual/regression is the bottle Spec pH
%      (lab spectrophotometric measurement); residual = underway - bottle.
%
% =========================================================================

%% ── Config ─────────────────────────────────────────────────────────────
surf_min = 1;   surf_max = 7;       % near-surface bottle depth bin [m]

max_dist_km = 3;   max_dt = hours(2);   % underway-to-bottle match window

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');
uw_file     = fullfile(GDRIVE_DATA, 'underwayData.mat');

% CO2SYSv3/GSW must be on path (read_bottle_csv.m needs CO2SYSv3 for the
% Spec_pH 25C -> in-situ conversion, and GSW for sigma0).

%% ── Bottles ───────────────────────────────────────────────────────────
bottles = read_bottle_csv(bottle_file);

b_surf = bottles(bottles.Depth >= surf_min & bottles.Depth <= surf_max & ...
                  isfinite(bottles.Spec_pH_insitu), :);
fprintf('Bottles: %d surface (%d-%d m) rows with valid Spec_pH_insitu\n', ...
        height(b_surf), surf_min, surf_max);

%% ── Underway discrete pH ─────────────────────────────────────────────
tmpUW = load(uw_file);
UW = tmpUW.data;

UW.time = datetime(UW.time, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');

% No rho_shifted/patch masking here -- see ASSUMPTION 1.
uw_ok = isfinite(UW.pHext_tot_ph_calc);
fprintf('Underway: %d/%d rows with valid pHext_tot_ph_calc\n', sum(uw_ok), height(UW));

UW_t   = UW.time(uw_ok);
UW_lat = UW.latitude(uw_ok);
UW_lon = UW.longitude(uw_ok);
UW_pH  = UW.pHext_tot_ph_calc(uw_ok);

%% ── Match: nearest underway sample to each surface bottle ────────────────
pairs = match_proximity(b_surf.time, b_surf.Latitude, b_surf.Longitude, ...
                         UW_t, UW_lat, UW_lon, max_dist_km, max_dt);

bottle_pH_m = b_surf.Spec_pH_insitu(pairs.idx1);
uw_pH_m     = UW_pH(pairs.idx2);
match_t     = b_surf.time(pairs.idx1);
match_dist  = pairs.dist_km;
match_dt    = pairs.dt_hr;
resid       = uw_pH_m - bottle_pH_m;   % see ASSUMPTION 3

fprintf('Matched %d/%d surface bottles to an underway sample within %.1f km / %.1f hr\n', ...
        height(pairs), height(b_surf), max_dist_km, hours(max_dt));

%% ── Linear fit (underway vs bottle) ───────────────────────────────────
ok_fit = isfinite(bottle_pH_m) & isfinite(uw_pH_m);
p = polyfit(bottle_pH_m(ok_fit), uw_pH_m(ok_fit), 1);
yfit   = polyval(p, bottle_pH_m(ok_fit));
ss_res = sum((uw_pH_m(ok_fit) - yfit).^2);
ss_tot = sum((uw_pH_m(ok_fit) - mean(uw_pH_m(ok_fit))).^2);
r2     = 1 - ss_res / ss_tot;

fprintf('\nLinear fit: underway = %.4f * bottle + %.4f  (R^2 = %.4f, n = %d)\n', ...
        p(1), p(2), r2, sum(ok_fit));

%% ── Plot 1: timeseries overlay ────────────────────────────────────────
figure('Position', [50 50 1063 500]); hold on
plot(UW_t,        UW_pH,               'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway pHext\_tot\_ph\_calc')
plot(b_surf.time, b_surf.Spec_pH_insitu, 'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle Spec pH (in situ)')
ylabel('pH_{total}'); xlabel('Date'); grid on; legend('Location', 'eastoutside')
title(sprintf('Underway vs. bottle pH, surface bottles (%d-%d m)', surf_min, surf_max))

%% ── Plot 2: matched-pair scatter with 1:1 line + linear fit ───────────
figure('Position', [90 90 650 600]); hold on
scatter(bottle_pH_m, uw_pH_m, 40, match_dist, 'filled', 'MarkerEdgeColor', 'k')
cb = colorbar; cb.Label.String = 'match distance [km]';
lims = [min([bottle_pH_m; uw_pH_m], [], 'omitmissing') - 0.02, ...
        max([bottle_pH_m; uw_pH_m], [], 'omitmissing') + 0.02];
plot(lims, lims, 'k--', 'DisplayName', '1:1')
xfit = linspace(lims(1), lims(2), 50);
plot(xfit, polyval(p, xfit), 'r-', 'LineWidth', 2, 'DisplayName', 'linear fit')
xlim(lims); ylim(lims); axis square
xlabel('Bottle Spec pH (in situ)'); ylabel('Underway pHext\_tot\_ph\_calc')
title(sprintf('slope=%.3f, intercept=%.3f, R^2=%.3f, n=%d', p(1), p(2), r2, sum(ok_fit)))
legend('Location', 'southeast')
grid on

%% ── Plot 3: residual vs time ──────────────────────────────────────────
figure('Position', [130 130 1063 450]); hold on
plot(match_t, resid, 'o', 'Color', [0.4940 0.1840 0.5560])
plot_mean_line(match_t, resid, [0.4940 0.1840 0.5560])
yline(0, 'k:')
ylabel('\DeltapH  (underway - bottle)'); xlabel('Date'); grid on
title(sprintf('Underway - bottle residual (n = %d)', sum(isfinite(resid))))

%% ── Summary stats ─────────────────────────────────────────────────────
fprintf('\n%-22s %8s %8s %8s\n', 'Source', 'n', 'mean', 'std');
report('Underway (all)', UW_pH)
report('Bottle surf',    b_surf.Spec_pH_insitu)
report('Underway (matched)', uw_pH_m)
report('Bottle (matched)',   bottle_pH_m)
fprintf('\n%-22s %8s %8s %8s\n', 'Residual', 'n', 'mean', 'std');
report('Underway - bottle', resid)
fprintf('RMSE = %.4f, bias = %.4f, match dist mean/max = %.2f/%.2f km, match dt mean/max = %.2f/%.2f hr\n', ...
        sqrt(mean(resid(isfinite(resid)).^2)), mean(resid, 'omitmissing'), ...
        mean(match_dist, 'omitmissing'), max(match_dist, [], 'omitmissing'), ...
        mean(match_dt, 'omitmissing'), max(match_dt, [], 'omitmissing'));

%% ── Local functions ───────────────────────────────────────────────────
function report(label, x)
    x = x(isfinite(x));
    fprintf('%-22s %8d %8.4f %8.4f\n', label, numel(x), mean(x), std(x));
end

function plot_mean_line(t, y, clr)
    % Horizontal line at the overall mean, spanning the series' own time
    % range, with the value labeled at the right end. Matches
    % compare_surfdeep_pH.m's identical helper.
    ok = isfinite(y) & ~isnat(t);
    if ~any(ok), return; end
    m  = mean(y(ok));
    tt = [min(t(ok)) max(t(ok))];
    plot(tt, [m m], '-', 'Color', clr, 'LineWidth', 2, 'HandleVisibility', 'off')
    text(tt(2)-4, m+0.02, sprintf('  mean=%.4f', m), 'Color', clr, 'FontSize', 11, ...
         'VerticalAlignment', 'bottom')
end

% haversine_km, near_track, nearest_ref, match_proximity are standalone
% functions already on the PostProcessingAnalysis path (shared with
% compare_surfdeep_pH.m / compare_surfdeep_carbonate.m).
