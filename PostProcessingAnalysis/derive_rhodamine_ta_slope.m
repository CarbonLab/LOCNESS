%% derive_rhodamine_ta_slope.m — TA-vs-rhodamine ratio from underway data
%
%  Replicates the two-step empirical patch-TA method already prototyped in
%  underwaySignal.m:
%    1. Estimate a constant background DIC from OUTSIDE-patch underway
%       samples (LIAR TA from S/O2/T, + measured pH -> DIC via CO2SYSv3 --
%       same machinery as estimate_carbonate_chemistry.m /
%       bottle_calibration_check.m).
%    2. Invert CO2SYSv3(DIC_background, pH_measured) -> "implied TA" at
%       EVERY underway point (PAR1TYPE=2 DIC, PAR2TYPE=3 pH). Any TA
%       excursion above background, at constant assumed DIC, shows up as
%       a change in this implied TA.
%    3. Regress implied TA against rho_shifted (see ASSUMPTION 2) to get
%       the ratio: slope = d(TA)/d(rhodamine) [umol/kg per rhodamine unit].
%
%  Differences from underwaySignal.m's prototype:
%    - Background DIC comes from an OUTSIDE-PATCH MASK spanning the whole
%      record (rho_shifted <= RHOD_OUTSIDE_PATCH), not one hardcoded
%      3-hour window on 13 Aug 2025 -- more robust if the deployment spans
%      multiple patch-release events or runs longer than that one date.
%    - Fits ONE overall slope across the whole record. If different
%      release events used different NaOH/rhodamine concentrations, a
%      single global slope averages over that -- flagged, not solved (no
%      release-event metadata available to split on here).
%
%  Output: saves rho_ta_slope, rho_ta_intercept, DIC_background, r2 to
%  data/rhodamine_ta_slope.mat -- loaded by glider_carbonate_pipeline.m to
%  build the patch-aware TA_patch = TA_LIAR + rho_ta_slope * rhodamine.
%
%  ASSUMPTIONS:
%   1. RHOD_OUTSIDE_PATCH = 1, matching compare_surfdeep_carbonate.m's
%      current value (bottle_calibration_check.m used 0.14 -- the more
%      recently edited script's convention is used here).
%   2. rho_shifted (NOT rho_ppb) is used throughout, per instruction --
%      this is the lag-corrected rhodamine field already computed and
%      saved inside underwayData.mat (see underwaySignal.m's
%      lagDetection.m-derived optimal_lag = -4 samples / -8 seconds, pH
%      vs. rhodamine plumbing offset). Not re-derived here, only reused.
%   3. Background TA (for the DIC-estimate step) comes from LIAR using
%      S/O2/T, same call signature used in bottle_calibration_check.m /
%      glider_carbonate_pipeline.m ([sal, doxy, temp], [1,6,7]).
%   4. Nutrients use the same depth-fit as glider_carbonate_pipeline.m,
%      evaluated at depth=0 (underway intake, no recorded depth) --
%      consistent with, but not identical to, the UW_INTAKE_DEPTH=2m used
%      for the pCO2 comparison in compare_surfdeep_carbonate.m. The
%      difference (0 vs 2 m) has a negligible effect on TA/DIC at these
%      nutrient concentrations.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
uw_file = fullfile(GDRIVE_DATA, 'underwayData.mat');

RHOD_OUTSIDE_PATCH = 1;   % see ASSUMPTION 1

% Nutrient depth-fit -- same coefficients as glider_carbonate_pipeline.m /
% compare_surfdeep_carbonate.m (see ASSUMPTION 4).
SILICATE_A   = 22.2876;   PHOSPHATE_A   = 1.5289;
SILICATE_TAU = 169.08;    PHOSPHATE_TAU = 83.57;
nutrient_fit = @(a, tau, depth) a * (1 - exp(-depth / tau));

%% ── Load underway data ────────────────────────────────────────────────
fprintf('Loading %s ...\n', uw_file);
tmpUW = load(uw_file);
UW = tmpUW.data;

UW.ph_corrected(UW.ph_flag ~= 2)       = NaN;
UW.salinity(UW.salinity_flag ~= 2)     = NaN;
UW.temperature(UW.temperature_flag ~= 2) = NaN;

n = numel(UW.rho_shifted);
lat  = UW.latitude(:);   lon  = UW.longitude(:);
sal  = UW.salinity(:);   temp = UW.temperature(:);
doxy = UW.oxygen_umol_kg(:);
ph   = UW.ph_corrected(:);
rho  = UW.rho_shifted(:);          % ASSUMPTION 2 -- lag-corrected, NOT rho_ppb
depth = zeros(n, 1);                % underway intake, nominal surface

fprintf('Loaded %d underway rows\n', n);

%% ── Background TA via LIAR ────────────────────────────────────────────
if exist('LIAR', 'file') ~= 2
    error('LIAR not found on path -- required (LIARv2).');
end
coords = [lon, lat, depth];
has_o2 = sum(~isnan(doxy)) > 0.5 * n;
if has_o2
    fprintf('Running LIAR (with O2)...\n');
    [TA_LIAR, ~] = LIAR(coords, [sal, doxy, temp], [1, 6, 7]);
else
    fprintf('Running LIAR (no O2, S/T only)...\n');
    [TA_LIAR, ~] = LIAR(coords, [sal, temp], [1, 7]);
end
bias_LIAR = 4.3730;

TA_LIAR = TA_LIAR + bias_LIAR ;
fprintf('Applied BIAS of %f to LIAR\n', bias_LIAR);

%% ── Background DIC estimate (outside-patch mask, whole record) ──────────
outside = rho <= RHOD_OUTSIDE_PATCH;
valid_bg = outside & isfinite(TA_LIAR) & isfinite(ph) & isfinite(sal) & isfinite(temp);
fprintf('Background (outside-patch, rho_shifted <= %.2f) samples: %d / %d\n', ...
        RHOD_OUTSIDE_PATCH, sum(valid_bg), n);

if sum(valid_bg) < 10
    error('Fewer than 10 outside-patch samples with valid TA/pH/S/T -- check QC flags and RHOD_OUTSIDE_PATCH.');
end

if exist('CO2SYSv3', 'file') ~= 2
    error('CO2SYSv3 not found on path -- required.');
end

si_bg  = nutrient_fit(SILICATE_A,  SILICATE_TAU,  depth(valid_bg));
po4_bg = nutrient_fit(PHOSPHATE_A, PHOSPHATE_TAU, depth(valid_bg));

[DATA_bg, headers_bg, ~] = CO2SYSv3(TA_LIAR(valid_bg), ph(valid_bg), 1, 3, ...
    sal(valid_bg), temp(valid_bg), temp(valid_bg), depth(valid_bg), depth(valid_bg), ...
    si_bg, po4_bg, 0, 0, 1, 10, 1, 2, 2);
DATA_bg(DATA_bg == -999) = NaN;
DIC_background = median(DATA_bg(:, get_co2sys_col(headers_bg, {'TCO2', 'DIC'})), 'omitmissing');
fprintf('Background DIC estimate (median, outside-patch): %.2f umol/kg\n', DIC_background);

%% ── Implied TA at every point (DIC_background held constant + measured pH) ──
valid_all = isfinite(ph) & isfinite(sal) & isfinite(temp) & isfinite(rho);
n_all = sum(valid_all);
fprintf('Computing implied TA for %d points with valid pH/S/T/rhodamine...\n', n_all);

DIC_const = DIC_background * ones(n_all, 1);
si_all  = nutrient_fit(SILICATE_A,  SILICATE_TAU,  depth(valid_all));
po4_all = nutrient_fit(PHOSPHATE_A, PHOSPHATE_TAU, depth(valid_all));

[DATA_imp, headers_imp, ~] = CO2SYSv3(DIC_const, ph(valid_all), 2, 3, ...
    sal(valid_all), temp(valid_all), temp(valid_all), depth(valid_all), depth(valid_all), ...
    si_all, po4_all, 0, 0, 1, 10, 1, 2, 2);
DATA_imp(DATA_imp == -999) = NaN;
TA_implied = DATA_imp(:, get_co2sys_col(headers_imp, {'TAlk', 'TA'}));

%% ── Regress implied TA vs rho_shifted ─────────────────────────────────
rho_valid = rho(valid_all);
fit_mask = isfinite(TA_implied) & isfinite(rho_valid);
n_fit = sum(fit_mask);
if n_fit < 10
    error('Fewer than 10 points available for the TA-vs-rhodamine regression.');
end

p = polyfit(rho_valid(fit_mask), TA_implied(fit_mask), 1);
rho_ta_slope     = p(1);
rho_ta_intercept = p(2);

yfit    = polyval(p, rho_valid(fit_mask));
ss_res  = sum((TA_implied(fit_mask) - yfit).^2);
ss_tot  = sum((TA_implied(fit_mask) - mean(TA_implied(fit_mask))).^2);
r2      = 1 - ss_res / ss_tot;

fprintf('\n--- TA-rhodamine ratio ---\n');
fprintf('slope     = %.4f  umol/kg per rhodamine unit\n', rho_ta_slope);
fprintf('intercept = %.2f  umol/kg\n', rho_ta_intercept);
fprintf('R2        = %.4f  (n=%d)\n', r2, n_fit);

%% ── Diagnostic figure ──────────────────────────────────────────────────
figure('Position', [80 80 700 550]); hold on
scatter(rho_valid(fit_mask), TA_implied(fit_mask), 15, 'filled', 'MarkerFaceAlpha', 0.35)
xfit = linspace(min(rho_valid(fit_mask)), max(rho_valid(fit_mask)), 100);
plot(xfit, polyval(p, xfit), 'k-', 'LineWidth', 2)
xlabel('Rhodamine, lag-corrected (rho\_shifted)'); ylabel('Implied TA [\mumol kg^{-1}]')
title(sprintf('TA-rhodamine ratio: slope=%.3f, intercept=%.1f, R^2=%.3f, n=%d', ...
              rho_ta_slope, rho_ta_intercept, r2, n_fit))
grid on

%% ── Save ────────────────────────────────────────────────────────────────
outfile = fullfile(GDRIVE_DATA, 'rhodamine_ta_slope.mat');
save(outfile, 'rho_ta_slope', 'rho_ta_intercept', 'DIC_background', 'r2', 'n_fit');
fprintf('\nSaved TA-rhodamine slope to %s\n', outfile);
fprintf('Run glider_carbonate_pipeline.m next -- it loads this file to build TA_patch.\n');

%% ── Local functions ───────────────────────────────────────────────────
function col = get_co2sys_col(headers, candidates)
% Same named-header lookup pattern used throughout this repo (see
% bottle_calibration_check.m / glider_carbonate_pipeline.m).
col = [];
for c = 1:numel(candidates)
    idx = find(strcmpi(headers, candidates{c}), 1);
    if isempty(idx)
        idx = find(contains(lower(headers), lower(candidates{c})), 1);
    end
    if ~isempty(idx)
        col = idx;
        return
    end
end
error(['Could not find any of {%s} in CO2SYSv3 headers. Check `headers` in the ' ...
       'workspace and update get_co2sys_col().'], strjoin(candidates, ', '));
end
