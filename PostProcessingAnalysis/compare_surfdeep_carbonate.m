%% compare_surfdeep_carbonate.m — cross-platform surface/deep TA & DIC comparison
%
%  Companion to compare_surfdeep_pH.m, same structure, for TA and DIC:
%    surface : 2-10 m depth bin. s209/s210 points are additionally required
%              to be within SURF_MAX_DIST_KM and SURF_MAX_DT of some
%              underway sample -- otherwise they're not a fair comparison
%              to the ship's contemporaneous water. Underway/bottle
%              themselves are the reference, not filtered.
%    deep    : an isopycnal (sigma0 target set in glider_carbonate_pipeline.m,
%              saved as sigma_deep) rather than a fixed depth, same
%              rationale as compare_surfdeep_pH.m. Only s209/s210 dive
%              pairs within DEEP_MAX_DIST_KM/DEEP_MAX_DT of EACH OTHER are
%              shown. Bottle deep casts are shown independently.
%
%  No LRAUV panel here (unlike compare_surfdeep_pH.m) -- LRAUV in this repo
%  only carries a pH sensor, no TA/DIC.
%
%  TA reference sources:
%    - Underway HydroFIA (continuous, RAW -- not bias-corrected to bottle
%      here; see underwaySignal.m for that regression if a corrected
%      version is needed. Plotted alongside underway discrete TA so the
%      offset is visible rather than silently applying a correction.)
%    - Underway discrete TA (periodic validation samples within the same
%      underway record)
%    - Bottle TA (LOC02 casts, outside-patch only -- see ASSUMPTION 1)
%
%  DIC reference sources:
%    - Underway discrete DIC
%    - Bottle DIC (outside-patch only)
%
%  pCO2 / fCO2 -- SURFACE ONLY, no deep panel. Two DIFFERENT kinds of
%  reference, kept in separate figures so they aren't confused:
%
%    (a) TA+DIC-derived "reference" pCO2 (Figs 7-8) -- neither bottle casts
%        nor the underway system measure pCO2 directly at these two points,
%        so a reference is computed from TA+DIC (both measured) via
%        CO2SYSv3:
%          - Bottle: b_surf.TA + b_surf.DIC + the bottle's OWN measured
%            Silicate/Phosphate (real per-sample nutrients, not the fit)
%          - Underway: ta_discrete + dic_discrete, silicate/phosphate from
%            the glider_carbonate_pipeline.m depth-fit at UW_INTAKE_DEPTH
%            (nominal, see ASSUMPTION 3), since neither is measured there.
%        This checks the algorithm chain's OWN internal consistency (LIAR
%        TA + measured pH -> pCO2 via CO2SYSv3) against a reference built
%        from two DIFFERENT measured quantities (TA+DIC) run through the
%        same CO2SYSv3 machinery -- not an independent sensor check.
%
%    (b) REAL measured fCO2 (Figs 9-10) -- the underway ph-discrete CSV
%        (UW_XCO2_FILE, same file compare_surfdeep_pH.m/compare_esper_s209.m
%        use for pH) also carries a full underway CO2 equilibrator system:
%        fCO2_SW_SST_uatm (seawater fCO2 at SST, QC'd via WOCE_QC_FLAG==2),
%        xCO2_EQU_ppm/xCO2_ATM_ppm, etc. This IS an independent instrument
%        measurement, compared directly against s209/s210 pCO2_surf (fCO2
%        vs. pCO2 differ by <~0.5% in this range -- not re-extracting fCO2
%        from CO2SYSv3 for this comparison, see ASSUMPTION 4).
%
%  Prerequisite: run glider_carbonate_pipeline.m once per mission first
%  (mission = '2507020902' and '2508021001') -- each run saves
%  <mission>_surfdeep_carbonate.mat to GDRIVE_DATA below.
%
%  ASSUMPTIONS:
%   1. Bottle TA/DIC restricted to OUTSIDE the alkalinity patch
%      (Rhodamine <= RHOD_OUTSIDE_PATCH), matching bottle_calibration_check.m
%      -- patch samples have real, algorithm-independent TA elevation from
%      the NaOH addition and aren't informative about glider/underway
%      background-water agreement.
%   2. read_bottle_csv.m already QCs Spec_pH but not TA/DIC -- both are
%      flag-masked here (TA_Flag==2, DIC_Flag==2), matching
%      bottle_calibration_check.m / bottleData.m convention. Silicate/
%      Phosphate are similarly masked here on Nutrients_Flag==2.
%   3. Underway reference pCO2 uses UW_INTAKE_DEPTH = 2 m (matching
%      surf_min) as the depth argument to the same nutrient depth-fit used
%      in glider_carbonate_pipeline.m, since the underway flow-through
%      system has no recorded intake depth and no nutrient sensor. This is
%      a coarser approximation than the bottle-based reference (which uses
%      each sample's own real Silicate/Phosphate) -- flagged rather than
%      silently treated as equally solid.
%   4. Real fCO2 QC: UWCO2.WOCE_QC_FLAG == 2 taken as "good", matching the
%      flag==2 convention used for every other QC field in this repo
%      (Spec_pH_Flag, TA_Flag, DIC_Flag, Nutrients_Flag, ta_hydrofia_flag,
%      ...). Also excluded: rho_ppb > RHOD_OUTSIDE_PATCH (the alkalinity
%      patch changes TA at ~constant DIC, which directly shifts fCO2 -- a
%      patch-contaminated fCO2 reading isn't background water). fCO2 (not
%      pCO2) is compared directly against the glider's pCO2_surf without
%      converting -- they differ by <~0.5% at these concentrations/SST,
%      well under the residuals this comparison is meant to detect.

set(groot, ...
'defaultAxesFontSize',20, ...
'DefaultLineLineWidth',2.5, ...
'defaultTextFontSize',20, ...
'defaultTextFontSizeMode','manual', ...
'defaultLegendFontSize',18, ...
'defaultLegendFontSizeMode','manual' ...
)
%% ── Config ─────────────────────────────────────────────────────────────
surf_min = 1;   surf_max = 7;    % near-surface depth bin [m] -- matches glider_carbonate_pipeline.m

surf_max_dist_km = 3;   surf_max_dt = hours(2);   % asset-to-underway-track
deep_max_dist_km = 8;   deep_max_dt = hours(6);   % glider-to-glider

RHOD_OUTSIDE_PATCH = 1;   % matches bottle_calibration_check.m / bottleData.m

% Nutrient depth-fit -- same coefficients as glider_carbonate_pipeline.m,
% used here only for the underway reference pCO2 (see ASSUMPTION 3).
SILICATE_A   = 22.2876;   PHOSPHATE_A   = 1.5289;
SILICATE_TAU = 169.08;    PHOSPHATE_TAU = 83.57;
nutrient_fit = @(a, tau, depth) a * (1 - exp(-depth / tau));
UW_INTAKE_DEPTH = 1;   % m, nominal -- see ASSUMPTION 3, matching surf_min

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');
uw_file     = fullfile(GDRIVE_DATA, 'underwayData.mat');
uw_xco2_file = fullfile(GDRIVE_DATA, '20260816_underway_phcorr.csv');   % real underway CO2 system, see ASSUMPTION 4

% read_bottle_csv.m and this script's own CO2SYSv3 calls require CO2SYSv3 on path

%% ── Glider surface/deep carbonate summaries (written by glider_carbonate_pipeline.m) ──
tmp209 = load(fullfile(GDRIVE_DATA, '2507020902_surfdeep_carbonate.mat'));
tmp210 = load(fullfile(GDRIVE_DATA, '2508021001_surfdeep_carbonate.mat'));
s209 = tmp209.surfdeep_carb;
s210 = tmp210.surfdeep_carb;

if tmp209.sigma_deep ~= tmp210.sigma_deep
    warning('sigma_deep differs between saves: s209=%.3f, s210=%.3f -- using s209''s value.', ...
            tmp209.sigma_deep, tmp210.sigma_deep);
end
sigma_deep   = tmp209.sigma_deep;
sigma_window = tmp209.sigma_window;

s209.time = datetime(s209.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
s210.time = datetime(s210.time_unix, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');

%% ── Bottles ───────────────────────────────────────────────────────────
bottles = read_bottle_csv(bottle_file);   % adds Spec_pH_insitu, sigma0 -- see ASSUMPTION 2

bottles.TA(bottles.TA_Flag ~= 2)   = NaN;
bottles.DIC(bottles.DIC_Flag ~= 2) = NaN;
bottles.Silicate(bottles.Nutrients_Flag ~= 2)  = NaN;   % see ASSUMPTION 2
bottles.Phosphate(bottles.Nutrients_Flag ~= 2) = NaN;
outside_patch = bottles.Rhodamine <= RHOD_OUTSIDE_PATCH;

b_surf = bottles(bottles.Depth >= surf_min & bottles.Depth <= surf_max & outside_patch, :);
b_deep = bottles(abs(bottles.sigma0 - sigma_deep) < sigma_window & outside_patch, :);

fprintf('Bottle: %d surf (outside patch, TA or DIC finite), %d deep\n', ...
        sum(isfinite(b_surf.TA) | isfinite(b_surf.DIC)), sum(isfinite(b_deep.TA) | isfinite(b_deep.DIC)));

%% ── Reference pCO2 from measured TA+DIC (bottle: real nutrients; underway: fit) ──
b_surf.pCO2 = nan(height(b_surf), 1);
v_bpco2 = isfinite(b_surf.TA) & isfinite(b_surf.DIC) & isfinite(b_surf.Silicate) & isfinite(b_surf.Phosphate);
if any(v_bpco2)
    [DATA_b, headers_b, ~] = CO2SYSv3(b_surf.TA(v_bpco2), b_surf.DIC(v_bpco2), 1, 2, ...
        b_surf.CTDSAL(v_bpco2), b_surf.CTDTEMP_ITS90(v_bpco2), b_surf.CTDTEMP_ITS90(v_bpco2), ...
        b_surf.CTDPRES(v_bpco2), b_surf.CTDPRES(v_bpco2), ...
        b_surf.Silicate(v_bpco2), b_surf.Phosphate(v_bpco2), 0, 0, 1, 10, 1, 2, 2);
    DATA_b(DATA_b == -999) = NaN;
    b_surf.pCO2(v_bpco2) = DATA_b(:, get_co2sys_col(headers_b, {'pCO2in', 'pCO2'}));
end
fprintf('Bottle reference pCO2 (surf, TA+DIC+real nutrients all finite): n=%d\n', sum(v_bpco2));

%% ── Underway (continuous HydroFIA TA + discrete TA/DIC validation samples) ──
tmpUW = load(uw_file);
UW = tmpUW.data;

UW.ta_hydrofia(UW.ta_hydrofia_flag ~= 2) = NaN;
UW.ta_discrete(UW.ta_discrete_flag ~= 2) = NaN;
UW.dic_discrete(UW.dic_discrete_flag ~= 2) = NaN;

UW.datetime_utc.TimeZone = 'UTC';

% don't compute for altered TA - if rhodamine is present, skip that
uw_ta_disc  = ~isnan(UW.ta_discrete) & UW.rho_shifted <= 1;
uw_dic_disc = ~isnan(UW.dic_discrete) & UW.rho_shifted <= 1;
uw_hy       = ~isnan(UW.ta_hydrofia) & UW.rho_shifted <= 1;

fprintf('Underway: %d rows HydroFIA TA, %d rows discrete TA, %d rows discrete DIC\n', ...
        sum(uw_hy), sum(uw_ta_disc), sum(uw_dic_disc));

% Reference pCO2 from ta_discrete + dic_discrete where both are present at
% the same row -- nutrients from the depth-fit at UW_INTAKE_DEPTH (ASSUMPTION 3).
UW.pCO2_discrete = nan(numel(UW.ta_discrete), 1);
uw_pco2_valid = uw_ta_disc & uw_dic_disc;
if any(uw_pco2_valid)
    n_uwp = sum(uw_pco2_valid);
    si_uw  = nutrient_fit(SILICATE_A,  SILICATE_TAU,  UW_INTAKE_DEPTH) * ones(n_uwp, 1);
    po4_uw = nutrient_fit(PHOSPHATE_A, PHOSPHATE_TAU, UW_INTAKE_DEPTH) * ones(n_uwp, 1);
    depth_uw = UW_INTAKE_DEPTH * ones(n_uwp, 1);
    [DATA_uw, headers_uw, ~] = CO2SYSv3(UW.ta_discrete(uw_pco2_valid), UW.dic_discrete(uw_pco2_valid), 1, 2, ...
        UW.salinity(uw_pco2_valid), UW.temperature(uw_pco2_valid), UW.temperature(uw_pco2_valid), ...
        depth_uw, depth_uw, si_uw, po4_uw, 0, 0, 1, 10, 1, 2, 2);
    DATA_uw(DATA_uw == -999) = NaN;
    UW.pCO2_discrete(uw_pco2_valid) = DATA_uw(:, get_co2sys_col(headers_uw, {'pCO2in', 'pCO2'}));
end
fprintf('Underway reference pCO2 (ta_discrete+dic_discrete both finite): n=%d\n', sum(uw_pco2_valid));

%% ── Underway CO2 equilibrator system (REAL measured fCO2, not derived) ───
% Same file compare_surfdeep_pH.m / compare_esper_s209.m use for underway
% discrete pH -- it also carries the full underway pCO2/fCO2 equilibrator
% stream (fCO2_SW_SST_uatm, xCO2_EQU_ppm, xCO2_ATM_ppm, WOCE_QC_FLAG, ...).
% See ASSUMPTION 4 for QC.
UWCO2 = readtable(uw_xco2_file, 'VariableNamingRule', 'preserve');
UWCO2.datetime_utc = datetime(UWCO2.datetime_utc, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');

uw_co2_good = UWCO2.WOCE_QC_FLAG == 2 & UWCO2.rho_ppb <= RHOD_OUTSIDE_PATCH & isfinite(UWCO2.fCO2_SW_SST_uatm);
fprintf('Underway CO2 system: %d/%d rows pass QC (WOCE flag==2, outside patch, finite fCO2)\n', ...
        sum(uw_co2_good), height(UWCO2));

%% ── Surface: keep only glider points near the underway track ─────────────
% Reference track = every underway row with a valid HydroFIA reading (i.e.
% the ship was actively logging) -- broader than "has a discrete sample",
% matching the ship-track proximity idea in compare_surfdeep_pH.m (there,
% every underway pH row was the track; discrete TA/DIC samples are sparse
% and wouldn't give a usable track by themselves).
ok209 = near_track(s209.time, s209.lat, s209.lon, UW.datetime_utc(uw_hy), UW.latitude(uw_hy), UW.longitude(uw_hy), ...
                    surf_max_dist_km, surf_max_dt);
ok210 = near_track(s210.time, s210.lat, s210.lon, UW.datetime_utc(uw_hy), UW.latitude(uw_hy), UW.longitude(uw_hy), ...
                    surf_max_dist_km, surf_max_dt);

fprintf('Surface, within %.1f km / %.1f hr of underway track: S209 %d/%d, S210 %d/%d\n', ...
        surf_max_dist_km, hours(surf_max_dt), sum(ok209), numel(ok209), sum(ok210), numel(ok210));

s209_surf_t = s209.time(ok209);  s210_surf_t = s210.time(ok210);

%% ── Deep: keep only dive pairs where s209 and s210 were near each other ──
v209 = isfinite(s209.TA_deep) | isfinite(s209.DIC_deep);
v210 = isfinite(s210.TA_deep) | isfinite(s210.DIC_deep);
pairs = match_proximity(s209.time(v209), s209.lat(v209), s209.lon(v209), ...
                         s210.time(v210), s210.lat(v210), s210.lon(v210), ...
                         deep_max_dist_km, deep_max_dt);

s209_deep_idx = find(v209); s209_deep_idx = s209_deep_idx(pairs.idx1);
s210_deep_idx = find(v210); s210_deep_idx = s210_deep_idx(pairs.idx2);
deep_pair_t   = s209.time(s209_deep_idx) + (s210.time(s210_deep_idx) - s209.time(s209_deep_idx)) / 2;

fprintf('Deep, matched s209-s210 dive pairs within %.1f km / %.1f hr: %d\n', ...
        deep_max_dist_km, hours(deep_max_dt), height(pairs));

%% ════════════════════════════════════════════════════════════════════════
%  TA
%% ════════════════════════════════════════════════════════════════════════
ref_time = [UW.datetime_utc(uw_ta_disc);  b_surf.time];
ref_lat  = [UW.latitude(uw_ta_disc);      b_surf.Latitude];
ref_lon  = [UW.longitude(uw_ta_disc);     b_surf.Longitude];
ref_TA   = [UW.ta_discrete(uw_ta_disc);   b_surf.TA];

resid209_TA = s209.TA_surf(ok209) - nearest_ref(s209_surf_t, s209.lat(ok209), s209.lon(ok209), ...
                                                 ref_time, ref_lat, ref_lon, ref_TA, surf_max_dist_km, surf_max_dt);
resid210_TA = s210.TA_surf(ok210) - nearest_ref(s210_surf_t, s210.lat(ok210), s210.lon(ok210), ...
                                                 ref_time, ref_lat, ref_lon, ref_TA, surf_max_dist_km, surf_max_dt);

deep_resid_TA = s209.TA_deep(s209_deep_idx) - s210.TA_deep(s210_deep_idx);

%% ── Fig 1: TA surface timeseries ──────────────────────────────────────
figure('Position', [50 50 1063 500]); hold on
plot(s209_surf_t,          s209.TA_surf(ok209),      'o', 'DisplayName', 'S209 (surf)')
plot(s210_surf_t,          s210.TA_surf(ok210),      'o', 'DisplayName', 'S210 (surf)')
plot(UW.datetime_utc(uw_hy), UW.ta_hydrofia(uw_hy),  '.', 'Color', [0.6 0.6 0.6], 'DisplayName', 'Underway HydroFIA (raw)')
plot(UW.datetime_utc(uw_ta_disc), UW.ta_discrete(uw_ta_disc), 'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway discrete TA')
plot(b_surf.time,          b_surf.TA,                'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle TA (outside patch)')
ylabel('TA [\mumol kg^{-1}]'); xlabel('Date'); grid on; legend('Location', 'best')
title(sprintf('Surface TA (%d\x2013%d m, within %.1f km/%.1f hr of underway track)', ...
              surf_min, surf_max, surf_max_dist_km, hours(surf_max_dt)))

%% ── Fig 2: TA surface residuals vs nearest underway/bottle reference ────
figure('Position', [80 80 900 600]);
tl2 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, 'Surface TA residual vs nearest underway-discrete/bottle TA', 'FontSize', 18)

bx1 = nexttile; hold on
plot(s209_surf_t, resid209_TA, 'o', 'Color', [0 0.4470 0.7410])
plot_mean_line(s209_surf_t, resid209_TA, [0 0.4470 0.7410])
yline(0, 'k:')
ylabel('\DeltaTA'); grid on; title('S209')

bx2 = nexttile; hold on
plot(s210_surf_t, resid210_TA, 'o', 'Color', [0.8500 0.3250 0.0980])
plot_mean_line(s210_surf_t, resid210_TA, [0.8500 0.3250 0.0980])
yline(0, 'k:')
ylabel('\DeltaTA'); xlabel('Date'); grid on; title('S210')

linkaxes([bx1 bx2], 'x'); linkaxes([bx1 bx2], 'y')

%% ── Fig 3: TA deep comparison + s209-s210 residual ───────────────────────
figure('Position', [120 120 1063 700]);
tl3 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl3, 'Deep TA -- s209 vs s210, matched pairs', 'FontSize', 18)

cx1 = nexttile; hold on
plot(s209.time(v209), s209.TA_deep(v209), 'o', 'DisplayName', 'S209')
plot(s210.time(v210), s210.TA_deep(v210), 'o', 'DisplayName', 'S210')
plot(b_deep.time,     b_deep.TA,          'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle TA (outside patch)')
ylabel('TA [\mumol kg^{-1}]'); grid on; legend('Location', 'best')
title(sprintf('Deep (\\sigma_0 = %.2f \\pm %.2f kg/m^3, within %.1f km/%.1f hr of each other)', ...
              sigma_deep, sigma_window, deep_max_dist_km, hours(deep_max_dt)))

cx2 = nexttile; hold on
plot(deep_pair_t, deep_resid_TA, 'o', 'Color', [0.4940 0.1840 0.5560])
plot_mean_line(deep_pair_t, deep_resid_TA, [0.4940 0.1840 0.5560])
yline(0, 'k:')
ylabel('\DeltaTA  (S209 - S210)'); xlabel('Date'); grid on
title(sprintf('Deep residual (n=%d)', height(pairs)))

linkaxes([cx1 cx2], 'x')

%% ════════════════════════════════════════════════════════════════════════
%  DIC
%% ════════════════════════════════════════════════════════════════════════
ref_time_dic = [UW.datetime_utc(uw_dic_disc);  b_surf.time];
ref_lat_dic  = [UW.latitude(uw_dic_disc);      b_surf.Latitude];
ref_lon_dic  = [UW.longitude(uw_dic_disc);     b_surf.Longitude];
ref_DIC      = [UW.dic_discrete(uw_dic_disc);  b_surf.DIC];

resid209_DIC = s209.DIC_surf(ok209) - nearest_ref(s209_surf_t, s209.lat(ok209), s209.lon(ok209), ...
                                                   ref_time_dic, ref_lat_dic, ref_lon_dic, ref_DIC, surf_max_dist_km, surf_max_dt);
resid210_DIC = s210.DIC_surf(ok210) - nearest_ref(s210_surf_t, s210.lat(ok210), s210.lon(ok210), ...
                                                   ref_time_dic, ref_lat_dic, ref_lon_dic, ref_DIC, surf_max_dist_km, surf_max_dt);

deep_resid_DIC = s209.DIC_deep(s209_deep_idx) - s210.DIC_deep(s210_deep_idx);

%% ── Fig 4: DIC surface timeseries ─────────────────────────────────────
figure('Position', [50 50 1063 500]); hold on
plot(s209_surf_t,                  s209.DIC_surf(ok209),        'o', 'DisplayName', 'S209 (surf)')
plot(s210_surf_t,                  s210.DIC_surf(ok210),        'o', 'DisplayName', 'S210 (surf)')
plot(UW.datetime_utc(uw_dic_disc), UW.dic_discrete(uw_dic_disc), 'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway discrete DIC')
plot(b_surf.time,                  b_surf.DIC,                  'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle DIC (outside patch)')
ylabel('DIC [\mumol kg^{-1}]'); xlabel('Date'); grid on; legend('Location', 'best')
title(sprintf('Surface DIC (%d\x2013%d m, within %.1f km/%.1f hr of underway track)', ...
              surf_min, surf_max, surf_max_dist_km, hours(surf_max_dt)))

%% ── Fig 5: DIC surface residuals ──────────────────────────────────────
figure('Position', [80 80 900 600]);
tl5 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl5, 'Surface DIC residual vs nearest underway-discrete/bottle DIC', 'FontSize', 18)

dx1 = nexttile; hold on
plot(s209_surf_t, resid209_DIC, 'o', 'Color', [0 0.4470 0.7410])
plot_mean_line(s209_surf_t, resid209_DIC, [0 0.4470 0.7410])
yline(0, 'k:')
ylabel('\DeltaDIC'); grid on; title('S209')

dx2 = nexttile; hold on
plot(s210_surf_t, resid210_DIC, 'o', 'Color', [0.8500 0.3250 0.0980])
plot_mean_line(s210_surf_t, resid210_DIC, [0.8500 0.3250 0.0980])
yline(0, 'k:')
ylabel('\DeltaDIC'); xlabel('Date'); grid on; title('S210')

linkaxes([dx1 dx2], 'x'); linkaxes([dx1 dx2], 'y')

%% ── Fig 6: DIC deep comparison + s209-s210 residual ──────────────────────
figure('Position', [120 120 1063 700]);
tl6 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl6, 'Deep DIC -- s209 vs s210, matched pairs', 'FontSize', 18)

ex1 = nexttile; hold on
plot(s209.time(v209), s209.DIC_deep(v209), 'o', 'DisplayName', 'S209')
plot(s210.time(v210), s210.DIC_deep(v210), 'o', 'DisplayName', 'S210')
plot(b_deep.time,     b_deep.DIC,          'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle DIC (outside patch)')
ylabel('DIC [\mumol kg^{-1}]'); grid on; legend('Location', 'best')
title(sprintf('Deep (\\sigma_0 = %.2f \\pm %.2f kg/m^3, within %.1f km/%.1f hr of each other)', ...
              sigma_deep, sigma_window, deep_max_dist_km, hours(deep_max_dt)))

ex2 = nexttile; hold on
plot(deep_pair_t, deep_resid_DIC, 'o', 'Color', [0.4940 0.1840 0.5560])
plot_mean_line(deep_pair_t, deep_resid_DIC, [0.4940 0.1840 0.5560])
yline(0, 'k:')
ylabel('\DeltaDIC  (S209 - S210)'); xlabel('Date'); grid on
title(sprintf('Deep residual (n=%d)', height(pairs)))

linkaxes([ex1 ex2], 'x')

%% ════════════════════════════════════════════════════════════════════════
%  pCO2 -- SURFACE ONLY (no deep panel, see header note)
%% ════════════════════════════════════════════════════════════════════════
uw_pco2_ref = uw_pco2_valid & isfinite(UW.pCO2_discrete);
ref_time_pco2 = [UW.datetime_utc(uw_pco2_ref);  b_surf.time(v_bpco2)];
ref_lat_pco2  = [UW.latitude(uw_pco2_ref);      b_surf.Latitude(v_bpco2)];
ref_lon_pco2  = [UW.longitude(uw_pco2_ref);     b_surf.Longitude(v_bpco2)];
ref_pCO2      = [UW.pCO2_discrete(uw_pco2_ref); b_surf.pCO2(v_bpco2)];

resid209_pCO2 = s209.pCO2_surf(ok209) - nearest_ref(s209_surf_t, s209.lat(ok209), s209.lon(ok209), ...
                                                     ref_time_pco2, ref_lat_pco2, ref_lon_pco2, ref_pCO2, surf_max_dist_km, surf_max_dt);
resid210_pCO2 = s210.pCO2_surf(ok210) - nearest_ref(s210_surf_t, s210.lat(ok210), s210.lon(ok210), ...
                                                     ref_time_pco2, ref_lat_pco2, ref_lon_pco2, ref_pCO2, surf_max_dist_km, surf_max_dt);

%% ── Fig 7: pCO2 surface timeseries ────────────────────────────────────
figure('Position', [50 50 1063 500]); hold on
plot(s209_surf_t,               s209.pCO2_surf(ok209),        'o', 'DisplayName', 'S209 (surf, LIAR TA + pH_{corr})')
plot(s210_surf_t,               s210.pCO2_surf(ok210),        'o', 'DisplayName', 'S210 (surf, LIAR TA + pH_{corr})')
plot(UW.datetime_utc(uw_pco2_ref), UW.pCO2_discrete(uw_pco2_ref), 'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway (from ta+dic discrete)')
plot(b_surf.time(v_bpco2),      b_surf.pCO2(v_bpco2),         'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Bottle (from TA+DIC, real nutrients)')
ylabel('pCO_2 [\muatm]'); xlabel('Date'); grid on; legend('Location', 'best')
title(sprintf('Surface pCO_2 (%d\x2013%d m, within %.1f km/%.1f hr of underway track) -- reference is TA+DIC-derived, not sensor-measured', ...
              surf_min, surf_max, surf_max_dist_km, hours(surf_max_dt)), 'FontSize', 12)

%% ── Fig 8: pCO2 surface residuals ─────────────────────────────────────
figure('Position', [80 80 900 600]);
tl7 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl7, 'Surface pCO_2 residual vs nearest TA+DIC-derived reference', 'FontSize', 18)

fx1 = nexttile; hold on
plot(s209_surf_t, resid209_pCO2, 'o', 'Color', [0 0.4470 0.7410])
plot_mean_line(s209_surf_t, resid209_pCO2, [0 0.4470 0.7410])
yline(0, 'k:')
ylabel('\DeltapCO_2'); grid on; title('S209')

fx2 = nexttile; hold on
plot(s210_surf_t, resid210_pCO2, 'o', 'Color', [0.8500 0.3250 0.0980])
plot_mean_line(s210_surf_t, resid210_pCO2, [0.8500 0.3250 0.0980])
yline(0, 'k:')
ylabel('\DeltapCO_2'); xlabel('Date'); grid on; title('S210')

linkaxes([fx1 fx2], 'x'); linkaxes([fx1 fx2], 'y')

%% ════════════════════════════════════════════════════════════════════════
%  fCO2 -- REAL measured reference (underway CO2 equilibrator system)
%% ════════════════════════════════════════════════════════════════════════
resid209_fCO2 = s209.pCO2_surf(ok209) - nearest_ref(s209_surf_t, s209.lat(ok209), s209.lon(ok209), ...
    UWCO2.datetime_utc(uw_co2_good), UWCO2.latitude(uw_co2_good), UWCO2.longitude(uw_co2_good), ...
    UWCO2.fCO2_SW_SST_uatm(uw_co2_good), surf_max_dist_km, surf_max_dt);
resid210_fCO2 = s210.pCO2_surf(ok210) - nearest_ref(s210_surf_t, s210.lat(ok210), s210.lon(ok210), ...
    UWCO2.datetime_utc(uw_co2_good), UWCO2.latitude(uw_co2_good), UWCO2.longitude(uw_co2_good), ...
    UWCO2.fCO2_SW_SST_uatm(uw_co2_good), surf_max_dist_km, surf_max_dt);

%% ── Fig 9: fCO2 surface timeseries (real underway CO2 system) ────────────
figure('Position', [50 50 1063 500]); hold on
plot(s209_surf_t, s209.pCO2_surf(ok209), 'o', 'DisplayName', 'S209 pCO_2 (surf, LIAR TA + pH_{corr})')
plot(s210_surf_t, s210.pCO2_surf(ok210), 'o', 'DisplayName', 'S210 pCO_2 (surf, LIAR TA + pH_{corr})')
plot(UWCO2.datetime_utc(uw_co2_good), UWCO2.fCO2_SW_SST_uatm(uw_co2_good), '.', ...
     'Color', [0 0.6 0.6], 'DisplayName', 'Underway fCO_2 (measured, CO_2 system)')
plot(UW.datetime_utc(uw_pco2_ref), UW.pCO2_discrete(uw_pco2_ref), 'g^', 'MarkerFaceColor', 'g', 'DisplayName', 'Underway (from ta+dic discrete)')

ylabel('pCO_2 / fCO_2 [\muatm]'); xlabel('Date'); grid on; legend('Location', 'best')
title(sprintf('Surface pCO_2 vs. REAL measured fCO_2 (%d\x2013%d m, within %.1f km/%.1f hr of underway track)', ...
              surf_min, surf_max, surf_max_dist_km, hours(surf_max_dt)), 'FontSize', 13)

%% ── Fig 10: fCO2 surface residuals (real underway CO2 system) ────────────
figure('Position', [80 80 900 600]);
tl9 = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl9, 'Surface pCO_2 residual vs REAL measured underway fCO_2', 'FontSize', 18)

gx1 = nexttile; hold on
plot(s209_surf_t, resid209_fCO2, 'o', 'Color', [0 0.4470 0.7410])
plot_mean_line(s209_surf_t, resid209_fCO2, [0 0.4470 0.7410])
yline(0, 'k:')
ylabel('pCO_2 - fCO_2'); grid on; title('S209')

gx2 = nexttile; hold on
plot(s210_surf_t, resid210_fCO2, 'o', 'Color', [0.8500 0.3250 0.0980])
plot_mean_line(s210_surf_t, resid210_fCO2, [0.8500 0.3250 0.0980])
yline(0, 'k:')
ylabel('pCO_2 - fCO_2'); xlabel('Date'); grid on; title('S210')

linkaxes([gx1 gx2], 'x'); linkaxes([gx1 gx2], 'y')

%% ── Summary stats ─────────────────────────────────────────────────────
fprintf('\n%-24s %8s %8s %8s\n', 'Source', 'n', 'mean', 'std');
report('S209 TA surf',       s209.TA_surf(ok209))
report('S210 TA surf',       s210.TA_surf(ok210))
report('UW HydroFIA TA',     UW.ta_hydrofia(uw_hy))
report('UW discrete TA',     UW.ta_discrete(uw_ta_disc))
report('Bottle TA surf',     b_surf.TA)
report('S209 TA deep',       s209.TA_deep(v209))
report('S210 TA deep',       s210.TA_deep(v210))
report('Bottle TA deep',     b_deep.TA)
fprintf('\n');
report('S209 DIC surf',      s209.DIC_surf(ok209))
report('S210 DIC surf',      s210.DIC_surf(ok210))
report('UW discrete DIC',    UW.dic_discrete(uw_dic_disc))
report('Bottle DIC surf',    b_surf.DIC)
report('S209 DIC deep',      s209.DIC_deep(v209))
report('S210 DIC deep',      s210.DIC_deep(v210))
report('Bottle DIC deep',    b_deep.DIC)
fprintf('\n');
report('S209 pCO2 surf',        s209.pCO2_surf(ok209))
report('S210 pCO2 surf',        s210.pCO2_surf(ok210))
report('UW pCO2 (from ta+dic)', UW.pCO2_discrete(uw_pco2_ref))
report('Bottle pCO2 (from TA+DIC)', b_surf.pCO2(v_bpco2))
fprintf('\n');
report('UW fCO2 (measured)', UWCO2.fCO2_SW_SST_uatm(uw_co2_good))
fprintf('\n%-24s %8s %8s %8s\n', 'Residual', 'n', 'mean', 'std');
report('S209 TA - ref',      resid209_TA)
report('S210 TA - ref',      resid210_TA)
report('S209-S210 TA deep',  deep_resid_TA)
report('S209 DIC - ref',     resid209_DIC)
report('S210 DIC - ref',     resid210_DIC)
report('S209-S210 DIC deep', deep_resid_DIC)
report('S209 pCO2 - TA+DIC ref', resid209_pCO2)
report('S210 pCO2 - TA+DIC ref', resid210_pCO2)
report('S209 pCO2 - real fCO2',  resid209_fCO2)
report('S210 pCO2 - real fCO2',  resid210_fCO2)

%% ── Local functions ───────────────────────────────────────────────────
function report(label, x)
    x = x(isfinite(x));
    fprintf('%-24s %8d %8.2f %8.2f\n', label, numel(x), mean(x), std(x));
end

function plot_mean_line(t, y, clr)
    ok = isfinite(y) & ~isnat(t);
    if ~any(ok), return; end
    m  = mean(y(ok));
    tt = [min(t(ok)) max(t(ok))];
    plot(tt, [m m], '-', 'Color', clr, 'LineWidth', 2, 'HandleVisibility', 'off')
    text(tt(2), m, sprintf('  mean=%.2f', m), 'Color', clr, 'FontSize', 11, ...
         'VerticalAlignment', 'bottom')
end

function col = get_co2sys_col(headers, candidates)
% Finds the column index in a CO2SYSv3 `headers` cell array matching any
% of `candidates` (case-insensitive substring match) -- see
% bottle_calibration_check.m / glider_carbonate_pipeline.m for the same
% pattern reused here.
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

% haversine_km, near_track, nearest_ref, match_proximity, read_bottle_csv
% are shared standalone functions already in this folder (see
% compare_surfdeep_pH.m / surface_salinity_convergence.m).
