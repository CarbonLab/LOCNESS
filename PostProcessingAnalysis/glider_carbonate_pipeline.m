%% glider_carbonate_pipeline.m — glider TA/DIC/pCO2/Omega pipeline
%
%  Companion to ph_pipeline5.m, extended to the rest of the carbonate
%  system. Per the bottle_calibration_check.m comparison against discrete
%  samples (LIAR/ESPER/CANYON-B for TA; ESPER-direct/CO2SYS(TA_x) for DIC),
%  the chosen combination going forward is:
%
%      TA   <- LIAR (LIARv2)                                    [background]
%      TA_patch <- TA_LIAR + rho_ta_slope * rhodamine            [patch-aware]
%      DIC, pCO2, Omega_Ar, Omega_Ca  <- CO2SYSv3(TA_*, pH_corrected)
%
%  i.e. this pipeline does NOT re-derive TA from ESPER or CANYON-B, and
%  does not carry an independent DIC estimate from ESPER -- only the
%  LIAR+CO2SYSv3 combination is computed, matching what was decided
%  against the bottle comparison.
%
%  PATCH TA: in addition to the LIAR background TA, this script builds a
%  patch-aware TA_patch = TA_LIAR + rho_ta_slope * rhodamine, using the
%  empirical TA-vs-rhodamine ratio derived from underway data (see
%  derive_rhodamine_ta_slope.m, a REQUIRED prerequisite -- run it once,
%  it saves data/rhodamine_ta_slope.mat, which this script loads). This
%  mirrors underwaySignal.m's two-step method (background DIC + measured
%  pH -> implied TA -> regress implied TA against rhodamine), just fit on
%  the underway record instead of the glider's own data (gliders don't
%  have an independent way to pin down the same relationship on their
%  own). See ASSUMPTION 2 for the glider-side rhodamine channel and lag.
%
%  This script assumes ph_pipeline5.m has been (or is about to be) run for
%  the same `mission`, and gets pH_corrected/T/S/sigma0 from it by
%  `run`-ning it directly into this workspace, rather than duplicating
%  that logic -- ph_pipeline5.m does not save data.ph.pH_corrected/sigma0
%  back to <mission>_LocNESS.mat, so those fields only exist for the
%  duration of a single MATLAB session, and re-deriving them independently
%  here would risk drifting out of sync with whatever k0 correction is
%  current (see the k0 BIC-changepoint -> linear-fit discussion in the
%  manuscript methods). Chaining onto ph_pipeline5.m's own workspace state
%  is the only way to guarantee this pipeline uses the SAME corrected pH
%  as the manuscript/every other diagnostic.
%
%  PHASE CONVENTION (confirmed):
%    -1 = surface / pre-post dive (skip)
%     0 = ascent
%     1 = descent
%  Matches ph_pipeline5.m's own usage throughout (`asc = phases == 0`) --
%  this script's `asc = data.ph.phase{ii} == 0` below follows the same
%  convention. compare_esper_s209.m's ascent/descent plot labeling
%  previously had phase 0/1 swapped relative to this; that's now fixed
%  there too (Figs A/B/C), so all four scripts agree.
%
%  REQUIREMENTS (not vendored -- must be on the MATLAB path):
%    - ph_pipeline5.m and everything it requires (phcalc, k0frompH, GSW,
%      ESPER_TSO if data.ph.s/t need the CTD-fallback interpolation)
%    - LIARv2:   https://github.com/BRCScienceProducts/LIRs
%    - CO2SYSv3 (J. Sharp)
%
%  ASSUMPTIONS:
%   1. Nutrients: gliders carry no silicate/phosphate sensor. Rather than
%      the fixed surface-bottle constant underwaySignal.m uses
%      (SILICATE_CONC = 1.0341, PHOSPHATE_CONC = 0.0699 umol/kg, applied at
%      all depths), this pipeline uses a depth-dependent fit to the LOC02
%      bottle CSV (20260605_LOC02_Bottles_Combined_with_lisst(in).csv,
%      Nutrients_Flag==2, n=136):
%          nutrient(depth) = a * (1 - exp(-depth / tau))
%          Silicate:  a = 22.2876 umol/kg, tau = 169.08 m   (R2 = 0.949)
%          Phosphate: a = 1.5289  umol/kg, tau = 83.57 m    (R2 = 0.902)
%      This form was chosen over a quadratic-in-depth fit (similar R2, but
%      turns over and decreases below ~190 m -- not physical) and over a
%      binned-depth mean profile (leave-one-out RMSE 2.69/0.24 for
%      silicate/phosphate vs. 0.75/0.11 for this fit -- 136 samples over
%      275 m leaves 20 m bins too sparse). Depth and salinity were
%      comparable predictors (R2 ~0.90-0.96 either way); depth was used
%      since every glider point already carries it.
%      CAVEAT: only 4-6 bottle samples exist below 150 m -- exactly where
%      the deep glider reference sits (180 m for s210, 275 m for s209).
%      The fit is well-behaved there but is extrapolating from a thin
%      tail of the calibration data, not a tightly-constrained region.
%   2. Glider rhodamine channel: identified as data.opt.fl (h5py inspection
%      of the raw LocNESS.mat structure found no field literally named
%      "rhodamine"/"srf"/"rho" -- opt.fl, alongside opt.depth/p/time/phase
%      matching the other sensor groups (ctd/dox/ph), is the only
%      candidate and matches the plumbing-order description in Robert's
%      readme (SRF = rhodamine fluorometer, part of the "opt" package).
%      [1 Dec 2026] *_LocNESS.mat already applies an 18 s lag to pH and a
%      10 s lag to opt.fl, plus Amanda's rhodamine calibration (Spray README,
%      20 Aug 2026), so no additional lag is applied here (RHODAMINE_LAG_S = 0)
%      and values outside each dive's opt.time range are NaN (no extrapolation).
%      Original note follows for reference:
%      Aligned onto the pH time grid with a 12-second lag (RHODAMINE_LAG_S
%      below), matching the density-bin RMS lag already established for
%      both missions in the manuscript methods -- rhodamine at
%      data.ph.time{ii} is taken from data.opt.fl interpolated at
%      data.opt.time{ii} + 12s (SRF is downstream of pH in the plumbing,
%      so the same water parcel reaches it ~12s later; shifting rhodamine
%      forward in time onto the pH timestamp aligns them, same direction
%      of correction as underwaySignal.m's rho_shifted).
%      CAVEAT -- NOT YET VALIDATED: opt.fl's absolute scale has not been
%      checked against bottle Rhodamine units. A spot check across all 666
%      s209 dives found opt.fl ranging only ~-0.05 to 2.3, versus bottle
%      Rhodamine up to ~25 -- this could mean s209 mostly missed the dense
%      part of the patch, or that opt.fl needs its own calibration/scale
%      factor not found in data.cal.opt (which appears empty in this
%      file). Worth checking a glider pass close in space/time to a bottle
%      cast against that cast's Rhodamine value before trusting TA_patch
%      quantitatively.
%   3. O2 is interpolated onto the pH time grid from data.dox.time/
%      oxumolkg, exactly matching add_esper_struct.m's own interpolation
%      pattern (unique() + interp1, 'linear','extrap') -- reused rather
%      than re-derived, since that's the established convention for
%      getting O2 onto this grid elsewhere in the repo.
%   4. TA/DIC/pCO2/Omega are computed for ascent-phase obs only (see PHASE
%      CONVENTION note above), matching the pH-correction workflow's own
%      scope -- descent data is not carbonate-processed here.
%   5. Surface (2-10 m) / deep (isopycnal) summary bins reuse the exact
%      surf_min/surf_max/sigma_deep/sigma_window already defined by
%      ph_pipeline5.m's own "Surface/deep summary" section (run above),
%      so the carbonate summary is directly comparable dive-for-dive with
%      the pH surfdeep summary.
%
% =========================================================================

%% ── Run pH correction pipeline for this mission ──────────────────────────
% Set `mission = '2507020902'` (s209) or `'2508021001'` (s210) in the
% workspace BEFORE calling `run glider_carbonate_pipeline.m` to pick which
% mission this processes -- e.g.:
%     mission = '2507020902';
%     run glider_carbonate_pipeline.m
% If `mission` isn't already set, it falls back to the default below.
% ph_pipeline5.m itself has no default -- it just expects `mission` to
% already be set (by this script, or by whatever called this script),
% which is what makes the two chainable.
if ~exist('mission', 'var')
    mission = '2508021001';   % default when not set externally
end

run ph_pipeline5.m
%close all   % suppress ph_pipeline5.m's own diagnostic figures for this run

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
data_file   = fullfile(GDRIVE_DATA, sprintf('%s_LocNESS.mat', mission));

if ~isfield(data.ph, 'pH_corrected')
    error('data.ph.pH_corrected not found after running ph_pipeline5.m -- check that it completed without error.');
end

n_prof = numel(data.ph.ph);
fprintf('\n=== glider_carbonate_pipeline: mission %s, %d profiles ===\n', mission, n_prof);

%% ── CONFIG ────────────────────────────────────────────────────────────
% Depth-dependent nutrient fit to LOC02 bottle samples -- see ASSUMPTION 1.
% nutrient(depth) = NUT_A * (1 - exp(-depth / NUT_TAU))
SILICATE_A   = 22.2876;   PHOSPHATE_A   = 1.5289;   % umol/kg, asymptotic deep value
SILICATE_TAU = 169.08;    PHOSPHATE_TAU = 83.57;    % m, e-folding depth scale
nutrient_fit = @(a, tau, depth) a * (1 - exp(-depth / tau));

RHODAMINE_LAG_S = 0;    % s; lags already applied in *_LocNESS.mat (README 20 Aug 2026). Was 12.

%% ── Load underway-derived TA-rhodamine ratio (prerequisite) ──────────────
rho_slope_file = fullfile(GDRIVE_DATA, 'rhodamine_ta_slope.mat');
if ~isfile(rho_slope_file)
    error(['%s not found -- run derive_rhodamine_ta_slope.m first (it fits the ' ...
           'TA-vs-rhodamine ratio from underway data and saves this file).'], rho_slope_file);
end
rho_slope = load(rho_slope_file);
rho_ta_slope = rho_slope.rho_ta_slope;
fprintf('Loaded TA-rhodamine slope: %.4f umol/kg per rhodamine unit (R2=%.3f, n=%d)\n', ...
        rho_ta_slope, rho_slope.r2, rho_slope.n_fit);

%% ── Derive O2 on the pH time grid (mirrors add_esper_struct.m) ──────────
data.ph.oxumolkg = cell(n_prof, 1);
n_dox_missing = 0;
for ii = 1:n_prof
    if isempty(data.ph.time{ii}) || isempty(data.dox.time{ii})
        data.ph.oxumolkg{ii} = nan(size(data.ph.depth{ii}));
        n_dox_missing = n_dox_missing + 1;
        continue
    end
    dox_t = double(data.dox.time{ii}(:));
    dox_v = double(data.dox.oxumolkg{ii}(:));
    [dox_t_u, iu] = unique(dox_t);
    dox_v_u = dox_v(iu);
    valid = isfinite(dox_t_u) & isfinite(dox_v_u);
    if sum(valid) >= 2
        data.ph.oxumolkg{ii} = interp1(dox_t_u(valid), dox_v_u(valid), ...
                                        double(data.ph.time{ii}(:)), 'linear', 'extrap');
    else
        data.ph.oxumolkg{ii} = nan(size(data.ph.depth{ii}));
        n_dox_missing = n_dox_missing + 1;
    end
end
fprintf('Derived O2 on pH grid for %d profiles (%d with no valid O2)\n', n_prof, n_dox_missing);

%% ── Derive rhodamine on the pH time grid, lag-corrected (see ASSUMPTION 2) ──
% data.opt.fl aligned to data.ph.time by looking up opt.fl at
% pH time (+ RHODAMINE_LAG_S, now 0 because the README lags are already applied).
data.ph.rhodamine = cell(n_prof, 1);
n_rho_missing = 0;
for ii = 1:n_prof
    if isempty(data.ph.time{ii}) || isempty(data.opt.time{ii})
        data.ph.rhodamine{ii} = nan(size(data.ph.depth{ii}));
        n_rho_missing = n_rho_missing + 1;
        continue
    end
    opt_t = double(data.opt.time{ii}(:));
    opt_v = double(data.opt.fl{ii}(:));
    [opt_t_u, iu] = unique(opt_t);
    opt_v_u = opt_v(iu);
    valid = isfinite(opt_t_u) & isfinite(opt_v_u);
    if sum(valid) >= 2
        data.ph.rhodamine{ii} = interp1(opt_t_u(valid), opt_v_u(valid), ...
                                         double(data.ph.time{ii}(:)) + RHODAMINE_LAG_S, ...
                                         'linear', NaN);
    else
        data.ph.rhodamine{ii} = nan(size(data.ph.depth{ii}));
        n_rho_missing = n_rho_missing + 1;
    end
end
fprintf('Derived lag-corrected rhodamine on pH grid for %d profiles (%d with no valid data)\n', ...
        n_prof, n_rho_missing);

%% ── Build concatenated ascent-phase input vectors (mirrors add_esper_struct.m) ──
all_lat = []; all_lon = []; all_depth = []; all_sal = []; all_temp = [];
all_ox  = []; all_ph  = []; all_sigma0 = []; all_rho = [];
profile_idx = zeros(n_prof, 2);
cursor = 0;

for ii = 1:n_prof
    asc = data.ph.phase{ii} == 0;   % see PHASE CONVENTION note at top
    n_pts = sum(asc);
    if n_pts == 0
        profile_idx(ii, :) = [0, 0];
        continue
    end
    lat_ii = repmat(mean(data.lat(ii, :), 'omitmissing'), n_pts, 1);
    lon_ii = repmat(mean(data.lon(ii, :), 'omitmissing'), n_pts, 1);

    all_lat    = [all_lat;    lat_ii];
    all_lon    = [all_lon;    lon_ii];
    all_depth  = [all_depth;  data.ph.depth{ii}(asc)];
    all_sal    = [all_sal;    data.ph.s{ii}(asc)];
    all_temp   = [all_temp;   data.ph.t{ii}(asc)];
    all_ox     = [all_ox;     data.ph.oxumolkg{ii}(asc)];
    all_ph     = [all_ph;     data.ph.pH_corrected{ii}(asc)];
    all_sigma0 = [all_sigma0; data.ph.sigma0{ii}(asc)];
    all_rho    = [all_rho;    data.ph.rhodamine{ii}(asc)];

    profile_idx(ii, :) = [cursor + 1, cursor + n_pts];
    cursor = cursor + n_pts;
end

% Strip complex-value glitches -- 2508021001 has these in s/ox (see
% add_esper_struct.m's identical sanitization step)
all_sal = real(double(all_sal));
all_ox  = real(double(all_ox));
all_rho = real(double(all_rho));

fprintf('Built %d ascent-phase observations across %d profiles\n', cursor, n_prof);

%% ── TA via LIAR ──────────────────────────────────────────────────────────
if exist('LIAR', 'file') ~= 2
    error('LIAR not found on path -- required (LIARv2, https://github.com/BRCScienceProducts/LIRs).');
end
fprintf('Running LIAR on %d points...\n', cursor);
coords = [all_lon, all_lat, all_depth];
[TA_LIAR_all, TA_LIAR_unc_all] = LIAR(coords, [all_sal, all_ox, all_temp], [1, 6, 7]);
fprintf('LIAR complete.\n');

% add in bias
bias_LIAR = 4.3730;
TA_LIAR_all = TA_LIAR_all + bias_LIAR;
fprintf('Applied BIAS of %f to LIAR\n', bias_LIAR);

%% ── DIC, pCO2, Omega via CO2SYSv3(TA_LIAR, pH_corrected) ─────────────────
if exist('CO2SYSv3', 'file') ~= 2
    error('CO2SYSv3 not found on path -- required (J. Sharp CO2SYSv3, standardized on per lab convention).');
end
fprintf('Running CO2SYSv3 on %d points...\n', cursor);
si_all  = nutrient_fit(SILICATE_A,  SILICATE_TAU,  all_depth);
po4_all = nutrient_fit(PHOSPHATE_A, PHOSPHATE_TAU, all_depth);
fprintf('Nutrients from depth fit: silicate %.2f-%.2f umol/kg, phosphate %.2f-%.2f umol/kg (depth range %.0f-%.0f m)\n', ...
        min(si_all), max(si_all), min(po4_all), max(po4_all), min(all_depth), max(all_depth));

[DATA, headers, ~] = CO2SYSv3(TA_LIAR_all, all_ph, 1, 3, ...
    all_sal, all_temp, all_temp, all_depth, all_depth, si_all, po4_all, ...
    0, 0, 1, 10, 1, 2, 2);
DATA(DATA == -999) = NaN;   % CO2SYSv3 fill value

dic_col      = get_co2sys_col(headers, {'TCO2', 'DIC'});
pco2_col     = get_co2sys_col(headers, {'pCO2in', 'pCO2'});
omega_ar_col = get_co2sys_col(headers, {'OmegaARin', 'OmegaAR'});
omega_ca_col = get_co2sys_col(headers, {'OmegaCAin', 'OmegaCA'});

DIC_all      = DATA(:, dic_col);
pCO2_all     = DATA(:, pco2_col);
OmegaAr_all  = DATA(:, omega_ar_col);
OmegaCa_all  = DATA(:, omega_ca_col);
fprintf('CO2SYSv3 complete.\n');

%% ── Patch-aware TA + DIC/pCO2/Omega via CO2SYSv3(TA_patch, pH_corrected) ──
% TA_patch = TA_LIAR (background) + rho_ta_slope * rhodamine, per
% underwaySignal.m's method (see header note + ASSUMPTION 2). Where
% rhodamine is NaN, TA_patch falls back to the background TA_LIAR value
% rather than propagating NaN -- missing rhodamine is treated as "no patch
% signal available", not "unknown TA".
TA_patch_all = TA_LIAR_all + rho_ta_slope * all_rho;
no_rho = isnan(all_rho);
TA_patch_all(no_rho) = TA_LIAR_all(no_rho);

fprintf('Running CO2SYSv3 (patch-aware TA) on %d points...\n', cursor);
[DATA_p, headers_p, ~] = CO2SYSv3(TA_patch_all, all_ph, 1, 3, ...
    all_sal, all_temp, all_temp, all_depth, all_depth, si_all, po4_all, ...
    0, 0, 1, 10, 1, 2, 2);
DATA_p(DATA_p == -999) = NaN;

DIC_patch_all     = DATA_p(:, get_co2sys_col(headers_p, {'TCO2', 'DIC'}));
pCO2_patch_all     = DATA_p(:, get_co2sys_col(headers_p, {'pCO2in', 'pCO2'}));
OmegaAr_patch_all  = DATA_p(:, get_co2sys_col(headers_p, {'OmegaARin', 'OmegaAR'}));
OmegaCa_patch_all  = DATA_p(:, get_co2sys_col(headers_p, {'OmegaCAin', 'OmegaCA'}));
fprintf('CO2SYSv3 (patch-aware) complete. TA_patch - TA_LIAR: mean %+.2f, max %+.2f umol/kg\n', ...
        mean(TA_patch_all - TA_LIAR_all, 'omitmissing'), max(TA_patch_all - TA_LIAR_all, [], 'omitmissing'));

%% ── Scatter back into per-profile cell arrays ────────────────────────────
data.carb = struct();
data.carb.depth       = cell(n_prof, 1);
data.carb.sigma0      = cell(n_prof, 1);
data.carb.rhodamine   = cell(n_prof, 1);
data.carb.TA          = cell(n_prof, 1);
data.carb.TA_unc      = cell(n_prof, 1);
data.carb.DIC         = cell(n_prof, 1);
data.carb.pCO2        = cell(n_prof, 1);
data.carb.OmegaAr     = cell(n_prof, 1);
data.carb.OmegaCa     = cell(n_prof, 1);
data.carb.TA_patch    = cell(n_prof, 1);
data.carb.DIC_patch   = cell(n_prof, 1);
data.carb.pCO2_patch  = cell(n_prof, 1);
data.carb.OmegaAr_patch = cell(n_prof, 1);
data.carb.OmegaCa_patch = cell(n_prof, 1);

for ii = 1:n_prof
    r = profile_idx(ii, :);
    if r(1) == 0
        data.carb.depth{ii}         = [];
        data.carb.sigma0{ii}        = [];
        data.carb.rhodamine{ii}     = [];
        data.carb.TA{ii}            = [];
        data.carb.TA_unc{ii}        = [];
        data.carb.DIC{ii}           = [];
        data.carb.pCO2{ii}          = [];
        data.carb.OmegaAr{ii}       = [];
        data.carb.OmegaCa{ii}       = [];
        data.carb.TA_patch{ii}      = [];
        data.carb.DIC_patch{ii}     = [];
        data.carb.pCO2_patch{ii}    = [];
        data.carb.OmegaAr_patch{ii} = [];
        data.carb.OmegaCa_patch{ii} = [];
        continue
    end
    idx = r(1):r(2);
    data.carb.depth{ii}         = all_depth(idx);
    data.carb.sigma0{ii}        = all_sigma0(idx);
    data.carb.rhodamine{ii}     = all_rho(idx);
    data.carb.TA{ii}            = TA_LIAR_all(idx);
    data.carb.TA_unc{ii}        = TA_LIAR_unc_all(idx);
    data.carb.DIC{ii}           = DIC_all(idx);
    data.carb.pCO2{ii}          = pCO2_all(idx);
    data.carb.OmegaAr{ii}       = OmegaAr_all(idx);
    data.carb.OmegaCa{ii}       = OmegaCa_all(idx);
    data.carb.TA_patch{ii}      = TA_patch_all(idx);
    data.carb.DIC_patch{ii}     = DIC_patch_all(idx);
    data.carb.pCO2_patch{ii}    = pCO2_patch_all(idx);
    data.carb.OmegaAr_patch{ii} = OmegaAr_patch_all(idx);
    data.carb.OmegaCa_patch{ii} = OmegaCa_patch_all(idx);
end

data.carb.info = { ...
    'TA',       'LIAR (LIARv2), inputs [S, O2, T], coords [lon,lat,depth] -- background only'; ...
    'TA_patch', sprintf('TA_LIAR + rho_ta_slope * rhodamine, rho_ta_slope=%.4f from derive_rhodamine_ta_slope.m (underway fit) -- see ASSUMPTION 2', rho_ta_slope); ...
    'DIC/pCO2/Omega', 'CO2SYSv3(TA_LIAR, pH_corrected), NH4=0,H2S=0,pHscale=1[Total],K1K2=10[LDK00],KSO4=1[D90a],KF=2[PF87],BORON=2[LKB10]'; ...
    'DIC/pCO2/Omega_patch', 'same CO2SYSv3 call as above, using TA_patch instead of TA_LIAR'; ...
    'rhodamine','data.opt.fl (lag-corrected and calibrated in *_LocNESS.mat per README 20 Aug 2026) interpolated onto pH time grid, no extra lag, no extrapolation'; ...
    'nutrients','depth fit: nutrient=a*(1-exp(-depth/tau)), Silicate a=22.2876 tau=169.08, Phosphate a=1.5289 tau=83.57 (LOC02 bottle fit, n=136) -- ASSUMPTION 1'; ...
    'scope',    'ascent-phase (data.ph.phase==0) only -- see PHASE CONVENTION note at top of glider_carbonate_pipeline.m'};

save(data_file, 'data', '-append');
fprintf('Saved data.carb (full-resolution TA/DIC/pCO2/Omega) to %s\n', data_file);

%% ── Surface/deep summary (mirrors ph_pipeline5.m's surfdeep_pH block) ────
% Reuses surf_min/surf_max/sigma_deep/sigma_window from ph_pipeline5.m's
% own "Surface/deep summary" section, run above -- same bins as the pH
% surfdeep file, so carbonate and pH summaries line up dive-for-dive.
TA_surf      = nan(n_prof, 1);  TA_deep      = nan(n_prof, 1);
DIC_surf     = nan(n_prof, 1);  DIC_deep     = nan(n_prof, 1);
pCO2_surf    = nan(n_prof, 1);  pCO2_deep    = nan(n_prof, 1);
OmegaAr_surf = nan(n_prof, 1);  OmegaAr_deep = nan(n_prof, 1);
OmegaCa_surf = nan(n_prof, 1);  OmegaCa_deep = nan(n_prof, 1);
rho_surf     = nan(n_prof, 1);  rho_deep     = nan(n_prof, 1);
TA_patch_surf      = nan(n_prof, 1);  TA_patch_deep      = nan(n_prof, 1);
DIC_patch_surf     = nan(n_prof, 1);  DIC_patch_deep     = nan(n_prof, 1);
pCO2_patch_surf    = nan(n_prof, 1);  pCO2_patch_deep    = nan(n_prof, 1);
OmegaAr_patch_surf = nan(n_prof, 1);  OmegaAr_patch_deep = nan(n_prof, 1);
OmegaCa_patch_surf = nan(n_prof, 1);  OmegaCa_patch_deep = nan(n_prof, 1);
dive_lat     = nan(n_prof, 1);  dive_lon     = nan(n_prof, 1);

for ii = 1:n_prof
    dep = data.carb.depth{ii};
    sig = data.carb.sigma0{ii};
    if isempty(dep)
        dive_lat(ii) = mean(data.lat(ii, :), 'omitmissing');
        dive_lon(ii) = mean(data.lon(ii, :), 'omitmissing');
        continue
    end

    iu_s = dep >= surf_min & dep <= surf_max;
    iu_d = abs(sig - sigma_deep) < sigma_window;

    if any(iu_s)
        TA_surf(ii)      = mean(data.carb.TA{ii}(iu_s),      'omitmissing');
        DIC_surf(ii)      = mean(data.carb.DIC{ii}(iu_s),     'omitmissing');
        pCO2_surf(ii)     = mean(data.carb.pCO2{ii}(iu_s),    'omitmissing');
        OmegaAr_surf(ii)  = mean(data.carb.OmegaAr{ii}(iu_s), 'omitmissing');
        OmegaCa_surf(ii)  = mean(data.carb.OmegaCa{ii}(iu_s), 'omitmissing');
        rho_surf(ii)      = mean(data.carb.rhodamine{ii}(iu_s), 'omitmissing');
        TA_patch_surf(ii)      = mean(data.carb.TA_patch{ii}(iu_s),      'omitmissing');
        DIC_patch_surf(ii)     = mean(data.carb.DIC_patch{ii}(iu_s),     'omitmissing');
        pCO2_patch_surf(ii)    = mean(data.carb.pCO2_patch{ii}(iu_s),    'omitmissing');
        OmegaAr_patch_surf(ii) = mean(data.carb.OmegaAr_patch{ii}(iu_s), 'omitmissing');
        OmegaCa_patch_surf(ii) = mean(data.carb.OmegaCa_patch{ii}(iu_s), 'omitmissing');
    end
    if any(iu_d)
        TA_deep(ii)       = mean(data.carb.TA{ii}(iu_d),      'omitmissing');
        DIC_deep(ii)       = mean(data.carb.DIC{ii}(iu_d),     'omitmissing');
        pCO2_deep(ii)      = mean(data.carb.pCO2{ii}(iu_d),    'omitmissing');
        OmegaAr_deep(ii)   = mean(data.carb.OmegaAr{ii}(iu_d), 'omitmissing');
        OmegaCa_deep(ii)   = mean(data.carb.OmegaCa{ii}(iu_d), 'omitmissing');
        rho_deep(ii)       = mean(data.carb.rhodamine{ii}(iu_d), 'omitmissing');
        TA_patch_deep(ii)      = mean(data.carb.TA_patch{ii}(iu_d),      'omitmissing');
        DIC_patch_deep(ii)     = mean(data.carb.DIC_patch{ii}(iu_d),     'omitmissing');
        pCO2_patch_deep(ii)    = mean(data.carb.pCO2_patch{ii}(iu_d),    'omitmissing');
        OmegaAr_patch_deep(ii) = mean(data.carb.OmegaAr_patch{ii}(iu_d), 'omitmissing');
        OmegaCa_patch_deep(ii) = mean(data.carb.OmegaCa_patch{ii}(iu_d), 'omitmissing');
    end

    dive_lat(ii) = mean(data.lat(ii, :), 'omitmissing');
    dive_lon(ii) = mean(data.lon(ii, :), 'omitmissing');
end

surfdeep_carb = table((1:n_prof)', data.time(1:n_prof, 1), dive_lat, dive_lon, ...
    TA_surf, TA_deep, DIC_surf, DIC_deep, pCO2_surf, pCO2_deep, OmegaAr_surf, OmegaAr_deep, OmegaCa_surf, OmegaCa_deep, ...
    rho_surf, rho_deep, ...
    TA_patch_surf, TA_patch_deep, DIC_patch_surf, DIC_patch_deep, pCO2_patch_surf, pCO2_patch_deep, ...
    OmegaAr_patch_surf, OmegaAr_patch_deep, OmegaCa_patch_surf, OmegaCa_patch_deep, ...
    'VariableNames', {'dive', 'time_unix', 'lat', 'lon', ...
    'TA_surf', 'TA_deep', 'DIC_surf', 'DIC_deep', 'pCO2_surf', 'pCO2_deep', 'OmegaAr_surf', 'OmegaAr_deep', 'OmegaCa_surf', 'OmegaCa_deep', ...
    'rho_surf', 'rho_deep', ...
    'TA_patch_surf', 'TA_patch_deep', 'DIC_patch_surf', 'DIC_patch_deep', 'pCO2_patch_surf', 'pCO2_patch_deep', ...
    'OmegaAr_patch_surf', 'OmegaAr_patch_deep', 'OmegaCa_patch_surf', 'OmegaCa_patch_deep'});

outfile = fullfile(GDRIVE_DATA, sprintf('%s_surfdeep_carbonate.mat', mission));
save(outfile, 'surfdeep_carb', 'sigma_deep', 'sigma_window', 'surf_min', 'surf_max');
fprintf('Saved surface/deep carbonate summary to %s (%d/%d surf, %d/%d deep @ sigma0=%.2f)\n', outfile, ...
        sum(isfinite(TA_surf)), n_prof, sum(isfinite(TA_deep)), n_prof, sigma_deep);

%% ── Quick sanity figure: TA/DIC/pCO2/Omega_Ar timeseries, surf + deep ────
figure('Position', [60 60 1200 900]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s -- carbonate system (LIAR TA + CO2SYSv3), surf (%d-%d m) vs deep (\\sigma_0=%.2f)', ...
      mission, surf_min, surf_max, sigma_deep), 'FontSize', 16);

nexttile; hold on
plot(1:n_prof, TA_surf, 'o', 'DisplayName', 'surf');
plot(1:n_prof, TA_deep, 'o', 'DisplayName', 'deep');
ylabel('TA'); grid on; legend('Location', 'best')

nexttile; hold on
plot(1:n_prof, DIC_surf, 'o', 'DisplayName', 'surf');
plot(1:n_prof, DIC_deep, 'o', 'DisplayName', 'deep');
ylabel('DIC'); grid on

nexttile; hold on
plot(1:n_prof, pCO2_surf, 'o', 'DisplayName', 'surf');
plot(1:n_prof, pCO2_deep, 'o', 'DisplayName', 'deep');
ylabel('pCO_2'); grid on

nexttile; hold on
plot(1:n_prof, OmegaAr_surf, 'o', 'DisplayName', 'surf');
plot(1:n_prof, OmegaAr_deep, 'o', 'DisplayName', 'deep');
yline(1, 'k:', 'HandleVisibility', 'off');
ylabel('\Omega_{Ar}'); xlabel('Dive number'); grid on
save_pipeline_fig(gcf, 'carbonate_surf_deep', mission)

%% ── Patch diagnostic figure: rhodamine + TA_patch vs TA background ───────
figure('Position', [60 60 1200 700]);
tl2 = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, sprintf('%s -- patch-TA diagnostic (rho\\_ta\\_slope=%.3f)', mission, rho_ta_slope), 'FontSize', 16);

nexttile; hold on
plot(1:n_prof, rho_surf, 'o', 'DisplayName', 'surf');
plot(1:n_prof, rho_deep, 'o', 'DisplayName', 'deep');
ylabel('rhodamine (lag-corr.)'); grid on; legend('Location', 'best')
title('data.opt.fl (lag-corrected and calibrated in *\_LocNESS.mat; README 20 Aug 2026)', 'FontSize', 11)

nexttile; hold on
plot(1:n_prof, TA_surf,       'o', 'DisplayName', 'surf, background')
plot(1:n_prof, TA_patch_surf, 'o', 'DisplayName', 'surf, patch-aware')
ylabel('TA (surf)'); grid on; legend('Location', 'best')

nexttile; hold on
plot(1:n_prof, TA_deep,       'o', 'DisplayName', 'deep, background')
plot(1:n_prof, TA_patch_deep, 'o', 'DisplayName', 'deep, patch-aware')
ylabel('TA (deep)'); xlabel('Dive number'); grid on; legend('Location', 'best')
save_pipeline_fig(gcf, 'patch_TA_diagnostic', mission)

fprintf('\nDone. \n');

%% ── Local functions ───────────────────────────────────────────────────
function col = get_co2sys_col(headers, candidates)
% Finds the column index in a CO2SYSv3 `headers` cell array matching any
% of `candidates` (case-insensitive substring match), instead of a
% hardcoded index (see bottle_calibration_check.m for why -- named lookup
% used throughout the calibration-check script as a safety net, even after
% confirming TCO2/pCO2 columns are stable across CO2SYS/CO2SYSv3).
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
