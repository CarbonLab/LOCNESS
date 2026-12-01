%% mFET_Johnson_corr.m
%  Two mFET pH calibration methods, each evaluated against measured
%  underway fCO2 via three CO2SYSv3-based ways of getting from pH to
%  fCO2. Follows the same method as underway_ph_calibration_dic_ta.m
%  (Nernst k0/k2 calibration via calc_k0_ext.m, forward correction via
%  calc_pHext.m), just run twice against two different reference pH's,
%  then carried one step further into the carbonate system.
%
%  PH CALIBRATION METHODS (both follow calc_k0_ext.m -> calc_pHext.m):
%    A. "Spec"  k0 calibrated against Spec_ph_insituT (the CTD/UW
%       spectrophotometric pH, converted to in-situ T) -- same reference
%       the CSV's own pHext_tot_spec_ph column already uses.
%    B. "Calc"  k0 calibrated against ph_calc_ta_dic (pH calculated from
%       discrete DIC/TA via CO2SYSv3) -- identical to
%       underway_ph_calibration_dic_ta.m's method, reproduced here so
%       both methods live side by side in one script.
%
%  fCO2 COMPARISON METHODS (all against the underway equilibrator's
%  directly measured fCO2_SW_SST_uatm -- not derived from either mFET
%  correction above, so it's an independent check on which pH method's
%  carbonate chemistry is more self-consistent):
%    1. fCO2 from pHext_tot_spec_ph_new (mFET pH, Spec-calibrated) +
%       discrete TA (ta_discrete), CO2SYSv3 normal.
%    2. Same as 1, but with pK1 decreased by 0.014 AND pK2 increased by
%       0.014 simultaneously -- via CO2SYSv3_pKpert.m (see NOTE below),
%       everything else identical to method 1.
%    3. fCO2 as a direct byproduct of the DIC/TA -> pH CO2SYSv3 call used
%       for calibration method B -- i.e. the fCO2 already internally
%       consistent with the DIC/TA-measured "Calc" pH directly, no mFET
%       sensor or second CO2SYS call involved at all -- the "gold
%       standard" bypass baseline the other three methods are judged
%       against.
%    4. fCO2 from pHext_tot_ph_calc_new (mFET pH, Calc-calibrated) +
%       discrete TA (ta_discrete), CO2SYSv3 normal -- the direct analog
%       of method 1, but testing the mFET once it's calibrated the OTHER
%       way (against Calc pH rather than Spec pH).
%
%  NOTE ON THE pK1/pK2 SHIFT (method 2): CO2SYSv3 has no name-value
%  argument for perturbing an equilibrium constant -- its only
%  perturbation hook is an undocumented single-constant global (PertK/
%  Perturb, comment-attributed to JM Epitalon), which can shift just ONE
%  named K per call. That's unworkable here since pK1 and pK2 both need
%  to move at once (pK1 -0.014, pK2 +0.014). Instead this script uses
%  functions/CO2SYSv3_pKpert.m -- a copy of CO2SYSv3 with two proper
%  optional arguments, 'dpK1' and 'dpK2' (ordinary function inputs, not
%  globals, so nothing to leak or reset between calls), applied as
%      pK_used = pK_nominal + dpK   =>   K_used = K_nominal .* 10.^(-dpK)
%  at both the input- and output-condition Constants() calls internally.
%  See that file's own header for the full mechanism.
%
%  REQUIREMENTS: calc_k0_ext.m, calc_pHext.m, CO2SYSv3_pKpert.m
%  (functions/), CO2SYSv3 on path.
%
%  ASSUMPTIONS:
%   1. The fCO2 comparison is anchored on TA bottles (ta_discrete's own
%      native rows -- a discrete sample, never interpolated or
%      nearest-matched onto a different discrete sample's timestamp).
%      Methods 1-2 pair that TA with pHext_tot_spec_ph_new (the mFET's
%      own forward-corrected, Spec-calibrated pH) rather than the raw
%      Spec pH bottles (Spec_ph_insituT) -- Spec_ph_insituT and
%      ta_discrete are populated at different sampling events and never
%      share a row, but pHext_tot_spec_ph_new is a continuous quantity
%      (built from densely-sampled vrse/temperature/salinity) with a
%      real, non-interpolated value at every ta_discrete row, so this
%      keeps "never interpolate a discrete sample" intact while still
%      letting Methods 1-2 run. The underway equilibrator's
%      fCO2_SW_SST_uatm, by contrast, IS a continuous instrument record,
%      so it alone is linearly interpolated (via a QC'd interpolant, not
%      nearest-in-time lookup) onto these same ta_discrete rows.
%   2. Same CO2SYSv3 option set used throughout this repo: opt_k_carbonic
%      = 10 (Lueker), opt_k_bisulfate = 1 (Dickson), opt_total_borate = 2
%      (Lee et al.), opt_k_fluoride = 2 (Perez & Fraga), opt_pH_scale = 1
%      (Total), zero pressure, zero silicate/phosphate (matching the
%      notebook's kwargs, as in underway_ph_calibration_dic_ta.m).
%   3. k2 = -0.0010700 ("k2 for MFET 005"), same fixed value used
%      throughout this repo -- not re-fit here.
%   4. QC on the mFET's own pH: ph_flag == 2 ("good", WOCE-style; ph_flag
%      == 4 means "bad") gates both which vrse points are trusted as k0
%      calibration inputs and which forward-corrected pHext_tot_*_new
%      values are kept, together with a plausible-range check of
%      [7.79, 9.1] (pH total scale) -- tighter than
%      underway_ph_calibration_dic_ta.m's own [7.75, 9.5], chosen to match
%      the actual spread of this record's flag==2 (good) ph_corrected
%      values (7.767-8.982). Both checks together are applied by the
%      local qc_ph() function; see METHOD A/B below and the QC block right
%      after the forward pH correction.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
uw_file = fullfile(GDRIVE_DATA, '20260816_underway_phcorr.csv');

if exist('CO2SYSv3', 'file') ~= 2
    error('CO2SYSv3 not found on path -- required.');
end

k2 = -0.0010700;   % matches underway_ph_calibration_dic_ta.m / mFET_corr.m
PH_QC_LO = 7.79;   % plausible-range QC bounds for mFET pH, total scale
PH_QC_HI = 9.1;

%% ── Load underway data ────────────────────────────────────────────────
UW = readtable(uw_file, 'VariableNamingRule', 'preserve');
UW.datetime_utc = datetime(UW.datetime_utc, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');
n = height(UW);
fprintf('Loaded %d underway rows from %s\n', n, uw_file);

ph_good = UW.ph_flag == 2;   % WOCE-style: 2 = good, 4 = bad
ph_bad = UW.ph_flag == 4;   % WOCE-style: 2 = good, 4 = bad

fprintf('ph_flag: %d good (==2), %d bad (==4), %d unflagged/missing\n', ...
        sum(UW.ph_flag == 2), sum(UW.ph_flag == 4), sum(isnan(UW.ph_flag)));

%% ════════════════════════════════════════════════════════════════════════
%  METHOD A -- k0 calibrated against Spec pH
%% ════════════════════════════════════════════════════════════════════════
valid_spec = isfinite(UW.Spec_ph_insituT) & isfinite(UW.vrse) & ...
             isfinite(UW.temperature) & isfinite(UW.salinity) & ph_good;
fprintf('\n[Method A: Spec pH] calibration points (ph_flag==2 only): %d\n', sum(valid_spec));
if sum(valid_spec) < 3
    error('Fewer than 3 valid Spec pH calibration points.');
end

[k0_spec_pts, ~] = calc_k0_ext(UW.vrse(valid_spec), UW.temperature(valid_spec), ...
                                UW.salinity(valid_spec), UW.Spec_ph_insituT(valid_spec), k2);
k0_spec_mean = mean(k0_spec_pts, 'omitnan');
fprintf('[Method A: Spec pH] k0: n=%d, mean=%.6f, std=%.6f\n', ...
        sum(isfinite(k0_spec_pts)), k0_spec_mean, std(k0_spec_pts, 'omitnan'));

resid_spec = k0_spec_pts - k0_spec_mean;
is_outlier_spec = abs(resid_spec) > 3*std(resid_spec, 'omitnan');
fprintf('[Method A: Spec pH] outlier index/indices: %s\n', mat2str(find(is_outlier_spec)));

%% ════════════════════════════════════════════════════════════════════════
%  METHOD B -- k0 calibrated against Calc pH (from discrete DIC/TA)
%% ════════════════════════════════════════════════════════════════════════
valid_dic_ta = isfinite(UW.dic_discrete) & isfinite(UW.ta_discrete) & ...
               isfinite(UW.salinity) & isfinite(UW.temperature) ;
fprintf('\n[Method B: Calc pH] DIC/TA rows: %d\n', sum(valid_dic_ta));

[DATA_dt, headers_dt, ~] = CO2SYSv3(UW.dic_discrete(valid_dic_ta), UW.ta_discrete(valid_dic_ta), 2, 1, ...
    UW.salinity(valid_dic_ta), UW.temperature(valid_dic_ta), UW.temperature(valid_dic_ta), ...
    zeros(sum(valid_dic_ta),1), zeros(sum(valid_dic_ta),1), 0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA_dt(DATA_dt == -999) = NaN;

ph_calc_ta_dic  = nan(n, 1);
fco2_calc_ta_dic = nan(n, 1);
ph_calc_ta_dic(valid_dic_ta)   = DATA_dt(:, get_co2sys_col(headers_dt, {'pHin', 'pH_in'}));
fco2_calc_ta_dic(valid_dic_ta) = DATA_dt(:, get_co2sys_col(headers_dt, {'fCO2out', 'fCO2output', 'fCO2in'}));

fprintf('[Method B: Calc pH] CO2SYSv3(DIC,TA) complete: %d/%d rows with valid ph_calc_ta_dic\n', ...
        sum(isfinite(ph_calc_ta_dic)), n);

% valid_calib_calc = isfinite(ph_calc_ta_dic) & isfinite(UW.vrse) & isfinite(UW.temperature) & ...
%                    isfinite(UW.salinity) & ph_good;
valid_calib_calc = isfinite(ph_calc_ta_dic) & isfinite(UW.vrse) & isfinite(UW.temperature) & ...
                   isfinite(UW.salinity) & ph_good;
fprintf('[Method B: Calc pH] calibration points (ph_flag==2 only): %d\n', sum(valid_calib_calc));
if sum(valid_calib_calc) < 3
    error('Fewer than 3 valid Calc pH calibration points.');
end

[k0_calc_pts, ~] = calc_k0_ext(UW.vrse(valid_calib_calc), UW.temperature(valid_calib_calc), ...
                                UW.salinity(valid_calib_calc), ph_calc_ta_dic(valid_calib_calc), k2);
k0_calc_mean = mean(k0_calc_pts, 'omitnan');
fprintf('[Method B: Calc pH] k0: n=%d, mean=%.6f, std=%.6f\n', ...
        sum(isfinite(k0_calc_pts)), k0_calc_mean, std(k0_calc_pts, 'omitnan'));

resid_calc = k0_calc_pts - k0_calc_mean;
is_outlier_calc = abs(resid_calc) > 3*std(resid_calc, 'omitnan');
fprintf('[Method B: Calc pH] outlier index/indices: %s\n', mat2str(find(is_outlier_calc)));

%% ── Fig 1: k0 outlier diagnostic, both methods, two panels ─────────────
figure('Name', 'k0 calibration diagnostic', 'Position', [40 40 1000 420]);

subplot(1,2,1); hold on; grid on
plot(find(~is_outlier_spec), resid_spec(~is_outlier_spec), 'o')
plot(find(is_outlier_spec),  resid_spec(is_outlier_spec),  'ro', 'MarkerFaceColor', 'r')
ylabel('k0_{spec} - mean'); xlabel('calibration point index')
title('Method A: Spec pH')

subplot(1,2,2); hold on; grid on
plot(find(~is_outlier_calc), resid_calc(~is_outlier_calc), 'o')
plot(find(is_outlier_calc),  resid_calc(is_outlier_calc),  'ro', 'MarkerFaceColor', 'r')
ylabel('k0_{calc} - mean'); xlabel('calibration point index')
title('Method B: DIC/TA bottles')

sgtitle('k_0 spread by calibration method')

%% ── Apply forward over the full record ──────────────────────────────────
[pHext_tot_spec_ph_new, pHext_free_spec_ph_new] = calc_pHext(UW.vrse, UW.temperature, UW.salinity, k0_spec_mean, k2); 
[pHext_tot_ph_calc_new, pHext_free_ph_calc_new] = calc_pHext(UW.vrse, UW.temperature, UW.salinity, k0_calc_mean, k2); 
pHext_tot_spec_ph_new(ph_bad) == NaN;
pHext_free_spec_ph_new(ph_bad) == NaN;
pHext_tot_ph_calc_new(ph_bad) == NaN;
pHext_free_ph_calc_new(ph_bad) == NaN;

%% ── QC the forward-corrected pH: ph_flag + plausible-range check ────────
% See ASSUMPTION 4 -- NaN out anything ph_flag flagged bad (==4) or
% outside [PH_QC_LO, PH_QC_HI]. Both corrected series (Spec- and
% Calc-calibrated) get the same treatment, and this is the ONLY QC step
% applied to them -- everything downstream (the CSV-column comparison
% figure/stats and the fCO2 comparison's `valid_fco2` mask) inherits it
% automatically through isnan/isfinite checks on these two variables.
n_before_a = sum(isfinite(pHext_tot_spec_ph_new));
n_before_b = sum(isfinite(pHext_tot_ph_calc_new));
pHext_tot_spec_ph_new = qc_ph(pHext_tot_spec_ph_new, UW.ph_flag, PH_QC_LO, PH_QC_HI);
pHext_tot_ph_calc_new = qc_ph(pHext_tot_ph_calc_new, UW.ph_flag, PH_QC_LO, PH_QC_HI);
fprintf('\n[QC] Method A (Spec):  %d -> %d finite rows after ph_flag/range QC\n', ...
        n_before_a, sum(isfinite(pHext_tot_spec_ph_new)));
fprintf('[QC] Method B (Calc):  %d -> %d finite rows after ph_flag/range QC\n', ...
        n_before_b, sum(isfinite(pHext_tot_ph_calc_new)));

%% ── Compare each against this CSV's own pre-computed column, two panels ──
figure('Name', 'mFET pH: reproduction vs. existing CSV columns', 'Position', [60 60 1100 500]);

subplot(1,2,1); hold on; grid on
plot(UW.datetime_utc, UW.pHext_tot_spec_ph, '.k', 'DisplayName', 'CSV (existing)')
plot(UW.datetime_utc, pHext_tot_spec_ph_new, '.c', 'DisplayName', 'this script')
ylabel('pH_{total}'); xlabel('Date'); legend('Location', 'best')
title('Method A: Spec pH')

subplot(1,2,2); hold on; grid on
plot(UW.datetime_utc, UW.pHext_tot_ph_calc, '.k', 'DisplayName', 'CSV (existing)')
plot(UW.datetime_utc, pHext_tot_ph_calc_new, '.c', 'DisplayName', 'this script')
ylabel('pH_{total}'); xlabel('Date'); legend('Location', 'best')
title('Method B: Calc pH')

resid_a = pHext_tot_spec_ph_new - UW.pHext_tot_spec_ph;
resid_b = pHext_tot_ph_calc_new - UW.pHext_tot_ph_calc;
fprintf('\nReproduction check vs. existing CSV columns:\n');
fprintf('  Method A (Spec):  n=%d, mean diff=%.6f, std diff=%.6f\n', ...
        sum(isfinite(resid_a)), mean(resid_a, 'omitnan'), std(resid_a, 'omitnan'));
fprintf('  Method B (Calc):  n=%d, mean diff=%.6f, std diff=%.6f\n', ...
        sum(isfinite(resid_b)), mean(resid_b, 'omitnan'), std(resid_b, 'omitnan'));

%% ════════════════════════════════════════════════════════════════════════
%  fCO2 comparison: three methods vs. measured underway fCO2
%% ════════════════════════════════════════════════════════════════════════
% Anchored on the TA bottles (ta_discrete rows -- a discrete sample, used
% only at its own native row, never interpolated/nearest-matched). For
% the pH side of Methods 1-2, rather than the raw Spec pH bottles
% (Spec_ph_insituT -- a DIFFERENT discrete sample that never coincides
% with ta_discrete's rows, see the earlier investigation), use
% pHext_tot_spec_ph_new -- the mFET's own forward-corrected, Spec-pH-
% calibrated pH, which is a continuous quantity (built from vrse/
% temperature/salinity, all densely sampled) and therefore already has a
% real, non-interpolated value at every ta_discrete row. This keeps the
% "never interpolate a discrete sample" rule intact while still letting
% Methods 1-2 run: TA is the discrete bottle value at its own row; pH is
% the mFET's own continuous corrected reading at that same row -- no
% cross-discrete matching anywhere. The underway equilibrator fCO2
% record, by contrast, IS a continuous instrument time series, so it
% alone is linearly interpolated (via a QC'd interpolant, not
% nearest-in-time lookup) onto these same rows.
valid_fco2 = ~isnan(pHext_tot_spec_ph_new) & ~isnan(pHext_tot_ph_calc_new) & ~isnan(UW.ta_discrete) & ~isnan(UW.dic_discrete);
fprintf('\n[fCO2 comparison] rows with Spec pH, Calc pH, and discrete TA: %d\n', sum(valid_fco2));
if sum(valid_fco2) < 3
    error('Fewer than 3 valid rows for the fCO2 comparison.');
end

sal_f  = UW.salinity(valid_fco2);
temp_f = UW.temperature(valid_fco2);
ta_f   = UW.ta_discrete(valid_fco2);           % TA bottles, native row
dic_f   = UW.dic_discrete(valid_fco2);           % TA bottles, native row
spec_f = pHext_tot_spec_ph_new(valid_fco2);    % mFET pH (Spec-calibrated), native row
calc_mfet_f = pHext_tot_ph_calc_new(valid_fco2);   % mFET pH (Calc-calibrated), native row
n_f    = sum(valid_fco2);
t_f    = UW.datetime_utc(valid_fco2);

% ── Interpolated QC'd underway fCO2 onto these rows ──
uw_ok = isfinite(UW.fCO2_SW_SST_uatm);
%uw_ok = isfinite(UW.fCO2_SW_SST_uatm) & UW.WOCE_QC_FLAG == 2;
fprintf('[fCO2 comparison] QC''d underway fCO2 available at %d/%d underway rows to interpolate from\n', ...
        sum(uw_ok), n);
if sum(uw_ok) < 2
    error('Fewer than 2 QC''d (WOCE_QC_FLAG==2) underway fCO2 rows -- can''t build an interpolant.');
end
t_ok_num = datenum(UW.datetime_utc(uw_ok)); %#ok<DATNM>
fco2_ok  = UW.fCO2_SW_SST_uatm(uw_ok);
% [t_ok_num, iu] = unique(t_ok_num);   % interp1 requires strictly monotonic x
% fco2_ok = fco2_ok(iu);

UW.fco2_interp = interp1(t_ok_num, fco2_ok, datenum(UW.datetime_utc), 'linear'); %#ok<DATNM>
fco2_meas = UW.fco2_interp(valid_fco2) ;

fprintf('[fCO2 comparison] linearly-interpolated measured fCO2 available for %d/%d rows\n', ...
        sum(isfinite(fco2_meas)), n_f);
%% ── Method 1: Spec pH + TA, CO2SYSv3 normal ─────────────────────────────
[DATA1, headers1, ~] = CO2SYSv3(spec_f, dic_f, 3, 2, sal_f, temp_f, temp_f, ...
    zeros(n_f,1), zeros(n_f,1), 0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA1(DATA1 == -999) = NaN;
fco2_spec_normal = DATA1(:, get_co2sys_col(headers1, {'fCO2out', 'fCO2output', 'fCO2in'}));

%% ── Method 2: Spec pH + TA, CO2SYSv3 with pK1 -0.014 AND pK2 +0.014 ─────
% Both a pK1 AND a pK2 shift are needed simultaneously here, which the
% vendored CO2SYSv3's only perturbation hook (a single global PertK/
% Perturb pair, one named constant at a time -- see functions/
% CO2SYSv3_pKpert.m's header for the exact mechanism it's based on)
% cannot do. Using CO2SYSv3_pKpert.m instead -- a copy of CO2SYSv3 with
% proper 'dpK1'/'dpK2' name-value options (ordinary function arguments,
% not globals, so nothing to leak/reset between calls). dpK1/dpK2 are
% desired pK shifts directly: pK_used = pK_nominal + dpK.
[DATA2, headers2, ~] = CO2SYSv3_pKpert(spec_f, dic_f, 3, 2, sal_f, temp_f, temp_f, ...
    zeros(n_f,1), zeros(n_f,1), 0, 0, 0, 0, 1, 10, 1, 2, 2, ...
    'dpK1', -0.014, 'dpK2', 0.014);
DATA2(DATA2 == -999) = NaN;
fco2_spec_pka_adj = DATA2(:, get_co2sys_col(headers2, {'fCO2out', 'fCO2output', 'fCO2in'}));

% % to show impact of k0 outlier:
% k0 = -1.3985 ;
% spec_f = pHext_tot_spec_ph_new(valid_fco2);    % mFET pH (Spec-calibrated), native row
% 
% [pHext_tot_spec_ph_new, pHext_free_spec_ph_new] = calc_pHext(UW.vrse, UW.temperature, UW.salinity, k0, k2); 


%% ── Method 3: fCO2 already internally consistent with DIC/TA bottles ──
fco2_calc = fco2_calc_ta_dic(valid_fco2);

%% ── Method 4: mFET pH (Calc-calibrated) + TA, CO2SYSv3 normal ───────────
% Direct analog of Method 1, but using pHext_tot_ph_calc_new (the mFET
% calibrated against Calc pH, Method B) instead of pHext_tot_spec_ph_new.
[DATA4, headers4, ~] = CO2SYSv3(calc_mfet_f, dic_f, 3, 2, sal_f, temp_f, temp_f, ...
    zeros(n_f,1), zeros(n_f,1), 0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA4(DATA4 == -999) = NaN;
fco2_calc_mfet = DATA4(:, get_co2sys_col(headers4, {'fCO2out', 'fCO2output', 'fCO2in'}));

%% ── Compare all four against the interpolated measured fCO2 ────────────
% fco2_meas already built above (linear interpolation of the QC'd record).
fprintf('\n%-32s %8s %8s %8s %8s\n', 'fCO2 method', 'n', 'mean diff', 'std diff', 'RMSE');
report('1. mFET (Spec_{corr})',        fco2_spec_normal  - fco2_meas)
report('2. mFET (Spec_{corr}), pK1-0.014,pK2+0.014',    fco2_spec_pka_adj  - fco2_meas)
report('3. DIC/TA bottles',       fco2_calc          - fco2_meas)
report('4. mFET (Calc_{corr})',        fco2_calc_mfet     - fco2_meas)

%% ── Fig 2: fCO2 method comparison ────────────────────────────────────────
figure('Name', 'fCO2: four methods vs. measured underway fCO2', 'Position', [60 60 1500 420]);

subplot(1,4,1); hold on; grid on
scatter(fco2_spec_normal, fco2_meas, 40, 'filled')
plot_1to1(fco2_spec_normal, fco2_meas)
xlabel('Calculated fCO_2 (\muatm)'); ylabel('Measured fCO_2 (\muatm)')
title('1. mFET (Spec_{corr})')

subplot(1,4,2); hold on; grid on
scatter(fco2_spec_pka_adj, fco2_meas, 40, 'filled')
plot_1to1(fco2_spec_pka_adj, fco2_meas)
xlabel('Calculated fCO_2 (\muatm)'); ylabel('Measured fCO_2 (\muatm)')
title('2. mFET (Spec_{corr}), pK_1-0.014,pK_2+0.014')

subplot(1,4,3); hold on; grid on
scatter(fco2_calc, fco2_meas, 40, 'filled')
plot_1to1(fco2_calc, fco2_meas)
xlabel('Calculated fCO_2 (\muatm)'); ylabel('Measured fCO_2 (\muatm)')
title('3. DIC/TA bottles')

subplot(1,4,4); hold on; grid on
scatter(fco2_calc_mfet, fco2_meas, 40, 'filled')
plot_1to1(fco2_calc_mfet, fco2_meas)
xlabel('Calculated fCO_2 (\muatm)'); ylabel('Measured fCO_2 (\muatm)')
title('4. mFET (Calc_{corr})')

sgtitle('fCO_2: four pH-based methods vs. measured underway fCO_2')

%% ── Fig 3: residual (calc - measured) vs. time, all four methods ────────
figure('Name', 'fCO2 residuals vs. time', 'Position', [60 60 1100 450]); hold on; grid on
% t_f already built above (fCO2 interpolation section).
plot(t_f, fco2_spec_normal - fco2_meas, 'o', 'DisplayName', '1. mFET (Spec_{corr})')
plot(t_f, fco2_spec_pka_adj - fco2_meas, 's', 'DisplayName', '2. mFET (Spec_{corr}), pK_1-0.014,pK_2+0.014')
plot(t_f, fco2_calc - fco2_meas, '^', 'DisplayName', '3. DIC/TA bottles')
plot(t_f, fco2_calc_mfet - fco2_meas, 'd', 'DisplayName', '4. mFET (Calc_{corr})')
yline(0, 'k:', 'HandleVisibility', 'off')
ylabel('Calculated - Measured fCO_2 (\muatm)'); xlabel('Date')
legend('Location', 'best')
title('fCO_2 residuals by method')

%% ── Fig 4: time series , all four methods ────────
figure('Name', 'fCO2 vs. time', 'Position', [60 60 1100 450]); hold on; grid on
% t_f already built above (fCO2 interpolation section).
d = ~isnan(UW.fCO2_SW_SST_uatm) ;
plot(UW.datetime_utc(d), UW.fCO2_SW_SST_uatm(d), '-k','Linewidth',1.5, 'DisplayName', 'Meas fCO_2')
plot(t_f, fco2_spec_normal, 'o', 'DisplayName', '1. mFET (Spec_{corr})')
plot(t_f, fco2_spec_pka_adj, 's', 'DisplayName', '2. mFET (Spec_{corr}), pK_1-0.014,pK_2+0.014')
plot(t_f, fco2_calc, '^', 'DisplayName', '3. DIC/TA bottles')
plot(t_f, fco2_calc_mfet, 'd', 'DisplayName', '4. mFET (Calc_{corr})')
yline(0, 'k:', 'HandleVisibility', 'off')
ylabel('Calculated - Measured fCO_2 (\muatm)'); xlabel('Date')
legend('Location', 'best')
title('fCO_2 by method')

%% ── Local functions ───────────────────────────────────────────────────
function report(label, resid)
    resid = resid(isfinite(resid));
    fprintf('%-32s %8d %8.2f %8.2f %8.2f\n', label, numel(resid), ...
            mean(resid), std(resid), sqrt(mean(resid.^2)));
end

function plot_1to1(x, y)
    x = x(:); y = y(:);
    ok = isfinite(x) & isfinite(y);
    if sum(ok) < 2
        return
    end
    both = [x(ok); y(ok)];
    span = max(both) - min(both);
    if span == 0
        pad = max(abs(both(1)) * 0.05, 0.01);
    else
        pad = span * 0.05;
    end
    lims = [min(both) - pad, max(both) + pad];
    if numel(lims) ~= 2 || ~all(isfinite(lims)) || lims(1) >= lims(2)
        return
    end
    plot(lims, lims, 'k--', 'HandleVisibility', 'off')
    xlim(lims); ylim(lims); axis square
end

function ph_out = qc_ph(ph_in, ph_flag, lo, hi)
% QC_PH  NaN out mFET pH values that are either explicitly flagged bad
% (ph_flag == 4, WOCE-style) or fall outside a plausible in-situ ocean pH
% range [lo, hi] (total scale) -- see ASSUMPTION 4 in this script's
% header for how [lo, hi] was chosen. ph_flag == NaN (no flag/no data) is
% left as-is here since ph_in is already NaN wherever the underlying vrse
% reading was missing.
ph_out = ph_in;
ph_out(ph_flag == 4) = NaN;
ph_out(ph_out < lo | ph_out > hi) = NaN;
end

function col = get_co2sys_col(headers, candidates)
% Same named-header lookup pattern used throughout this repo (see
% underway_ph_calibration_dic_ta.m / bottle_ph_calibration_dic_ta.m) --
% always resolve columns by name, never by hardcoded position.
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
