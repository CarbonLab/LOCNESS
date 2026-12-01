%% underway_ph_calibration_dic_ta.m
%  mFET recalibration following J. Rheuban's notebook. Reproduces
%  pHext_tot_ph_calc.
%  Last update: 4 August 2026

%  Process:
%  pH is calculated using DIC / TA discrete underway samples
%  k0 is calculated using VRSE and this calculated pH 
%  mean k0 is used to recalculate the mFET pH
%
%  IMPORTANT: this is NOT the same calibration as mFET_corr.m:
%    mFET_corr.m calibrates k0 against CTD/Niskin BOTTLE Spec pH
%    (bottles.pH_insitu, depth <= 5 m) -- a different reference
%    dataset. 
% 
%  REQUIREMENTS: calc_k0_ext.m, calc_pHext.m, CO2SYSv3 on path.
%
%  ASSUMPTIONS:
%   1. Uses CO2SYSv3 (MATLAB, J. Sharp) in place of PyCO2SYS -- both
%      implement the same underlying equations/constants (same K1/K2,
%      KSO4, KF, boron options matched to the notebook's kwargs below), so
%      this substitution should not itself cause a meaningful numerical
%      difference, but is worth knowing if you're diffing bit-for-bit.
%   2. No depth/pressure term -- matches the notebook's kwargs (no
%      "pressure" key given to PyCO2SYS, which defaults to 0 dbar).
%   3. Reads the merged/corrected CSV (already has dic_discrete,
%      ta_discrete, vrse, ph_flag, AND the existing pHext_tot_ph_calc
%      column for direct comparison), not the raw sensors-only CSV.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
uw_file = fullfile(GDRIVE_DATA, '20260816_underway_phcorr.csv');

if exist('CO2SYSv3', 'file') ~= 2
    error('CO2SYSv3 not found on path -- required.');
end

%% ── Load underway data ────────────────────────────────────────────────
UW = readtable(uw_file, 'VariableNamingRule', 'preserve');
UW.datetime_utc = datetime(UW.datetime_utc, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');
n = height(UW);
fprintf('Loaded %d underway rows from %s\n', n, uw_file);

%% ── QC (mirrors notebook cell 5) ──────────────────────────────────────
ph_corrected = UW.ph_corrected;
UW.vrse(UW.ph_flag == 4) = NaN;
ph_corrected(UW.ph_flag == 4) = NaN;
ph_corrected(ph_corrected > 9.5) = NaN;
ph_corrected(ph_corrected < 7.75) = NaN;

%% ── DIC/TA -> pH via CO2SYSv3 ──
% par1 = DIC (type 2)
% par2 = TA (type 1)
% TEMPOUT = 25 
% PRESIN/PRESOUT = 0
% opt_k_carbonic=10 (Leuker)
% opt_k_bisulfate=1 (Dickson)
% opt_total_borate=2 (Lee et al.)
% opt_k_fluoride=2 (Perez & Fraga)
% opt_pH_scale=1 (Total)
% -- identical options to Jennie's notebook

[DATA, headers, ~] = CO2SYSv3(UW.dic_discrete, UW.ta_discrete, 2, 1, ...
    UW.salinity, UW.temperature, 25*ones(n,1), zeros(n,1), zeros(n,1), ...
    0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA(DATA == -999) = NaN;

phin_col  = get_co2sys_col(headers, {'pHin', 'pH_in'}); 
ph_calc_ta_dic = DATA(:, phin_col);   % pH at in-situ

fprintf('CO2SYSv3(DIC,TA) complete: %d/%d rows with valid ph_calc_ta_dic\n', ...
        sum(isfinite(ph_calc_ta_dic)), n);
%% -- Plot the bottles versus the mFET
figure(42342); clf
hold on; grid on
scatter(ph_corrected, UW.Spec_ph_insituT,55,'filled','MarkerFaceAlpha',.5,'MarkerFaceColor',[0.2000    0.6941    0.8431])
scatter(ph_corrected, ph_calc_ta_dic,55,'filled','MarkerFaceAlpha',.5,'MarkerFaceColor',[1.0000    0.6510         0])
plot(7.9:.1:8.2,7.9:.1:8.2,'b--')
legend('Spec pH', 'Calc pH','location','SE')
ylabel('discrete pH_{total}')
xlabel('mFET pH_{total}')
title('Underway pH')
axis square
%% ── Calibrate k0 against ph_calc_ta_dic (mirrors notebook cell 28) ──────
valid = isfinite(ph_calc_ta_dic) & isfinite(UW.vrse) & isfinite(UW.temperature) & isfinite(UW.salinity);
fprintf('Discrete DIC/TA match points for calibration: %d\n', sum(valid));
if sum(valid) < 3
    error('Fewer than 3 valid DIC/TA calibration points -- check dic_discrete/ta_discrete QC flags.');
end

k2 = -0.0010700;   % matches notebook cell 28 and mFET_corr.m's "k2 for MFET 005"

[k0_tadic, ~] = calc_k0_ext(UW.vrse(valid), UW.temperature(valid), UW.salinity(valid), ...
                            ph_calc_ta_dic(valid), k2);
k0_mean = mean(k0_tadic, 'omitnan');
fprintf('k0_tadic: n=%d, mean=%.6f, std=%.6f\n', ...
        sum(isfinite(k0_tadic)), k0_mean, std(k0_tadic, 'omitnan'));

%% Outlier test
resid = k0_tadic - k0_mean;
is_outlier = abs(resid) > 3*std(resid, 'omitnan');   % flag anything beyond 3 std

figure(4230); clf
hold on
plot(find(~is_outlier), resid(~is_outlier), 'o')
plot(find(is_outlier),  resid(is_outlier),  'ro', 'MarkerFaceColor', 'r')
grid on
ylabel('k0_{tadic} - mean')
fprintf('Outlier index/indices: %s\n', mat2str(find(is_outlier)));
title('k_0 spread')

%% ── Apply forward over the full record 
[pHext_tot_ph_calc, pHext_free_ph_calc] = calc_pHext(UW.vrse, UW.temperature, UW.salinity, k0_mean, k2); %#ok<ASGLU>
nanmean(pHext_tot_ph_calc)
%% ── Compare against the CSV's own pre-computed pHext_tot_ph_calc ────────
if ismember('pHext_tot_ph_calc', UW.Properties.VariableNames)
    resid = pHext_tot_ph_calc - UW.pHext_tot_ph_calc;
    fprintf('\nComparison against this CSV''s existing pHext_tot_ph_calc column:\n');
    fprintf('  n=%d, mean diff=%.6f, std diff=%.6f, max abs diff=%.6f\n', ...
            sum(isfinite(resid)), mean(resid, 'omitnan'), std(resid, 'omitnan'), ...
            max(abs(resid), [], 'omitnan'));
    fprintf('  (near-zero here means this MATLAB reproduction matches the notebook''s\n');
else
    warning('No existing pHext_tot_ph_calc column found in %s to compare against.', uw_file);
end

%% ── Plot ───────────────────────────────────────────────────────────────
figure('Position', [60 60 1100 500])
subplot 211
grid on
hold on

plot(UW.datetime_utc, UW.pHext_tot_ph_calc,'.k', 'DisplayName', 'WHOI')
plot(UW.datetime_utc, pHext_tot_ph_calc, '.c', 'DisplayName', 'shawnee')
ylim([7.9 9.2])
ylabel('pH')

ylabel('pH_{total}'); xlabel('Date'); grid on; legend('Location', 'best')
subplot 212

plot(UW.datetime_utc, UW.pHext_tot_ph_calc - pHext_tot_ph_calc,'.r')
ylabel('\DeltapH')

% save as corrected mFET pH
UW.ph_corrected = pHext_tot_ph_calc ;
UW.ph_corrected(UW.ph_flag == 4) = NaN;
%% -- Plot the bottles versus the mFET
figure(42342); 
hold on; grid on
scatter(UW.ph_corrected, UW.Spec_ph_insituT,55,'filled','MarkerFaceAlpha',.9,'MarkerFaceColor',[0.2000    0.6941    0.8431])
scatter(UW.ph_corrected, ph_calc_ta_dic,55,'filled','MarkerFaceAlpha',.9,'MarkerFaceColor',[1.0000    0.6510         0])

legend('Spec pH', 'Calc pH','location','SE')
ylabel('discrete pH_{total}')
xlabel('mFET pH_{total}')
title('Underway pH')

%% -- Plot the bottles versus the mFET
figure(423423); clf
hold on; grid on
scatter(UW.ph_corrected, UW.Spec_ph_insituT,55,'filled','MarkerFaceAlpha',.7)
scatter(UW.ph_corrected, ph_calc_ta_dic,55,'filled','MarkerFaceAlpha',.7)
plot(7.9:.1:8.2,7.9:.1:8.2,'b--')
legend('Spec pH', 'Calc pH','location','SE')
ylabel('discrete pH_{total}')
xlabel('corrected mFET pH_{total}, corr')
title('Underway pH')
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
