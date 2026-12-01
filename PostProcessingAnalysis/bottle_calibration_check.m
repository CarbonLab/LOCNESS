%% bottle_calibration_check.m
% =========================================================================
% Calibration check: TA, DIC, and pH algorithm skill against discrete
% bottle samples.
%
% Consolidates and cleans up work already prototyped ad hoc in
% bottleData.m and ph_algorithm_test.m into one script with a single,
% consistent bias/RMSE/R^2 summary table across all algorithm-variable
% combinations, rather than scattered one-off figures.
%
% Algorithms checked:
%   TA   : LIAR (LIARv2), ESPER (ESPER_TSO, mixed method), CANYON-B
%   DIC  : ESPER (direct output), CO2SYS(TA_LIAR, pH_bottle),
%          CO2SYS(TA_CANB, pH_CANB), CO2SYS(TA_bottle, pH_bottle)
%          [this last one isolates CO2SYS's own skill from any TA
%          algorithm's error, since both inputs are then bottle-measured]
%   pH   : ESPER, CANYON-B  (vs. Spec pH, in-situ, total scale)
%
% ALL comparisons (TA, DIC, AND pH) are restricted to samples judged
% OUTSIDE the alkalinity patch (Rhodamine <= RHOD_OUTSIDE_PATCH), matching
% the convention already used in bottleData.m/underwaySignal.m -- patch
% samples have real, algorithm-independent TA elevation from the NaOH
% addition and are not informative about algorithm skill. pH was
% previously left un-restricted (all valid samples) on the reasoning that
% pH reference algorithms aren't expected to see the same alkalinity-
% driven offset -- changed to match TA/DIC so every comparison in this
% script draws from the same outside-patch sample set.
%
% REQUIREMENTS (not vendored in this repo -- must be on the MATLAB path):
%   - LIARv2:        https://github.com/BRCScienceProducts/LIRs
%   - ESPER:         https://github.com/BRCScienceProducts/ESPER (ESPER_TSO)
%   - CANYON-B:      CANYONB.m (Bittig et al., 2018)
%   - CO2SYSv3 (J. Sharp) -- standardized on throughout this script, per
%     lab convention (see ASSUMPTION 4).
%
% ASSUMPTIONS -- flagged rather than silently guessed, since I do not have
% MATLAB available to execute this against your actual bottle data:
%   1. Field names follow bottleData.m / ph_algorithm_test.m exactly:
%      bottles.{Spec_pH, Spec_pH_Flag, TA, TA_Flag, DIC, DIC_Flag,
%      CTDSAL, CTDTEMP_ITS90, CTDOXY, CTDPRES, Depth, Cast_number,
%      Silicate, Phosphate, Rhodamine, pH_insitu, Latitude, Longitude,
%      Datetime_UTC, Date, Time_UTC}. If your bottles.mat uses different
%      names, the load/QC block below is the only place that needs
%      updating.
%   2. bottles.pH_insitu (spectrophotometric pH, converted to in-situ
%      temperature) is used as the ground truth for all pH comparisons,
%      matching every other script in this repo that touches bottle pH.
%   3. CANYON-B's pH output needs the offset correction already derived
%      in ph_algorithm_test.m (canb.pH + (canb.pH*0.0404 - 0.3168)) to be
%      comparable to Spec pH total scale -- reused as-is here, not
%      re-derived. If that offset was itself fit on this same bottle set,
%      the CANYON-B pH comparison below is partially circular; flagging
%      this rather than silently presenting it as an independent check.
%   4. CO2SYSv3 is used everywhere in this script (LIAR/bottle-TA branches
%      and the CANYON-B branch alike), matching ph_algorithm_test.m's
%      18-arg signature (..., NH4=0, H2S=0, pHSCALEIN, K1K2CONSTANTS,
%      KSO4CONSTANT, KFCONSTANT, BORON) and the lab's stated preference to
%      standardize on v3 going forward. DIC/TCO2 is still extracted by
%      named-header lookup (get_co2sys_col) rather than a hardcoded index,
%      but as a safety net rather than out of real uncertainty: I checked
%      whether calibrateAUVs_iso.m's "DIC = DATA(:,1)" (vs. column 2
%      everywhere else) could be a CO2SYS-vs-CO2SYSv3 column-order
%      difference, and it is not. ph_algorithm_test.m's own inline
%      comments document exactly which columns shifted when the lab moved
%      to CO2SYSv3 -- OmegaARin 16->18, OmegaCAin 15->17, pH25atm 18->20,
%      all +2 -- consistent with CO2SYSv3 inserting two new columns
%      (NH3Alk, H2SAlk) after the phosphate/silicate-alkalinity block,
%      well after TCO2. Columns 1-4 (TAlk, TCO2, pHin, pCO2in) are before
%      that insertion point and are unchanged between plain CO2SYS and
%      CO2SYSv3 -- confirmed independently against PyCO2SYS's MATLAB-clone
%      docs (pyco2sys.readthedocs.io/en/latest/co2sys), which preserve the
%      original CO2SYS-MATLAB HEADERS order column-for-column. TCO2 is
%      column 2 in both versions. calibrateAUVs_iso.m also calls plain
%      CO2SYS, not CO2SYSv3, so the mismatch isn't even a cross-version
%      comparison -- its own inline comment says "Extract DIC (column 2)"
%      directly above code that reads column 1, i.e. it's a plain
%      off-by-one bug, independent of which CO2SYS version is in use.
%      Worth checking whether that bug propagated into any saved
%      s209/s210/lrauv DIC values from that script.
%
% Author: Claude (Cowork), scaffolded for Shawnee Traylor
% Date: July 2026
% =========================================================================

set(groot, ...
    'defaultAxesFontSize', 16, ...
    'DefaultLineLineWidth', 2, ...
    'defaultTextFontSize', 16, ...
    'defaultTextFontSizeMode', 'manual', ...
    'defaultLegendFontSize', 14, ...
    'defaultLegendFontSizeMode', 'manual');

%% ===== CONFIG =====
RHOD_OUTSIDE_PATCH = 0.14;   % matches bottleData.m's patch exclusion mask
SILICATE_DEFAULT   = 5.0;   % umol/kg, fallback if per-cast interpolation fails
PHOSPHATE_DEFAULT  = 0.5;   % umol/kg

%% ===== LOAD & QC =====
fprintf('Loading bottles.mat...\n');
load(fullfile('data', 'bottles.mat'));   % provides `bottles`

bottles.Spec_pH(bottles.Spec_pH_Flag ~= 2) = NaN;
bottles.TA(bottles.TA_Flag ~= 2)           = NaN;
bottles.DIC(bottles.DIC_Flag ~= 2)         = NaN;
bottles.pH_calc_insitu(bottles.DIC_Flag ~= 2) = NaN;

bottles.sal  = bottles.CTDSAL;
bottles.temp = bottles.CTDTEMP_ITS90;
bottles.doxy = bottles.CTDOXY;
bottles.pres = bottles.CTDPRES;

bottles.datetime = bottles.Date + timeofday(bottles.Time_UTC);
bottles.dn = datenum(bottles.datetime);

n = height(bottles);
fprintf('  %d bottle samples loaded\n', n);

% Outside-patch mask for TA/DIC algorithm comparisons
outside = bottles.Rhodamine <= RHOD_OUTSIDE_PATCH;
fprintf('  %d/%d samples outside patch (Rhodamine <= %.2f)\n', sum(outside), n, RHOD_OUTSIDE_PATCH);

%% ===== INTERPOLATE SILICATE/PHOSPHATE PER CAST (mirrors bottleData.m) =====
casts = unique(bottles.Cast_number);
silicate_interp  = nan(n, 1);
phosphate_interp = nan(n, 1);

for i = 1:numel(casts)
    idx = bottles.Cast_number == casts(i);
    depth_c = bottles.Depth(idx);

    sio4 = bottles.Silicate(idx);
    valid_sio4 = ~isnan(sio4);
    if sum(valid_sio4) >= 2
        silicate_interp(idx) = interp1(depth_c(valid_sio4), sio4(valid_sio4), depth_c, 'linear', 'extrap');
    else
        silicate_interp(idx) = mean(sio4, 'omitnan');
    end

    po4 = bottles.Phosphate(idx);
    valid_po4 = ~isnan(po4);
    if sum(valid_po4) >= 2
        phosphate_interp(idx) = interp1(depth_c(valid_po4), po4(valid_po4), depth_c, 'linear', 'extrap');
    else
        phosphate_interp(idx) = mean(po4, 'omitnan');
    end
end
silicate_interp(isnan(silicate_interp))   = SILICATE_DEFAULT;
phosphate_interp(isnan(phosphate_interp)) = PHOSPHATE_DEFAULT;

%% ===== COMPUTE TA/pH ESTIMATES FROM EACH ALGORITHM =====
sdn = bottles.dn(:);
lat = bottles.Latitude(:);
lon = bottles.Longitude(:);
pres = bottles.pres(:);
temp = bottles.temp(:);
sal  = bottles.sal(:);
doxy = bottles.doxy(:);

% --- LIAR ---
TA_LIAR = nan(n, 1); TA_LIAR_unc = nan(n, 1);
if exist('LIAR', 'file') == 2
    fprintf('\nRunning LIAR...\n');
    coords = [lon, lat, bottles.Depth(:)];
    has_o2 = sum(~isnan(doxy)) > 0.5 * n;
    if has_o2
        [TA_LIAR, TA_LIAR_unc] = LIAR(coords, [sal, doxy, temp], [1, 6, 7]);
    else
        [TA_LIAR, TA_LIAR_unc] = LIAR(coords, [sal, temp], [1, 7]);
    end
else
    warning('LIAR not found on path -- TA_LIAR left as NaN.');
end
% add in LIAR bias before going forward - want to do this for all the
% assets
bias_LIAR = 4.3730;
TA_LIAR = TA_LIAR +bias_LIAR ;

% --- ESPER (mixed method; gives TA, DIC, pH directly) ---
TA_ESPER = nan(n, 1); DIC_ESPER = nan(n, 1); pH_ESPER = nan(n, 1);
if exist('ESPER_TSO', 'file') == 2
    fprintf('Running ESPER_TSO...\n');
    [EspMixed, ~] = ESPER_TSO(lat, lon, bottles.Depth(:), sal, temp, doxy, sdn);
    TA_ESPER  = reshape(EspMixed.TA, size(sal));
    DIC_ESPER = reshape(EspMixed.DIC, size(sal));
    pH_ESPER  = reshape(EspMixed.pH, size(sal));
else
    warning('ESPER_TSO not found on path -- TA_ESPER/DIC_ESPER/pH_ESPER left as NaN.');
end

% --- CANYON-B (gives TA, pH directly; correction offset from
% ph_algorithm_test.m to make pH comparable to Spec pH) ---
TA_CANB = nan(n, 1); pH_CANB = nan(n, 1); DIC_CANB = nan(n, 1);
if exist('CANYONB', 'file') == 2
    fprintf('Running CANYONB...\n');
    canb = CANYONB(sdn, lat, lon, pres, temp, sal, doxy, {'AT', 'SiOH4', 'PO4', 'pH'});
    TA_CANB = canb.AT(:);
    pH_CANB_raw = canb.pH(:);
    pH_CANB = pH_CANB_raw + (pH_CANB_raw * 0.0404 - 0.3168);   % see ASSUMPTION 3
    pH_CANB(pH_CANB > 8.8 | pH_CANB < 7) = NaN;

    DIC_CANB = run_co2sys_ta_ph(TA_CANB, pH_CANB, sal, temp, bottles.Depth(:), canb.SiOH4(:), canb.PO4(:));
else
    warning('CANYONB not found on path -- TA_CANB/pH_CANB/DIC_CANB left as NaN.');
end

%% ===== DIC FROM CO2SYS(TA, bottle pH) FOR EACH TA SOURCE =====
DIC_from_LIAR    = run_co2sys_ta_ph(TA_LIAR,      bottles.Spec_pH_insitu, sal, temp, bottles.Depth(:), silicate_interp, phosphate_interp);
DIC_from_bottle  = run_co2sys_ta_ph(bottles.TA,    bottles.Spec_pH_insitu, sal, temp, bottles.Depth(:), silicate_interp, phosphate_interp);

%% ===== COMPARISON TABLE: TA vs bottle TA (outside patch only) =====
fprintf('\n=========================================================\n');
fprintf('TA vs. bottle TA (outside patch, n=%d)\n', sum(outside));
fprintf('=========================================================\n');
fprintf('%-22s %8s %8s %8s %10s %10s\n', 'Algorithm', 'bias', 'RMSE', 'R2', 'slope', 'intercept');

ta_results = compare_to_bottle('LIAR',    TA_LIAR,  bottles.TA, outside);
ta_results = [ta_results; compare_to_bottle('ESPER',   TA_ESPER, bottles.TA, outside)];
ta_results = [ta_results; compare_to_bottle('CANYON-B',TA_CANB,  bottles.TA, outside)];
print_comparison_table(ta_results);

figure('Name', 'TA algorithm comparison', 'Position', [100 100 1400 450]);
plot_ta_dic_comparison(bottles.TA, {TA_LIAR, TA_ESPER, TA_CANB}, {'LIAR', 'ESPER', 'CANYON-B'}, outside, 'TA (\mumol kg^{-1})');
sgtitle('Total Alkalinity: algorithm vs. bottle (outside patch)','fontsize',22);

%% ===== COMPARISON TABLE: DIC vs bottle DIC (outside patch only) =====
fprintf('\n=========================================================\n');
fprintf('DIC vs. bottle DIC (outside patch, n=%d)\n', sum(outside));
fprintf('=========================================================\n');
fprintf('%-22s %8s %8s %8s %10s %10s\n', 'Method', 'bias', 'RMSE', 'R2', 'slope', 'intercept');

dic_results = compare_to_bottle('ESPER (direct)',        DIC_ESPER,       bottles.DIC, outside);
dic_results = [dic_results; compare_to_bottle('CO2SYS(TA LIAR)',   DIC_from_LIAR,   bottles.DIC, outside)];
dic_results = [dic_results; compare_to_bottle('CO2SYS(TA CANB)',   DIC_CANB,        bottles.DIC, outside)];
dic_results = [dic_results; compare_to_bottle('CO2SYS(TA bottle)', DIC_from_bottle, bottles.DIC, outside)];
print_comparison_table(dic_results);

figure('Name', 'DIC algorithm comparison', 'Position', [100 100 1600 450]);
plot_ta_dic_comparison(bottles.DIC, {DIC_ESPER, DIC_from_LIAR, DIC_CANB, DIC_from_bottle}, ...
    {'ESPER (direct)', 'CO2SYS(TA LIAR)', 'CO2SYS(TA CANB)', 'CO2SYS(TA bottle)'}, outside, 'DIC (\mumol kg^{-1})');
sgtitle('Dissolved Inorganic Carbon: algorithm vs. bottle (outside patch)','fontsize',22);
% Note: "CO2SYS(TA bottle)" isolates CO2SYS's own DIC skill given a
% perfect TA input -- any residual bias/RMSE there is CO2SYS/constants
% error (or bottle pH/TA/DIC measurement inconsistency), not a TA
% algorithm's error.

%% ===== COMPARISON TABLE: pH vs bottle Spec pH (outside patch only) =====
% Now restricted to the same outside-patch mask as TA/DIC above (see the
% header note on why this was changed from the previous all-samples
% convention).
fprintf('\n=========================================================\n');
fprintf('pH vs. bottle calc pH (in-situ, total scale) (outside patch, n=%d)\n', sum(outside));
fprintf('=========================================================\n');
fprintf('%-22s %8s %8s %8s %10s %10s\n', 'Algorithm', 'bias', 'RMSE', 'R2', 'slope', 'intercept');

ph_results = compare_to_bottle('ESPER',    pH_ESPER, bottles.pH_calc_insitu, outside);
ph_results = [ph_results; compare_to_bottle('CANYON-B', pH_CANB,  bottles.pH_calc_insitu, outside)];
print_comparison_table(ph_results);

figure('Name', 'pH algorithm comparison', 'Position', [100 100 1000 450]);
plot_ta_dic_comparison(bottles.pH_calc_insitu, {pH_ESPER, pH_CANB}, {'ESPER', 'CANYON-B'}, outside, 'pH (total scale)');
sgtitle('pH reference algorithms vs. bottle calc pH (outside patch)','fontsize',22);

%% ===== SAVE =====
save(fullfile('data', 'bottle_calibration_check_results.mat'), ...
    'ta_results', 'dic_results', 'ph_results', ...
    'TA_LIAR', 'TA_ESPER', 'TA_CANB', 'DIC_ESPER', 'DIC_from_LIAR', 'DIC_CANB', 'DIC_from_bottle', ...
    'pH_ESPER', 'pH_CANB', 'outside');
fprintf('\nSaved data/bottle_calibration_check_results.mat\n');

%% ===== LOCAL FUNCTIONS =====
function row = compare_to_bottle(name, est, obs, mask)
% Returns a one-row table: bias, RMSE, R2, slope, intercept of est vs obs,
% restricted to `mask` and finite values.
valid = mask & isfinite(est) & isfinite(obs);
if sum(valid) < 5
    row = table({name}, NaN, NaN, NaN, NaN, NaN, sum(valid), ...
        'VariableNames', {'Algorithm', 'bias', 'RMSE', 'R2', 'slope', 'intercept', 'n'});
    return
end
x = est(valid); y = obs(valid);
resid = y - x;
p = polyfit(x, y, 1);
yfit = polyval(p, x);
ss_res = sum((y - yfit).^2);
ss_tot = sum((y - mean(y)).^2);
R2 = 1 - ss_res / ss_tot;
row = table({name}, mean(resid), sqrt(mean(resid.^2)), R2, p(1), p(2), sum(valid), ...
    'VariableNames', {'Algorithm', 'bias', 'RMSE', 'R2', 'slope', 'intercept', 'n'});
end

function print_comparison_table(results)
for i = 1:height(results)
    fprintf('%-22s %+8.4f %8.4f %8.4f %10.4f %10.4f  (n=%d)\n', ...
        results.Algorithm{i}, results.bias(i), results.RMSE(i), results.R2(i), ...
        results.slope(i), results.intercept(i), results.n(i));
end
end
function plot_ta_dic_comparison(obs, est_list, names, mask, ylabel_str)
nmethods = numel(est_list);
cEst = [0.00 0.45 0.74];   % estimates (left axis)
cRes = [0.85 0.33 0.10];   % residuals (right axis)

% Shared limits across panels
lims = [Inf, -Inf];  rmax = 0;
for k = 1:nmethods
    valid = mask & isfinite(est_list{k}) & isfinite(obs);
    if any(valid)
        lims(1) = min([lims(1); obs(valid); est_list{k}(valid)]);
        lims(2) = max([lims(2); obs(valid); est_list{k}(valid)]);
        rmax = max(rmax, max(abs(est_list{k}(valid) - obs(valid))));
    end
end
rlims = 1.1 * rmax * [-1 1];

for k = 1:nmethods
    ax = subplot(1, nmethods, k); hold on; grid on;
    valid = mask & isfinite(est_list{k}) & isfinite(obs);
    res = est_list{k}(valid) - obs(valid);

    % Left axis: estimate vs bottle
    yyaxis left
    scatter(obs(valid), est_list{k}(valid), 30, cEst, 'filled', 'MarkerFaceAlpha', 0.6);
    plot(lims, lims, 'k--');
    ylim(lims);
    ylabel([names{k}, ' ', ylabel_str]);

    % Right axis: residuals
    yyaxis right
    scatter(obs(valid), res, 20, cRes, 'filled', 'MarkerFaceAlpha', 0.5);
    plot(lims, [0 0], '--', 'Color', cRes);
    ylim(rlims);
    ylabel(['Residual (est. - bottle) ', ylabel_str]);

    ax.YAxis(1).Color = cEst;
    ax.YAxis(2).Color = cRes;
    xlim(lims); axis square;
    xlabel(['Bottle ', ylabel_str]);
    title(sprintf('%s\nbias = %.1f, RMSE = %.1f, n = %d', names{k}, ...
        mean(res), sqrt(mean(res.^2)), numel(res)));
end
end

function DIC = run_co2sys_ta_ph(TA, pH, sal, temp, depth, silicate, phosphate)
% CO2SYSv3, standardized on throughout this script (see ASSUMPTION 4).
% Signature/constants match bottleData.m, specpH_to_insitu.m, and
% ph_algorithm_test.m: (..., NH4=0, H2S=0, pHSCALEIN=1 [Total],
% K1K2CONSTANTS=10 [LDK00], KSO4CONSTANT=1 [D90a], KFCONSTANT=2 [PF87],
% BORON=2 [LKB10]). DIC/TCO2 is still pulled by named-header lookup
% (get_co2sys_col) rather than a hardcoded column index, as a safety net.
n = numel(TA);
DIC = nan(n, 1);
valid = isfinite(TA) & isfinite(pH) & isfinite(sal) & isfinite(temp) & isfinite(depth);
if ~any(valid)
    return
end
if exist('CO2SYSv3', 'file') ~= 2
    warning('CO2SYSv3 not found on path -- DIC left as NaN.');
    return
end
si  = silicate(valid);  if isscalar(si),  si  = si  * ones(sum(valid), 1); end
po4 = phosphate(valid); if isscalar(po4), po4 = po4 * ones(sum(valid), 1); end
try
    [DATA, headers, ~] = CO2SYSv3(TA(valid), pH(valid), 1, 3, ...
        sal(valid), temp(valid), temp(valid), depth(valid), depth(valid), si, po4, ...
        0, 0, 1, 10, 1, 2, 2);
    DATA(DATA == -999) = NaN;   % CO2SYSv3 fill value, see ph_algorithm_test.m
    dic_col = get_co2sys_col(headers, {'TCO2', 'DIC'});
    DIC(valid) = DATA(:, dic_col);
catch ME
    warning('CO2SYSv3 failed: %s', ME.message);
end
end

function col = get_co2sys_col(headers, candidates)
% Finds the column index in a CO2SYS `headers` cell array matching any of
% `candidates` (case-insensitive substring match), instead of a hardcoded
% index -- see ASSUMPTION 4 at the top of this file for why.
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
error(['Could not find any of {%s} in CO2SYS headers. Check `headers` in the ' ...
       'workspace and update get_co2sys_col().'], strjoin(candidates, ', '));
end
