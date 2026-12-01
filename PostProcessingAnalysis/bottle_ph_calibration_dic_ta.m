%% bottle_ph_calibration_dic_ta.m — MATLAB port of the notebook's CTD-bottle
%  carbonate-system internal-consistency checks
%
%  Reproduces "UW Basic plots.ipynb" (J. Rheuban) cells 18/19/20: for the
%  shallow (1-7 m) CTD bottle casts with a valid Spec pH, run CO2SYSv3 on
%  every pair of MEASURED carbonate parameters to back-calculate the
%  third/fourth, and compare the calculated value against what was
%  actually measured. This is the bottle-side companion to
%  underway_ph_calibration_dic_ta.m (which reproduces the underway mFET
%  recalibration), and the direct MATLAB analog of what bottleData.m
%  attempts with its own `bottles.calculated_pH` (TA+DIC -> pH) block,
%  extended to the other three pairings the notebook also checks.
%
%  Four internal-consistency checks, exactly mirroring the notebook's
%  cell 19 kwargs blocks (kwargs_ph_dic, kwargs_ta_dic, kwargs_ta_ph,
%  kwargs_ta_fco2 -- kwargs_dic_fco2 is defined in the notebook but never
%  actually passed to pyco2.sys(), i.e. dead code, so it is not
%  reproduced here):
%
%    1. TA_calc   <- CO2SYSv3(DIC, Spec_pH,   PAR1TYPE=2, PAR2TYPE=3)
%    2. pH_calc   <- CO2SYSv3(DIC, TA,        PAR1TYPE=2, PAR2TYPE=1)
%    3. DIC_calc1 <- CO2SYSv3(Spec_pH, TA,    PAR1TYPE=3, PAR2TYPE=1)
%    4. DIC_calc2 <- CO2SYSv3(fCO2, TA,       PAR1TYPE=5, PAR2TYPE=1)
%
%  each compared against its own measured counterpart (surf.TA, surf.DIC,
%  surf.Spec_pH_insitu, surf.DIC again for #4).
%
%  IMPORTANT -- this is NOT the same calculation as bottleData.m or
%  read_bottle_csv.m's Spec_pH_insitu, on two specific points:
%    1. Nutrients: the notebook's cell 19 kwargs explicitly set
%       total_silicate=0, total_phosphate=0 for ALL FOUR calls -- this
%       script matches that for fidelity. read_bottle_csv.m's own
%       Spec_pH_insitu (used by compare_surfdeep_pH.m etc.) instead uses
%       each bottle's own measured Silicate/Phosphate. Both are loaded
%       here (see the printed comparison) so you can see the difference
%       nutrients make.
%    2. Column semantics: unlike bottleData.m's DIC/TA->pH call (which
%       grabbed column 21, "pHout" -- pH at TEMPOUT -- when it wanted
%       "pHin", pH at TEMPIN; see chat history), this script always pulls
%       columns by NAME via get_co2sys_col(), so a TEMPIN/TEMPOUT choice
%       can never silently select the wrong quantity. For check #2 above
%       (kwargs_ta_dic), TEMPIN=CTDTEMP_ITS90 (in-situ) and TEMPOUT=25,
%       and the comparison is against 'pHin' (in-situ), matching the
%       notebook's own ph_calc_ta_dic use elsewhere; read_bottle_csv.m's
%       Spec_pH_insitu is a DIFFERENT, also-correct use of 'pHout' (there,
%       TEMPIN=25/TEMPOUT=CTDTEMP_ITS90 by design, so "pH at TEMPOUT" is
%       exactly the in-situ conversion wanted -- not a bug, just a
%       different call shape than check #2 here).
%
%  REQUIREMENTS: read_bottle_csv.m, CO2SYSv3 on path.
%
%  ASSUMPTIONS:
%   1. Surface bin: Depth 1-7 m (matching the surf_min/surf_max convention
%      used throughout the rest of this repo -- ph_pipeline5.m,
%      glider_carbonate_pipeline.m, compare_surfdeep_pH.m,
%      compare_surfdeep_carbonate.m, compare_underway_bottle_pH.m,
%      surface_salinity_convergence.m -- rather than the notebook's own
%      single-sided `CTD_bot.Depth < 5`), with a valid Spec_pH.
%      read_bottle_csv.m already NaNs Spec_pH unless Spec_pH_Flag == 2
%      before this script ever sees it, which the notebook's cell 18 does
%      not explicitly check -- a stricter filter than the notebook, not a
%      looser one, so should only remove questionable points, not add a
%      source of disagreement.
%   2. No depth/pressure term -- matches the notebook's kwargs (no
%      "pressure" key given to any of the four kwargs blocks in cell 19,
%      so PyCO2SYS defaults to 0 dbar for all of them, despite CTDPRES
%      being available).
%   3. fCO2 reference: interpolated from the underway CO2 equilibrator
%      (fCO2_SW_SST_uatm in the merged underway CSV) to each bottle's
%      timestamp via NEAREST-IN-TIME only (matching the notebook's
%      `.interp(time=..., method='nearest')` in cell 18 -- no spatial
%      proximity check, unlike near_track/nearest_ref used elsewhere in
%      this repo), additionally masked to WOCE_QC_FLAG == 2 (an extra QC
%      step beyond the notebook's own, matching this repo's established
%      convention in compare_surfdeep_carbonate.m).
%   4. TA_calc is now LIAR (LIARv2, background-only, [S, O2, T] inputs,
%      [lon,lat,depth] coords) + a fixed bias correction, NOT the
%      original notebook's CO2SYSv3(DIC, Spec_pH) -- LIAR is a
%      background/open-ocean TA estimator with no knowledge of the local
%      NaOH/alkalinity release, so it's expected to compare poorly
%      against bottles drawn from INSIDE the alkalinity patch (their
%      MEASURED TA is genuinely elevated by the release, which LIAR can't
%      see). Matching the exact convention already used in
%      bottle_calibration_check.m (and bottleData.m/underwaySignal.m
%      before it): RHOD_OUTSIDE_PATCH = 0.14, outside = Rhodamine <=
%      RHOD_OUTSIDE_PATCH -- patch bottles are flagged (not silently
%      dropped) so you can see how much of the TA_calc-vs-measured
%      disagreement is patch contamination vs. genuine LIAR error.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');
uw_file     = fullfile(GDRIVE_DATA, '20260816_underway_phcorr.csv');

if exist('CO2SYSv3', 'file') ~= 2
    error('CO2SYSv3 not found on path -- required.');
end

%% ── Load bottles (surface bin, valid Spec pH) ─────────────────────────
surf_min = 1;   surf_max = 7;   % near-surface depth bin [m] -- see ASSUMPTION 1

bottles = read_bottle_csv(bottle_file);   % see ASSUMPTION 1 for its own QC

surf = bottles(bottles.Depth >= surf_min & bottles.Depth <= surf_max & isfinite(bottles.pHext_tot_ph_calc), :);
fprintf('Bottles: %d surface (%d-%d m) rows with valid Spec_pH\n', height(surf), surf_min, surf_max);

% Outside-patch mask -- see ASSUMPTION 4. Same threshold/convention as
% bottle_calibration_check.m: patch bottles have real, LIAR-independent
% TA elevation from the NaOH addition and aren't informative about LIAR's
% skill, so TA_calc-vs-measured is reported both ways below.
RHOD_OUTSIDE_PATCH = 0.14;
outside = surf.Rhodamine <= RHOD_OUTSIDE_PATCH;
fprintf('Outside patch (Rhodamine <= %.2f): %d/%d surface bottles\n', ...
        RHOD_OUTSIDE_PATCH, sum(outside), height(surf));

%% ── Interpolate underway fCO2 onto bottle times (mirrors notebook cell 18) ──
UW = readtable(uw_file, 'VariableNamingRule', 'preserve');
UW.datetime_utc = datetime(UW.datetime_utc, 'InputFormat', 'M/d/yyyy HH:mm', 'TimeZone', 'UTC');
uw_ok = isfinite(UW.fCO2_SW_SST_uatm) & UW.WOCE_QC_FLAG == 2;   % see ASSUMPTION 3
UW_t  = UW.datetime_utc(uw_ok);
UW_fco2 = UW.fCO2_SW_SST_uatm(uw_ok);

surf.fCO2_SW_SST_uatm = nan(height(surf), 1);
for ii = 1:height(surf)
    [~, jj] = min(abs(UW_t - surf.time(ii)));   % nearest-in-time only, see ASSUMPTION 3
    if ~isempty(jj)
        surf.fCO2_SW_SST_uatm(ii) = UW_fco2(jj);
    end
end
fprintf('Underway fCO2 (nearest-in-time) available for %d/%d surface bottles\n', ...
        sum(isfinite(surf.fCO2_SW_SST_uatm)), height(surf));

%% ── TA via LIAR ──────────────────────────────────────────────────────────
if exist('LIAR', 'file') ~= 2
    error('LIAR not found on path -- required (LIARv2, https://github.com/BRCScienceProducts/LIRs).');
end
fprintf('Running LIAR on %d points...\n', height(surf));
coords = [surf.Longitude, surf.Latitude, surf.Depth];
[TA_calc, TA_LIAR_unc_all] = LIAR(coords, [surf.CTDSAL, surf.CTDOXY, surf.CTDTEMP_ITS90], [1, 6, 7]);
fprintf('LIAR complete.\n');

% add in bias
bias_LIAR = 4.3730;
TA_calc = TA_calc + bias_LIAR;
fprintf('Applied BIAS of %f to LIAR\n', bias_LIAR);

%% ── 2. pH_calc <- CO2SYSv3(DIC, TA) (mirrors kwargs_ta_dic) ─────────────
d2 = isfinite(surf.DIC) & isfinite(surf.TA);
[DATA2, headers2, ~] = CO2SYSv3(surf.DIC(d2), surf.TA(d2), 2, 1, ...
    surf.CTDSAL(d2), surf.CTDTEMP_ITS90(d2), 25*ones(sum(d2),1), zeros(sum(d2),1), zeros(sum(d2),1), ...
    0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA2(DATA2 == -999) = NaN;
pH_calc = nan(height(surf), 1);
pH_calc(d2) = DATA2(:, get_co2sys_col(headers2, {'pHin', 'pH_in'}));   % TEMPIN-based -- see header note

%% ── 2b. pH_calc_nut <- CO2SYSv3(DIC, TA) WITH each bottle's real nutrients ──
% Same call as check #2, only swapping zero silicate/phosphate for each
% bottle's own measured Silicate/Phosphate -- isolates the effect of the
% notebook's zero-nutrient assumption on the surface DIC/TA->pH result.
% Comparison-only: pH_calc (zero nutrients) above remains the check used
% for the main internal-consistency stats/figure, to stay faithful to the
% notebook.
[DATA2b, headers2b, ~] = CO2SYSv3(surf.DIC(d2), surf.TA(d2), 2, 1, ...
    surf.CTDSAL(d2), surf.CTDTEMP_ITS90(d2), 25*ones(sum(d2),1), zeros(sum(d2),1), zeros(sum(d2),1), ...
    surf.Silicate(d2), surf.Phosphate(d2), 0, 0, 1, 10, 1, 2, 2);
DATA2b(DATA2b == -999) = NaN;
pH_calc_nut = nan(height(surf), 1);
pH_calc_nut(d2) = DATA2b(:, get_co2sys_col(headers2b, {'pHin', 'pH_in'}));

fprintf('\n%-28s %8s %8s %8s %8s\n', 'Nutrient comparison', 'n', 'mean diff', 'std diff', 'RMSE');
report('pH: zero-nutrient - Spec insitu', pH_calc - surf.Spec_pH_insitu)
report('pH: real-nutrient - Spec insitu', pH_calc_nut - surf.Spec_pH_insitu)

%% ── 3. DIC_calc1 <- CO2SYSv3(Spec_pH, TA) (mirrors kwargs_ta_ph) ────────
d3 = isfinite(surf.Spec_pH) & isfinite(surf.TA);
[DATA3, headers3, ~] = CO2SYSv3(surf.Spec_pH(d3), surf.TA(d3), 3, 1, ...
    surf.CTDSAL(d3), 25*ones(sum(d3),1), surf.CTDTEMP_ITS90(d3), zeros(sum(d3),1), zeros(sum(d3),1), ...
    0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA3(DATA3 == -999) = NaN;
DIC_calc1 = nan(height(surf), 1);
DIC_calc1(d3) = DATA3(:, get_co2sys_col(headers3, {'TCO2', 'DIC'}));

%% ── 4. DIC_calc2 <- CO2SYSv3(fCO2, TA) (mirrors kwargs_ta_fco2) ─────────
d4 = isfinite(surf.fCO2_SW_SST_uatm) & isfinite(surf.TA);
[DATA4, headers4, ~] = CO2SYSv3(surf.fCO2_SW_SST_uatm(d4), surf.TA(d4), 5, 1, ...
    surf.CTDSAL(d4), surf.CTDTEMP_ITS90(d4), 25*ones(sum(d4),1), zeros(sum(d4),1), zeros(sum(d4),1), ...
    0, 0, 0, 0, 1, 10, 1, 2, 2);
DATA4(DATA4 == -999) = NaN;
DIC_calc2 = nan(height(surf), 1);
DIC_calc2(d4) = DATA4(:, get_co2sys_col(headers4, {'TCO2', 'DIC'}));

%% ── Summary stats ─────────────────────────────────────────────────────
% Note: surf.Spec_pH_insitu here is read_bottle_csv.m's own version (real
% bottle nutrients), used as the "measured" reference for check #2. It is
% NOT the same computation as this script's zero-nutrient CO2SYSv3 calls
% above -- see the header note for why that's a real, if usually small,
% difference, not a bug in either.
fprintf('\n%-28s %8s %8s %8s %8s\n', 'Check', 'n', 'mean diff', 'std diff', 'RMSE');
report('TA: LIAR - measured (all)',        TA_calc - surf.TA)
report('TA: LIAR - measured (outside patch)', TA_calc(outside) - surf.TA(outside))
report('TA: LIAR - measured (INSIDE patch)',  TA_calc(~outside) - surf.TA(~outside))
report('pH: calc(DIC,TA) - Spec insitu', pH_calc - surf.Spec_pH_insitu)
report('DIC: calc(pH,TA) - measured',    DIC_calc1 - surf.DIC)
report('DIC: calc(fCO2,TA) - measured',  DIC_calc2 - surf.DIC)

%% ── Plot: measured vs. calculated, 1:1 line each ──────────────────────
figure('Position', [60 60 1100 800]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Bottle carbonate-system internal consistency (surf %d-%d m)', surf_min, surf_max), 'FontSize', 16)

nexttile; hold on
scatter(surf.TA(outside),  TA_calc(outside),  40, 'filled', 'DisplayName', 'outside patch')
scatter(surf.TA(~outside), TA_calc(~outside), 40, 'filled', 'MarkerFaceColor', 'r', 'DisplayName', 'INSIDE patch')
plot_1to1(surf.TA, TA_calc)
xlabel('Measured TA'); ylabel('Calculated TA (LIAR)'); grid on
legend('Location', 'best')

nexttile; hold on
scatter(surf.Spec_pH_insitu, pH_calc, 40, 'filled')
plot_1to1(surf.Spec_pH_insitu, pH_calc)
xlabel('Measured Spec pH (in situ)'); ylabel('Calculated pH (DIC, TA)'); grid on

nexttile; hold on
scatter(surf.DIC, DIC_calc1, 40, 'filled')
plot_1to1(surf.DIC, DIC_calc1)
xlabel('Measured DIC'); ylabel('Calculated DIC (Spec pH, TA)'); grid on

nexttile; hold on
scatter(surf.DIC, DIC_calc2, 40, 'filled')
plot_1to1(surf.DIC, DIC_calc2)
xlabel('Measured DIC'); ylabel('Calculated DIC (fCO_2, TA)'); grid on

%% ── Plot: pH residual (calc - in situ) vs depth, nutrients vs no nutrients ──
figure('Position', [60 60 550 700]); hold on
scatter(pH_calc - surf.Spec_pH_insitu,     surf.Depth, 50, 'filled', 'DisplayName', 'zero nutrients')
scatter(pH_calc_nut - surf.Spec_pH_insitu, surf.Depth, 50, 'filled', 'DisplayName', 'real nutrients')
xline(0, 'k:', 'HandleVisibility', 'off')
axis ij; grid on
xlabel('Calculated pH (DIC,TA) - Spec pH (in situ)'); ylabel('Depth [m]')
title(sprintf('Effect of nutrients on surface (%d-%d m) DIC/TA-calculated pH', surf_min, surf_max))
legend('Location', 'best')

%% ── Local functions ───────────────────────────────────────────────────
function report(label, resid)
    resid = resid(isfinite(resid));
    fprintf('%-28s %8d %8.4f %8.4f %8.4f\n', label, numel(resid), ...
            mean(resid), std(resid), sqrt(mean(resid.^2)));
end

function plot_1to1(x, y)
    x = x(:); y = y(:);   % force columns -- a stray row vector here silently
                          % turns "both"/range/min/max below into row-vector
                          % (non-scalar) results instead of scalars, which is
                          % what produces a non-2-element `lims` for xlim.
    ok = isfinite(x) & isfinite(y);
    if sum(ok) < 2
        % Not enough points for a meaningful range -- skip the 1:1 line/
        % axis-limit setting rather than error on a degenerate (zero-
        % width) limit.
        return
    end
    both = [x(ok); y(ok)];
    span = max(both) - min(both);   % scalar by construction now
    if span == 0
        pad = max(abs(both(1)) * 0.05, 0.01);   % all values identical -- pad by a fixed margin
    else
        pad = span * 0.05;
    end
    lims = [min(both) - pad, max(both) + pad];
    if numel(lims) ~= 2 || ~all(isfinite(lims)) || lims(1) >= lims(2)
        return   % last-resort guard -- skip rather than error on anything unexpected
    end
    plot(lims, lims, 'k--', 'HandleVisibility', 'off')
    xlim(lims); ylim(lims); axis square
end

function col = get_co2sys_col(headers, candidates)
% Same named-header lookup pattern used throughout this repo (see
% bottle_calibration_check.m / underway_ph_calibration_dic_ta.m) -- always
% resolve columns by name, never by hardcoded position (see header note
% on bottleData.m's column-21 issue).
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
