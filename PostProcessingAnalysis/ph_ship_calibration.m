%% ph_ship_calibration.m — combined underway + bottle "ship" pH calibration
%
%  Master script chaining underway_ph_calibration_dic_ta.m (Nernst k0
%  recalibration of the underway mFET) with a DIC/TA CO2SYSv3-calculated
%  reference pH for the CTD/bottle casts (ALL depths, not just the 1-7 m
%  comparison bin), to produce one consistent pair of ship-independent pH
%  products -- intended as the input for redoing the ESPER/CANYON-B
%  validation against the deep bottle casts.
%
%  BOTTLE METHOD (per your choice, since there's no raw electrode voltage
%  for the bottle sensor -- only already-converted pH_NBS_measuredElectrode
%  and Spec_pH exist, confirmed against specpH_to_insitu.m and the bottle
%  CSV directly, so the Nernst k0/calc_pHext method used for the underway
%  mFET cannot be applied to bottles as-is): "corrected" bottle pH here
%  means the DIC/TA CO2SYSv3-calculated pH itself -- a chemistry-derived,
%  sensor-independent quantity, not a sensor recalibration. This is the
%  same quantity bottle_ph_calibration_dic_ta.m already validates against
%  measured Spec pH at the surface (its check #2, "pH_calc"), just
%  computed here across every bottle with valid DIC & TA, not only the
%  1-7 m bin that script restricts to for notebook fidelity.
%
%  STRUCTURE:
%    1. run underway_ph_calibration_dic_ta.m -> corrected underway mFET pH
%       (pHext_tot_ph_calc), plus its own k0/k2.
%    2. run bottle_ph_calibration_dic_ta.m -> surface (1-7 m) validation:
%       confirms DIC/TA-calculated pH tracks measured Spec pH (see its own
%       printed RMSE) before trusting the same method at depth, where
%       there's no Spec pH to check against.
%    3. This script's own block: DIC/TA -> pH via CO2SYSv3 for every
%       bottle with valid DIC & TA, at ALL depths -- the actual
%       "corrected"/reference bottle pH for the deep-cast redo.
%    4. Append that bottle pH as a new column, pHext_tot_ph_calc, directly
%       onto 20260605_LOC02_Bottles_Combined_with_lisst(in).csv (matching
%       the name already used for the equivalent underway quantity), in
%       place -- no separate .mat file.
%
%  REQUIREMENTS: underway_ph_calibration_dic_ta.m, bottle_ph_calibration_
%  dic_ta.m, calc_k0_ext.m/calc_pHext.m (functions/), read_bottle_csv.m,
%  CO2SYSv3 on path.
%
%  ASSUMPTION: the deep bottle DIC/TA-calculated pH uses the same CO2SYSv3
%  option choices as bottle_ph_calibration_dic_ta.m's check #2 (zero
%  silicate/phosphate, matching the notebook; TEMPIN=CTDTEMP_ITS90,
%  TEMPOUT=25, comparison uses the TEMPIN-based 'pHin' output) -- see that
%  script's header for why 'pHin' vs. 'pHout' matters here.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
bottle_file = fullfile(GDRIVE_DATA, '20260605_LOC02_Bottles_Combined_with_lisst(in).csv');

%% ── 1. Underway mFET recalibration ──────────────────────────────────────
run underway_ph_calibration_dic_ta.m
close all

underway_time = UW.datetime_utc;
underway_lat  = UW.latitude;
underway_lon  = UW.longitude;
underway_pH   = pHext_tot_ph_calc;   % corrected mFET pH, Total scale
underway_k0   = k0_mean;
underway_k2   = k2;
fprintf('\n=== Underway mFET calibration complete (k0=%.6f, k2=%.6f) ===\n', underway_k0, underway_k2);

%% ── 2. Bottle surface (1-7 m) validation against measured Spec pH ────────
run bottle_ph_calibration_dic_ta.m
close all
fprintf('\n=== Bottle surface (1-7 m) DIC/TA-calculated pH validated above (see RMSE printout) ===\n');

%% ── 3. Bottle DIC/TA -> pH at ALL depths (the "corrected" bottle product) ──
% Same CO2SYSv3 call/options as bottle_ph_calibration_dic_ta.m's check #2
% (DIC type 2, TA type 1, TEMPIN=CTDTEMP_ITS90, TEMPOUT=25, zero
% nutrients), applied to every bottle with valid DIC & TA, not only the
% 1-7 m subset used above for validation.
bottles_all = read_bottle_csv(bottle_file);
d_all = isfinite(bottles_all.DIC) & isfinite(bottles_all.TA);
fprintf('\nBottles with valid DIC & TA (all depths): %d/%d\n', sum(d_all), height(bottles_all));

[DATA_all, headers_all, ~] = CO2SYSv3(bottles_all.DIC(d_all), bottles_all.TA(d_all), 2, 1, ...
    bottles_all.CTDSAL(d_all), bottles_all.CTDTEMP_ITS90(d_all), 25*ones(sum(d_all),1), ...
    bottles_all.Depth(d_all), bottles_all.Depth(d_all), bottles_all.Silicate(d_all), bottles_all.Phosphate(d_all), 0, 0, 1, 10, 1, 2, 2);
DATA_all(DATA_all == -999) = NaN;

bottle_pH_calc = nan(height(bottles_all), 1);
bottle_pH_calc(d_all) = DATA_all(:, get_co2sys_col_local(headers_all, {'pHin', 'pH_in'}));
bottles_all.pH_calc_insitu = bottle_pH_calc;

fprintf('Bottle DIC/TA-calculated pH (pH_calc_insitu) computed for %d/%d bottles, all depths\n', ...
        sum(isfinite(bottle_pH_calc)), height(bottles_all));

%% ── Sanity check: compare against Spec_pH_insitu wherever both exist ────
has_both = isfinite(bottles_all.pH_calc_insitu) & isfinite(bottles_all.Spec_pH_insitu);
if any(has_both)
    resid = bottles_all.pH_calc_insitu(has_both) - bottles_all.Spec_pH_insitu(has_both);
    fprintf('pH_calc_insitu vs. Spec_pH_insitu, ALL depths (n=%d): mean diff=%.4f, std=%.4f, RMSE=%.4f\n', ...
            sum(has_both), mean(resid), std(resid), sqrt(mean(resid.^2)));
    fprintf('(Compare this to bottle_ph_calibration_dic_ta.m''s surface-only RMSE above --\n');
    fprintf(' a much larger all-depth RMSE would suggest the DIC/TA method degrades at\n');
    fprintf(' depth, e.g. from the zero-nutrient assumption becoming less valid, worth\n');
    fprintf(' checking before trusting pH_calc_insitu for the deep-cast ESPER/CANYON-B redo.)\n');
else
    fprintf('No bottles have both pH_calc_insitu and Spec_pH_insitu -- cannot sanity-check at depth.\n');
end

%% ── Figure: (calculated - in situ) pH residual vs depth, colored by cast ──
figure('Position', [60 60 700 800]); hold on
resid_depth = bottles_all.pH_calc_insitu - bottles_all.Spec_pH_insitu;
casts = unique(bottles_all.Cast_number(isfinite(resid_depth)));
cmap = lines(numel(casts));
for ii = 1:numel(casts)
    m = bottles_all.Cast_number == casts(ii) & isfinite(resid_depth);
    plot(resid_depth(m), bottles_all.Depth(m), 'o-', 'Color', cmap(ii,:), ...
         'DisplayName', sprintf('cast %d', casts(ii)))
end
xline(0, 'k:', 'HandleVisibility', 'off')
axis ij; grid on
xlabel('Calculated pH (DIC,TA) - Spec pH (in situ)'); ylabel('Depth [m]')
title('Bottle DIC/TA-calculated pH residual vs. depth, by cast')
legend('Location', 'eastoutside')

%% ── Append pHext_tot_ph_calc to the bottle CSV (in place) ───────────────
% Rather than a separate .mat file: add the all-depth DIC/TA-calculated
% bottle pH directly onto 20260605_LOC02_Bottles_Combined_with_lisst(in).csv
% as a new column named pHext_tot_ph_calc -- matching the name already
% used for the equivalent underway quantity -- so downstream ESPER/
% CANYON-B work only needs to read from the one bottle file.
%
% Appended as plain text (read every original line, add one field to the
% end of each) rather than a readtable/writetable round-trip, to avoid
% reformatting or re-parsing anything else in this already-messy
% 114-column CSV (see read_bottle_csv.m's own docstring on why
% detectImportOptions mis-parses it as-is) -- every other column/row is
% left untouched. If pHext_tot_ph_calc already exists in the file (e.g.
% from a previous run of this script), it is overwritten in place rather
% than appended a second time.

fid = fopen(bottle_file, 'r');
raw_lines = {};
tline = fgetl(fid);
while ischar(tline)
    raw_lines{end+1} = tline; %#ok<AGROW>
    tline = fgetl(fid);
end
fclose(fid);

n_data_lines = numel(raw_lines) - 1;   % line 1 is the header
if n_data_lines ~= height(bottles_all)
    error(['%s has %d data lines but bottles_all has %d rows -- row ' ...
           'alignment can''t be trusted, aborting the in-place column ' ...
           'append.'], bottle_file, n_data_lines, height(bottles_all));
end

header_fields = strsplit(raw_lines{1}, ',');
already_present = any(strcmpi(strrep(header_fields, '"', ''), 'pHext_tot_ph_calc'));

if already_present
    fprintf('\npHext_tot_ph_calc already exists in %s -- overwriting that column in place.\n', bottle_file);
    col_idx = find(strcmpi(strrep(header_fields, '"', ''), 'pHext_tot_ph_calc'), 1);
    for ii = 1:n_data_lines
        % 'CollapseDelimiters', false -- default strsplit drops trailing
        % empty fields (common here: many rows have a blank last column),
        % which under-counts fields vs. the header. fields{col_idx} would
        % then auto-extend the cell array, filling the gap with [] (not a
        % string) and breaking strjoin below. Also pad defensively in
        % case a genuinely malformed line is still short.
        fields = strsplit(raw_lines{ii+1}, ',', 'CollapseDelimiters', false);
        if numel(fields) < col_idx
            fields(end+1:col_idx) = {''};
        end
        fields{col_idx} = format_ph(bottles_all.pH_calc_insitu(ii));
        raw_lines{ii+1} = strjoin(fields, ',');
    end
else
    raw_lines{1} = [raw_lines{1}, ',pHext_tot_ph_calc'];
    for ii = 1:n_data_lines
        raw_lines{ii+1} = [raw_lines{ii+1}, ',', format_ph(bottles_all.pH_calc_insitu(ii))];
    end
end

fid = fopen(bottle_file, 'w');
fprintf(fid, '%s\n', raw_lines{:});
fclose(fid);
fprintf('Wrote pHext_tot_ph_calc (all depths, n=%d finite) into %s\n', ...
        sum(isfinite(bottles_all.pH_calc_insitu)), bottle_file);
fprintf('This column is the input for redoing the ESPER/CANYON-B deep-cast comparison.\n');

%% ── Local functions ───────────────────────────────────────────────────
function s = format_ph(val)
% Blank field for NaN (matching how missing values already look
% elsewhere in this CSV), otherwise a fixed-precision string.
if isnan(val)
    s = '';
else
    s = sprintf('%.6f', val);
end
end

function col = get_co2sys_col_local(headers, candidates)
% Same named-header lookup pattern used throughout this repo -- named
% differently from underway_ph_calibration_dic_ta.m's/bottle_ph_
% calibration_dic_ta.m's own local get_co2sys_col only to make clear, when
% reading this file, that it's this script's own copy (script-local
% functions from a `run`-called script don't leak into the caller anyway,
% so there's no actual naming collision either way).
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
       'workspace and update get_co2sys_col_local().'], strjoin(candidates, ', '));
end
