%% compare_esper_s209.m
%
%  For each glider (s209, s210):
%    1. Recalculate BIAS from CTD bottle spec pH vs ESPER_TSO, AND
%       separately vs CANYON-B, using the identical deep-bottle/outlier
%       procedure for each algorithm.
%    2. Reconstruct ESPER pH AND CANYON-B pH from the LocNESS .mat using
%       each algorithm's own new BIAS.
%    3. Save data.ESPER and data.CANB back into the *_LocNESS.mat (appended)
%
%  Figures:
%    Fig A  — ESPER diff (new − saved) for the N_DEEP deepest dives.
%             No CANYON-B analog: there is no previously-saved CANB run in
%             this pipeline to diff against (this is the first time
%             CANYON-B is computed here), so this comparison only applies
%             to ESPER, which does have a prior saved baseline.
%    Fig B  — Profile trio for the top-10 matchup dives: measured pH
%             (old & new) + new ESPER + new CANYON-B, all on the same
%             panel  |  solid=ascent  dashed=descent
%    Fig C  — Bias diagnostic: spec pH vs ESPER at bottle cast depths
%    Fig C2 — Bias diagnostic: calc pH vs CANYON-B at bottle cast depths
%             (exact same procedure as Fig C, separate algorithm)
%    Fig D  — Meas - CANYON-B for the N_DEEP deepest dives (CANYON-B
%             analog of the in-loop "Meas - ESPER" figure below)
%
%  CANYON-B bias correction note: this script derives BIAS_NEW_CANB the
%  same way it derives ESPER's BIAS_NEW -- mean(pH_calc_insitu - raw
%  algorithm pH) over cast bottles below 150 m, with the single furthest-
%  from-median point auto-excluded as an outlier -- applied to CANYONB's
%  raw pH output directly. This does NOT also apply the separate linear
%  scale correction used elsewhere in this repo for CANYON-B
%  (canb.pH + (canb.pH*0.0404 - 0.3168), from ph_algorithm_test.m /
%  bottle_calibration_check.m), since stacking both corrections would
%  break the intended apples-to-apples parallel with how ESPER's bias is
%  derived here. A physically-implausible-value clip (pH outside
%  [7, 8.8] set to NaN) IS applied, matching bottle_calibration_check.m's
%  own sanity check on raw CANYONB output.
%
%  Phase convention in data.ph.phase:
%    -1 = surface / pre-post dive (skip)
%     1 = descent
%     0 = ascent

clear; close all;

%% ── Paths ────────────────────────────────────────────────────────────────
GDRIVE  = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
GH_DATA = '/Users/straylor/Documents/GitHub/LOCNESS/PostProcessingAnalysis/data';

% Bottle cast + underway discrete pH CSVs (same folder as _LocNESS.mat files)
BOTTLE_FILE = fullfile(GDRIVE, 'bottles.mat');
UW_FILE     = fullfile(GDRIVE, '20260816_underway_phcorr.csv');

gliders = struct( ...
    'name',        {'s209',                    's210'}, ...
    'locness',     {fullfile(GDRIVE, '2507020902_LocNESS.mat'), ...
                    fullfile(GDRIVE, '2508021001_LocNESS.mat')}, ...
    'esper_saved', {fullfile(GH_DATA, '2507020902_esper.mat'), ...
                    fullfile(GH_DATA, '2508021001_esper.mat')} );

matchup_file = fullfile(GDRIVE, 'matchups_s210_pre224_vs_s209_top10.mat');

N_DEEP = 8;    % number of deepest dives to use for Fig A

% ESPER_TSO, CO2SYSv3, and CANYONB must be on path. CANYONB (Bittig et al.
% 2018) is not vendored in this repo or the Google Drive folder -- same
% as noted in bottle_calibration_check.m's header -- so check explicitly
% here rather than failing deep inside the glider loop with a less
% helpful "undefined function" error.
if exist('CANYONB', 'file') ~= 2
    error(['CANYONB not found on path -- required for the CANYON-B comparison ' ...
           'added to this script. Add it to the MATLAB path (see ' ...
           'bottle_calibration_check.m''s header for the same dependency).']);
end

%% ════════════════════════════════════════════════════════════════════════
%  STEP 0 — Recalculate BIAS from bottle cast + underway discrete pH
%% ════════════════════════════════════════════════════════════════════════
fprintf('── Bias recalculation ──\n');
% Import the data
CTD = load(BOTTLE_FILE);
CTD = CTD.bottles ;

CTD.Silicate  = double(CTD.Silicate);
CTD.Phosphate = double(CTD.Phosphate);
CTD.sdn       = datenum(CTD.Datetime_UTC);

% Keep only rows with good Spec_pH (flag == 2)
CTD = CTD(CTD.Spec_pH_Flag == 2 & ~isnan(CTD.Spec_pH), :);
fprintf('  Bottle cast: %d rows with good Spec_pH\n', height(CTD));

% ESPER pH at bottle cast T/S/O2/depth
ESP_ctd  = ESPER_TSO(CTD.Latitude, CTD.Longitude, CTD.Depth, ...
                      CTD.CTDSAL, CTD.CTDTEMP_ITS90, CTD.CTDOXY, CTD.sdn);
CTD.ESPER_PH = ESP_ctd.pH;

% CANYON-B pH at bottle cast T/S/O2/pressure (Bittig et al. 2018); same
% call signature/predictor list as bottle_calibration_check.m
canb_ctd = CANYONB(CTD.sdn, CTD.Latitude, CTD.Longitude, CTD.CTDPRES, ...
                    CTD.CTDTEMP_ITS90, CTD.CTDSAL, CTD.CTDOXY, {'AT', 'SiOH4', 'PO4', 'pH'});
CTD.CANB_PH = canb_ctd.pH(:);
CTD.CANB_PH(CTD.CANB_PH > 8.8 | CTD.CANB_PH < 7) = NaN;   % sanity clip, see header note

% Convert spec pH (25°C) to in-situ via CO2SYSv3
trex = CO2SYSv3(CTD.TA, CTD.Spec_pH, 1, 3, CTD.CTDSAL, ...
                25, CTD.CTDTEMP_ITS90, 0, CTD.CTDPRES, ...
                CTD.Silicate, CTD.Phosphate, 0, 0, 1, 10, 1, 2, 2);
trex = standardizeMissing(trex, -999);
CTD.Spec_pH_insitu = trex(:, 21);
CTD.SPEC_ESPER_DIFF = CTD.Spec_pH_insitu - CTD.ESPER_PH;
CTD.CALC_ESPER_DIFF = CTD.pH_calc_insitu - CTD.ESPER_PH;
CTD.SPEC_CANB_DIFF  = CTD.Spec_pH_insitu - CTD.CANB_PH;
CTD.CALC_CANB_DIFF  = CTD.pH_calc_insitu - CTD.CANB_PH;
CTD.source = repmat("cast", height(CTD), 1);

% ── Load underway discrete pH CSV ────────────────────────────────────────
UW = readtable(UW_FILE, 'VariableNamingRule', 'preserve');
UW = UW(~isnan(UW.Spec_pH25C), :);   % rows with discrete spec pH
fprintf('  Underway:    %d rows with Spec_pH25C\n', height(UW));

% Underway: Spec_ph_insituT already converted to in-situ
% Run ESPER at surface (depth ~ 0)
UW.sdn = datenum(datetime(UW.time, 'InputFormat', 'M/d/yyyy HH:mm'));
UW_depth = zeros(height(UW), 1);   % surface
ESP_uw = ESPER_TSO(UW.latitude, UW.longitude, UW_depth, ...
                   UW.salinity, UW.temperature, UW.oxygen_umol_kg, UW.sdn);
UW.ESPER_PH        = ESP_uw.pH;

% CANYON-B at the surface (pressure ~ 0, matching UW_depth), same
% predictor list/offset-free convention as the CTD cast block above
canb_uw = CANYONB(UW.sdn, UW.latitude, UW.longitude, UW_depth, ...
                   UW.temperature, UW.salinity, UW.oxygen_umol_kg, {'AT', 'SiOH4', 'PO4', 'pH'});
UW.CANB_PH = canb_uw.pH(:);
UW.CANB_PH(UW.CANB_PH > 8.8 | UW.CANB_PH < 7) = NaN;

% Adam said to use 'pHext_tot_ph_calc' not Spec pH
UW.pHext_tot_ph_calc  = UW.pHext_tot_ph_calc;
UW.CALC_ESPER_DIFF = UW.pHext_tot_ph_calc - UW.ESPER_PH;
UW.CALC_CANB_DIFF  = UW.pHext_tot_ph_calc - UW.CANB_PH;
UW.Depth           = UW_depth;
UW.source          = repmat("underway", height(UW), 1);

% ── Bias from cast bottles below 150 m only ──────────────────────────────
iBIAS    = CTD.Depth > 150;
CTD_deep = CTD(iBIAS, :);

% Auto-remove outlier: point furthest from the median difference
% (Calc and Spec references get their OWN outlier flag -- the furthest-
% from-median point generally differs between the two, so sharing one
% flag would silently apply the wrong exclusion to one of the panels.)
med_diff       = median(CTD_deep.CALC_ESPER_DIFF, 'omitmissing');
[~, iout]      = max(abs(CTD_deep.CALC_ESPER_DIFF - med_diff));
is_outlier_calc = false(height(CTD_deep), 1);
is_outlier_calc(iout) = true;
fprintf('  Outlier flagged (calc): depth = %.0f m, diff = %+.4f\n', ...
        CTD_deep.Depth(iout), CTD_deep.CALC_ESPER_DIFF(iout));

BIAS_NEW = mean(CTD_deep.CALC_ESPER_DIFF(~is_outlier_calc), 'omitmissing');

% Auto-remove outlier: point furthest from the median difference
med_diff       = median(CTD_deep.SPEC_ESPER_DIFF, 'omitmissing');
[~, iout]      = max(abs(CTD_deep.SPEC_ESPER_DIFF - med_diff));
is_outlier_spec = false(height(CTD_deep), 1);
is_outlier_spec(iout) = true;
fprintf('  Outlier flagged (spec): depth = %.0f m, diff = %+.4f\n', ...
        CTD_deep.Depth(iout), CTD_deep.SPEC_ESPER_DIFF(iout));

BIAS_NEW_SPEC = mean(CTD_deep.SPEC_ESPER_DIFF(~is_outlier_spec), 'omitmissing');
fprintf('  BIAS (cast > 150 m, n=%d, outlier removed) = %+.6f\n', ...
        sum(~is_outlier_calc), BIAS_NEW);

CTD.CALC_ESPER_ADJ_DIFF = CTD.pH_calc_insitu - (CTD.ESPER_PH + BIAS_NEW);

% ── CANYON-B bias: identical procedure, own outlier per reference ────────
% (same Calc/Spec-separate-outlier fix as ESPER above)
med_diff_canb        = median(CTD_deep.CALC_CANB_DIFF, 'omitmissing');
[~, iout_canb]        = max(abs(CTD_deep.CALC_CANB_DIFF - med_diff_canb));
is_outlier_canb_calc  = false(height(CTD_deep), 1);
is_outlier_canb_calc(iout_canb) = true;
fprintf('  CANYON-B outlier flagged (calc): depth = %.0f m, diff = %+.4f\n', ...
        CTD_deep.Depth(iout_canb), CTD_deep.CALC_CANB_DIFF(iout_canb));

BIAS_NEW_CANB = mean(CTD_deep.CALC_CANB_DIFF(~is_outlier_canb_calc), 'omitmissing');
fprintf('  CANYON-B BIAS (cast > 150 m, n=%d, outlier removed) = %+.6f\n', ...
        sum(~is_outlier_canb_calc), BIAS_NEW_CANB);

med_diff_canb        = median(CTD_deep.SPEC_CANB_DIFF, 'omitmissing');
[~, iout_canb]        = max(abs(CTD_deep.SPEC_CANB_DIFF - med_diff_canb));
is_outlier_canb_spec  = false(height(CTD_deep), 1);
is_outlier_canb_spec(iout_canb) = true;
fprintf('  CANYON-B outlier flagged (spec): depth = %.0f m, diff = %+.4f\n', ...
        CTD_deep.Depth(iout_canb), CTD_deep.SPEC_CANB_DIFF(iout_canb));

BIAS_NEW_CANB_SPEC = mean(CTD_deep.SPEC_CANB_DIFF(~is_outlier_canb_spec), 'omitmissing');
fprintf('  CANYON-B BIAS (cast > 150 m, n=%d, outlier removed) = %+.6f\n', ...
        sum(~is_outlier_canb_spec), BIAS_NEW_CANB_SPEC);


CTD.CALC_CANB_ADJ_DIFF = CTD.pH_calc_insitu - (CTD.CANB_PH + BIAS_NEW_CANB);

%% ── Fig C — Bias diagnostic, ESPER (cast bottles only): Calc | Spec ─────
i_shallow = ~iBIAS;

figure('Name', 'Fig C: Bias diagnostic (ESPER)', 'Position', [20 20 1000 520]);

ax_c1 = subplot(1, 2, 1); hold(ax_c1, 'on');
plot_bias_panel(ax_c1, CTD.CALC_ESPER_DIFF, CTD.Depth, i_shallow, CTD_deep, ...
    CTD_deep.CALC_ESPER_DIFF, is_outlier_calc, BIAS_NEW, [0.1 0.3 0.7], ...
    'Calc pH_{insitu} − ESPER pH', sprintf('ESPER BIAS (calc) = %+.5f  (n=%d, depth > 150 m)', ...
    BIAS_NEW, sum(~is_outlier_calc)));

ax_c2 = subplot(1, 2, 2); hold(ax_c2, 'on');
plot_bias_panel(ax_c2, CTD.SPEC_ESPER_DIFF, CTD.Depth, i_shallow, CTD_deep, ...
    CTD_deep.SPEC_ESPER_DIFF, is_outlier_spec, BIAS_NEW_SPEC, [0.1 0.3 0.7], ...
    'Spec pH_{insitu} − ESPER pH', sprintf('ESPER BIAS (spec) = %+.5f  (n=%d, depth > 150 m)', ...
    BIAS_NEW_SPEC, sum(~is_outlier_spec)));

%% ── Fig C2 — Bias diagnostic, CANYON-B (cast bottles only): Calc | Spec ─
figure('Name', 'Fig C2: Bias diagnostic (CANYON-B)', 'Position', [560 20 1000 520]);

ax_c2a = subplot(1, 2, 1); hold(ax_c2a, 'on');
plot_bias_panel(ax_c2a, CTD.CALC_CANB_DIFF, CTD.Depth, i_shallow, CTD_deep, ...
    CTD_deep.CALC_CANB_DIFF, is_outlier_canb_calc, BIAS_NEW_CANB, [0.85 0.33 0.10], ...
    'Calc pH_{insitu} − CANYON-B pH', sprintf('CANYON-B BIAS (calc) = %+.5f  (n=%d, depth > 150 m)', ...
    BIAS_NEW_CANB, sum(~is_outlier_canb_calc)));

ax_c2b = subplot(1, 2, 2); hold(ax_c2b, 'on');
plot_bias_panel(ax_c2b, CTD.SPEC_CANB_DIFF, CTD.Depth, i_shallow, CTD_deep, ...
    CTD_deep.SPEC_CANB_DIFF, is_outlier_canb_spec, BIAS_NEW_CANB_SPEC, [0.85 0.33 0.10], ...
    'Spec pH_{insitu} − CANYON-B pH', sprintf('CANYON-B BIAS (spec) = %+.5f  (n=%d, depth > 150 m)', ...
    BIAS_NEW_CANB_SPEC, sum(~is_outlier_canb_spec)));

%% ── Load matchup dive lists ──────────────────────────────────────────────
m10           = load(matchup_file);
all_dive_s209 = m10.dive_s209(:);
all_dive_s210 = m10.dive_s210(:);

[~, ia209] = unique(all_dive_s209, 'stable');
[~, ia210] = unique(all_dive_s210, 'stable');
matchup_dives = struct( ...
    's209', all_dive_s209(ia209)', ...
    's210', all_dive_s210(ia210)' );

%% ════════════════════════════════════════════════════════════════════════
%  Loop over gliders
%% ════════════════════════════════════════════════════════════════════════
for g = 1:numel(gliders)

    gname  = gliders(g).name;
    dives_matchup = matchup_dives.(gname);

    fprintf('\n══════════════════════════════════\n');
    fprintf(' Processing %s\n', gname);
    fprintf('══════════════════════════════════\n');

    %% ── Load LocNESS data ────────────────────────────────────────────
    fprintf('Loading %s ...\n', gliders(g).locness);
    tmp   = load(gliders(g).locness, 'data');
    data  = tmp.data;
    ndive = length(data.ph.p);
    fprintf('  %d dives\n', ndive);

    %% ── Load saved ESPER (for comparison) ───────────────────────────
    fprintf('Loading saved ESPER: %s ...\n', gliders(g).esper_saved);
    tmp2       = load(gliders(g).esper_saved, 'data');
    data_esper = tmp2.data;
    BIAS_OLD   = data_esper.ESPER.bias;
    fprintf('  ESPER:    Old BIAS = %.6f  |  New BIAS = %.6f\n', BIAS_OLD, BIAS_NEW);
    fprintf('  CANYON-B: New BIAS = %.6f  (no prior saved CANB run to compare against)\n', BIAS_NEW_CANB);

    %% ── Find deepest dives (for Fig A) ──────────────────────────────
    max_dep = zeros(ndive, 1);
    for n = 1:ndive
        d_vec = data.ph.depth{n};
        if ~isempty(d_vec)
            max_dep(n) = max(d_vec(isfinite(d_vec)), [], 'omitmissing');
        end
    end
    [~, deep_sort] = sort(max_dep, 'descend');
    dives_deep = deep_sort(1:N_DEEP)';
    fprintf('  Deepest %d dives: ', N_DEEP); fprintf('%d ', dives_deep); fprintf('\n');

    %% ── Skip ESPER/CANB recomputation if already saved ────────────────
    % Coupled into one skip flag: ESPER and CANYON-B share the same
    % interpolated input vectors built below, so there's no cost to
    % recomputing both together whenever either one is stale.
    % Also require sigma0 to be present: files saved earlier this session
    % (before sigma0 was added back in) won't have it, and should be
    % recomputed once rather than treated as already-current.
    esper_current = isfield(data, 'ESPER') && isfield(data.ESPER, 'ph_corrected') && ...
                     isfield(data.ESPER, 'sigma0') && ...
                     isfield(data.ESPER, 'bias') && data.ESPER.bias == BIAS_NEW;
    canb_current  = isfield(data, 'CANB') && isfield(data.CANB, 'ph_corrected') && ...
                     isfield(data.CANB, 'bias') && data.CANB.bias == BIAS_NEW_CANB;

    if esper_current && canb_current
        fprintf('  data.ESPER and data.CANB already present with current BIAS — skipping recomputation.\n');
        ESPER = data.ESPER;
        CANB  = data.CANB;
        skip_save = true;
    else
        skip_save = false;
    end

    if ~skip_save
    %% ── Interpolate CTD/DOx onto pH time grid ────────────────────────
    fprintf('Interpolating CTD / DOx onto pH time grid...\n');

    % Merge onto any pre-existing data.ESPER rather than replacing it
    % outright -- a plain `ESPER = struct()` here would silently drop any
    % field this script doesn't itself rebuild (e.g. sigma0, which used to
    % live on data.ESPER in some earlier pipeline version and was lost
    % this session when this exact line discarded it on save). Fields
    % listed below (s/t/oxumolkg/depth/ph/ph_corrected/sigma0/bias/
    % bias_old/info) are still fully recomputed/overwritten every run, as
    % before -- this only protects fields nothing here touches.
    if isfield(data, 'ESPER')
        ESPER = data.ESPER;
    else
        ESPER = struct();
    end
    ESPER.s        = cell(ndive, 1);
    ESPER.t        = cell(ndive, 1);
    ESPER.oxumolkg = cell(ndive, 1);
    ESPER.depth    = data.ph.depth;

    for n = 1:ndive
        if isempty(data.ph.Vrse{n}) || isempty(data.ctd.s{n}), continue; end

        [~, iuse] = unique(data.ctd.time{n});
        dox_good  = data.qual.dox.ox{n} == 0;

        if sum(iuse) > 1
            ph_t  = double(data.ph.time{n});
            ctd_t = double(data.ctd.time{n}(iuse));

            ESPER.s{n} = interp1(ctd_t, double(data.ctd.s{n}(iuse)), ph_t, 'linear', 'extrap');
            ESPER.t{n} = interp1(ctd_t, double(data.ctd.t{n}(iuse)), ph_t, 'linear', 'extrap');

            dox_t = double(data.dox.time{n}(dox_good));
            dox_v = double(data.dox.oxumolkg{n}(dox_good));
            [dox_t, iu] = unique(dox_t);
            dox_v = dox_v(iu);
            if numel(dox_t) > 1
                ESPER.oxumolkg{n} = interp1(dox_t, dox_v, ph_t, 'linear', 'extrap');
            else
                ESPER.oxumolkg{n} = NaN(size(ph_t));
            end
        end
    end

    %% ── Vectorised ESPER_TSO ─────────────────────────────────────────
    fprintf('Building ESPER input vectors...\n');
    all_lat = []; all_lon = []; all_sdn = [];
    all_depth = []; all_s = []; all_t = []; all_ox = [];
    profile_idx = zeros(ndive, 2);
    cursor = 0;

    for p = 1:ndive
        if isempty(ESPER.s{p}), continue; end
        n = numel(ESPER.depth{p});
        if n == 0, continue; end

        lat = repmat(data.lat(p, 1), n, 1);
        lon = repmat(data.lon(p, 1), n, 1);
        sdn = repmat(data.time(p, 1) / 86400 + datenum(1970, 1, 1), n, 1);

        all_lat   = [all_lat;   lat];
        all_lon   = [all_lon;   lon];
        all_sdn   = [all_sdn;   sdn];
        all_depth = [all_depth; double(ESPER.depth{p}(:))];
        all_s     = [all_s;     ESPER.s{p}(:)];
        all_t     = [all_t;     ESPER.t{p}(:)];
        all_ox    = [all_ox;    ESPER.oxumolkg{p}(:)];

        profile_idx(p, :) = [cursor + 1, cursor + n];
        cursor = cursor + n;
    end

    all_s  = real(double(all_s));
    all_ox = real(double(all_ox));

    fprintf('Running ESPER_TSO on %d points...\n', cursor);
    ESP_all = ESPER_TSO(all_lat, all_lon, all_depth, all_s, all_t, all_ox, all_sdn);
    fprintf('ESPER_TSO complete.\n');

    % sigma0 (potential density anomaly) at the same points -- same GSW
    % recipe used everywhere else in this repo (pH_pipeline_workingScript.m,
    % read_bottle_csv.m, ph_pipeline5.m): recomputed fresh here from
    % all_depth/all_s/all_t/all_lat rather than carried over from
    % anywhere, so it's not something that can drift out of sync with the
    % S/T this run actually used.
    p_esp_all  = gsw_p_from_z(-all_depth, all_lat);
    SA_esp_all = gsw_SA_from_SP(all_s, p_esp_all, all_lon, all_lat);
    CT_esp_all = gsw_CT_from_t(SA_esp_all, all_t, p_esp_all);
    sigma0_all = gsw_sigma0(SA_esp_all, CT_esp_all);

    ESPER.ph           = cellfun(@(x) NaN(size(x)), data.ph.Vrse, 'UniformOutput', false);
    ESPER.ph_corrected = cellfun(@(x) NaN(size(x)), data.ph.Vrse, 'UniformOutput', false);
    ESPER.sigma0       = cellfun(@(x) NaN(size(x)), data.ph.Vrse, 'UniformOutput', false);
    for p = 1:ndive
        r = profile_idx(p, :);
        if r(1) == 0, continue; end
        idx = r(1):r(2);
        ESPER.ph{p}           = ESP_all.pH(idx);
        ESPER.ph_corrected{p} = ESP_all.pH(idx) + BIAS_NEW;
        ESPER.sigma0{p}       = sigma0_all(idx);
    end

    %% ── Vectorised CANYON-B (reuses ESPER's input vectors) ────────────
    % CANYONB's own argument order is (sdn, lat, lon, pres, temp, sal,
    % doxy, predictors) -- note temp before sal, and pressure rather than
    % depth, unlike ESPER_TSO's (lat, lon, depth, sal, temp, oxy, sdn).
    % Depth is used directly as the pressure proxy, matching the
    % convention already established in bottle_calibration_check.m.
    fprintf('Running CANYONB on %d points...\n', cursor);
    canb_all    = CANYONB(all_sdn, all_lat, all_lon, all_depth, all_t, all_s, all_ox, ...
                          {'AT', 'SiOH4', 'PO4', 'pH'});
    canb_ph_all = canb_all.pH(:);
    canb_ph_all(canb_ph_all > 8.8 | canb_ph_all < 7) = NaN;   % sanity clip, see header note
    fprintf('CANYONB complete.\n');

    % Same merge-safety as ESPER above, for consistency (CANB has no
    % other saved fields yet, but this avoids the same class of bug the
    % moment it does).
    if isfield(data, 'CANB')
        CANB = data.CANB;
    else
        CANB = struct();
    end
    CANB.ph           = cellfun(@(x) NaN(size(x)), data.ph.Vrse, 'UniformOutput', false);
    CANB.ph_corrected = cellfun(@(x) NaN(size(x)), data.ph.Vrse, 'UniformOutput', false);
    for p = 1:ndive
        r = profile_idx(p, :);
        if r(1) == 0, continue; end
        idx = r(1):r(2);
        CANB.ph{p}           = canb_ph_all(idx);
        CANB.ph_corrected{p} = canb_ph_all(idx) + BIAS_NEW_CANB;
    end

    %% ── Save ESPER + CANB structs back into the LocNESS .mat ──────────
    ESPER.bias     = BIAS_NEW;
    ESPER.bias_old = BIAS_OLD;
    ESPER.info     = {"ALGORITHM",    "ESPER_TSO"; ...
                      "BIAS",         "mean(pH_calc_insitu - ESPER_pH) below 150m, bottle cast"; ...
                      "ph_corrected", "ESPER_TSO pH + BIAS"};
    data.ESPER = ESPER;

    CANB.bias = BIAS_NEW_CANB;
    CANB.info = {"ALGORITHM",    "CANYONB"; ...
                "BIAS",         "mean(pH_calc_insitu - CANYONB_pH) below 150m, bottle cast, outlier removed"; ...
                "ph_corrected", "CANYONB pH + BIAS"};
    data.CANB = CANB;

    save(gliders(g).locness, 'data', '-append');
    fprintf('Saved data.ESPER and data.CANB to %s\n', gliders(g).locness);

    end  % if ~skip_save

    %% ────────────────────────────────────────────────────────────────
    %  FIG A — ESPER diff for the N_DEEP deepest dives
    %% ────────────────────────────────────────────────────────────────
    ncols_a = 4;
    nrows_a  = ceil(N_DEEP / ncols_a);

    figure('Name', sprintf('%s — Fig A: ESPER diff (deepest dives)', gname), ...
           'Position', [30 30 1600 400*nrows_a]);

    for ii = 1:N_DEEP
        d   = dives_deep(ii);
        ax  = subplot(nrows_a, ncols_a, ii);
        hold(ax, 'on');

        ph_new   = data.ESPER.ph_corrected{d}(:);
        ph_old   = double(data_esper.ESPER.ph_corrected{d}(:));
        dep      = double(data.ph.depth{d}(:));
        phase    = double(data.ph.phase{d}(:));
        diff_val = ph_new - ph_old;

        for ph_val = [0, 1]
            mask = phase == ph_val & isfinite(diff_val);
            if ~any(mask), continue; end
            % phase 0 = ascent, phase 1 = descent (see header docstring)
            if ph_val == 0, ls = '-';  lbl = 'ascent';
            else,           ls = '--'; lbl = 'descent'; end
            plot(ax, diff_val(mask), dep(mask), ls, 'LineWidth', 1.5, 'DisplayName', lbl);
        end

        xline(ax, 0, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
        set(ax, 'YDir', 'reverse');
        xlabel(ax, '\Delta pH_{ESPER}', 'FontSize', 14);
        ylabel(ax, 'Depth (m)', 'FontSize', 14);
        title(ax, sprintf('%s dive %d  (max %.0f m)', gname, d, max_dep(d)), 'FontSize', 14);
        grid(ax, 'on'); box(ax, 'on');
        if ii == 1, legend(ax, 'Location', 'best', 'FontSize', 14); end
    end

    sgtitle(sprintf('%s — ESPER diff (new BIAS %+.5f) − (old BIAS %+.5f)   |   %d deepest dives', ...
                    gname, BIAS_NEW, BIAS_OLD, N_DEEP), ...
            'FontSize', 18, 'FontWeight', 'bold');

    %% ────────────────────────────────────────────────────────────────
    %  FIG B — Profile trio for top-10 matchup dives
    %% ────────────────────────────────────────────────────────────────
    n_plot  = numel(dives_matchup);
    ncols_b = 4;
    nrows_b = ceil(n_plot / ncols_b);

    figure('Name', sprintf('%s — Fig B: pH profiles (matchup dives)', gname), ...
           'Position', [80 80 1600 400*nrows_b]);

    for ii = 1:n_plot
        d  = dives_matchup(ii);
        ax = subplot(nrows_b, ncols_b, ii);
        hold(ax, 'on');

        dep       = double(data.ph.depth{d}(:));
        phase     = double(data.ph.phase{d}(:));
        ph_new    = double(data.ph.ph{d}(:));
        ph_old    = double(data_esper.ph.ph{d}(:));
        ph_esper  = ESPER.ph_corrected{d}(:);
        ph_canb   = CANB.ph_corrected{d}(:);
        dep_old   = double(data_esper.ph.depth{d}(:));
        phase_old = double(data_esper.ph.phase{d}(:));

        clr_old   = [0.6  0.6  0.6 ];   % grey   — saved measured pH
        clr_new   = [0    0    0   ];   % black  — LocNESS measured pH
        clr_esper = [0.2  0.4  0.8 ];   % blue   — new ESPER
        clr_canb  = [0.85 0.33 0.10];   % orange — new CANYON-B

        for ph_val = [1, 0]   % descent (1) first, ascent (0) last so it's drawn on top
            % phase 0 = ascent (solid), phase 1 = descent (dashed) -- see header docstring
            ls = '--'; if ph_val == 0, ls = '-'; end

            mask = phase_old == ph_val & isfinite(ph_old);
            if any(mask)
                plot(ax, ph_old(mask), dep_old(mask), ls, 'Color', clr_old, ...
                    'LineWidth', 1.4, 'DisplayName', 'pH_{meas} (old)', ...
                    'HandleVisibility', phasevis(ph_val, ii));
            end

            mask = phase == ph_val & isfinite(ph_new);
            if any(mask)
                plot(ax, ph_new(mask), dep(mask), ls, 'Color', clr_new, ...
                    'LineWidth', 1.6, 'DisplayName', 'pH_{meas} (new)', ...
                    'HandleVisibility', phasevis(ph_val, ii));
            end

            mask = phase == ph_val & isfinite(ph_esper);
            if any(mask)
                plot(ax, ph_esper(mask), dep(mask), ls, 'Color', clr_esper, ...
                    'LineWidth', 1.6, 'DisplayName', 'ESPER (new)', ...
                    'HandleVisibility', phasevis(ph_val, ii));
            end

            mask = phase == ph_val & isfinite(ph_canb);
            if any(mask)
                plot(ax, ph_canb(mask), dep(mask), ls, 'Color', clr_canb, ...
                    'LineWidth', 1.6, 'DisplayName', 'CANYON-B (new)', ...
                    'HandleVisibility', phasevis(ph_val, ii));
            end
        end

        set(ax, 'YDir', 'reverse');
        xlabel(ax, 'pH_{total}', 'FontSize', 14);
        ylabel(ax, 'Depth (m)', 'FontSize', 14);
        title(ax, sprintf('%s dive %d', gname, d), 'FontSize', 14);
        grid(ax, 'on'); box(ax, 'on');
        if ii == 1, legend(ax, 'Location', 'best', 'FontSize', 14); end
    end

    sgtitle(sprintf('%s — pH profiles: measured (old/new) + new ESPER + new CANYON-B   solid=ascent  dashed=descent', gname), ...
            'FontSize', 18, 'FontWeight', 'bold');

    fprintf('%s complete.\n', gname);
   %% ────────────────────────────────────────────────────────────────
    %  FIG C — ESPER diff for the N_DEEP deepest dives
    %% ────────────────────────────────────────────────────────────────
    ncols_a = 4;
    nrows_a  = ceil(N_DEEP / ncols_a);

    figure('Name', sprintf('%s — Fig C: Meas - ESPER (deepest dives)', gname), ...
           'Position', [30 30 1600 400*nrows_a]);

    for ii = 1:N_DEEP
        d   = dives_deep(ii);
        ax  = subplot(nrows_a, ncols_a, ii);
        hold(ax, 'on');

        ph_new   = data.ph.ph{d}(:);
        ph_old   = double(data.ESPER.ph_corrected{d}(:));
        dep      = double(data.ph.depth{d}(:));
        phase    = double(data.ph.phase{d}(:));
        diff_val = ph_new - ph_old;

        for ph_val = [0, 1]
            mask = phase == ph_val & isfinite(diff_val);
            if ~any(mask), continue; end
            % phase 0 = ascent, phase 1 = descent (see header docstring)
            if ph_val == 0, ls = '-';  lbl = 'ascent';
            else,           ls = '--'; lbl = 'descent'; end
            plot(ax, diff_val(mask), dep(mask), ls, 'LineWidth', 1.5, 'DisplayName', lbl);
        end

        xline(ax, 0, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
        set(ax, 'YDir', 'reverse');
        xlabel(ax, '\Delta pH_{ESPER}', 'FontSize', 14);
        ylabel(ax, 'Depth (m)', 'FontSize', 14);
        title(ax, sprintf('%s dive %d  (max %.0f m)', gname, d, max_dep(d)), 'FontSize', 14);
        grid(ax, 'on'); box(ax, 'on');
        if ii == 1, legend(ax, 'Location', 'best', 'FontSize', 14); end
    end

    sgtitle(sprintf('%s — Meas - ESPER   |   %d deepest dives', ...
                    gname, N_DEEP), ...
            'FontSize', 18, 'FontWeight', 'bold');

   %% ────────────────────────────────────────────────────────────────
    %  FIG D — Meas - CANYON-B for the N_DEEP deepest dives
    %% ────────────────────────────────────────────────────────────────
    figure('Name', sprintf('%s — Fig D: Meas - CANYON-B (deepest dives)', gname), ...
           'Position', [30 30 1600 400*nrows_a]);

    for ii = 1:N_DEEP
        d   = dives_deep(ii);
        ax  = subplot(nrows_a, ncols_a, ii);
        hold(ax, 'on');

        ph_new   = data.ph.ph{d}(:);
        ph_old   = double(data.CANB.ph_corrected{d}(:));
        dep      = double(data.ph.depth{d}(:));
        phase    = double(data.ph.phase{d}(:));
        diff_val = ph_new - ph_old;

        for ph_val = [0, 1]
            mask = phase == ph_val & isfinite(diff_val);
            if ~any(mask), continue; end
            % phase 0 = ascent, phase 1 = descent (see header docstring)
            if ph_val == 0, ls = '-';  lbl = 'ascent';
            else,           ls = '--'; lbl = 'descent'; end
            plot(ax, diff_val(mask), dep(mask), ls, 'LineWidth', 1.5, 'DisplayName', lbl);
        end

        xline(ax, 0, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
        set(ax, 'YDir', 'reverse');
        xlabel(ax, '\Delta pH_{CANYON-B}', 'FontSize', 14);
        ylabel(ax, 'Depth (m)', 'FontSize', 14);
        title(ax, sprintf('%s dive %d  (max %.0f m)', gname, d, max_dep(d)), 'FontSize', 14);
        grid(ax, 'on'); box(ax, 'on');
        if ii == 1, legend(ax, 'Location', 'best', 'FontSize', 14); end
    end

    sgtitle(sprintf('%s — Meas - CANYON-B   |   %d deepest dives', ...
                    gname, N_DEEP), ...
            'FontSize', 18, 'FontWeight', 'bold');

end  % glider loop

fprintf('\nAll done.\n');

%% ── Helpers ──────────────────────────────────────────────────────────────
function vis = phasevis(ph_val, subplot_ii)
if ph_val == 1 && subplot_ii == 1
    vis = 'on';
else
    vis = 'off';
end
end

function plot_bias_panel(ax, diff_all, depth_all, i_shallow, CTD_deep, diff_deep, ...
                          is_outlier, bias_val, deep_color, xlbl, ttl)
% One bias-diagnostic panel (Calc or Spec vs. an algorithm), shared by
% Fig C (ESPER) and Fig C2 (CANYON-B), each of which now calls this twice
% -- once per reference (Calc, Spec) -- instead of duplicating the plot
% code per figure.
scatter(ax, diff_all(i_shallow), depth_all(i_shallow), 40, ...
        [0.7 0.7 0.7], 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', 'Cast < 150 m');
scatter(ax, diff_deep(~is_outlier), CTD_deep.Depth(~is_outlier), ...
        60, deep_color, 'filled', 'MarkerFaceAlpha', 0.9, 'DisplayName', 'Cast > 150 m (used)');
scatter(ax, diff_deep(is_outlier), CTD_deep.Depth(is_outlier), ...
        80, 'r', 'x', 'LineWidth', 2, 'DisplayName', 'Outlier (excluded)');
xline(ax, bias_val, 'r--', 'LineWidth', 1.5, ...
      'Label', sprintf('BIAS = %+.5f', bias_val), ...
      'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
xline(ax, 0, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
yline(ax, 150, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
set(ax, 'YDir', 'reverse'); grid(ax, 'on');
xlabel(ax, xlbl);
ylabel(ax, 'Depth (m)');
title(ax, ttl, 'FontSize', 16);
legend(ax, 'Location', 'best', 'FontSize', 12);
set(ax, 'FontSize', 16)
end
