%% ph_pipeline5.m  —  pH correction pipeline
%
%  Streamlined from ph_pipeline4.m:
%    - Salinity-normalised option removed
%    - TCOR scalar correction removed; every path corrects via k0 + phcalc
%    - Two top-level toggles:
%
%  correction_space: 'delta_ph'  or  'delta_{k0}'
%    'delta_ph'  Fit drift to ΔpH = pH_meas − pH_ESPER.
%                Back-calculate k0 at each profile from the drift-corrected
%                reference pH, then recompute full profiles via phcalc.
%    'delta_{k0}'  Compute k0_insitu from Vrse/T/S/P and ESPER pH reference;
%                fit drift to Δk0 = k0_lab − k0_insitu;
%                apply correction directly in k0 space via phcalc.
%
%  fit_method: 'changepoint'  or  'mean'
%    'changepoint'  BIC-sage piecewise linear (ischange, Signal Proc. Toolbox)
%    'mean'         Single constant offset (mean of the signal, zero drift --
%                   replaces the old single-linear-segment/polyfit option)
%
%  ref_mode: 'depth'  or  'isopycnal'
%
%  BGC-Argo protocol: Johnson et al. 2023
%  https://archimer.ifremer.fr/doc/00866/97828/106985.pdf

%% Load data
% Everything reads/writes the Google Drive copy of LOCNESS/data, not the
% GitHub repo's local PostProcessingAnalysis/data/ — the two folders have
% near-identical contents/structure and drift out of sync silently
% (compare_esper_s209.m already appends data.ESPER to the GDrive copy).
% One canonical location avoids stale-file surprises.
GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';


%mission = '2507020902';   % '2507020902' (s209, sn209) | '2508021001' (s210, sn210)


switch mission
    case '2507020902', sn_expected = 209;
    case '2508021001', sn_expected = 210;
    otherwise, error('Unknown mission ''%s''', mission);
end
data_file = fullfile(GDRIVE_DATA, sprintf('%s_LocNESS.mat', mission));
load(data_file);

if data.sn ~= sn_expected
    error(['Mission/file mismatch: mission ''%s'' expects data.sn == %d, ' ...
           'but %s has data.sn == %d.'], mission, sn_expected, data_file, data.sn);
end

set(groot, ...
    'defaultAxesFontSize',        20, ...
    'DefaultLineLineWidth',       2.5, ...
    'defaultTextFontSize',        20, ...
    'defaultTextFontSizeMode',    'manual', ...
    'defaultLegendFontSize',      18, ...
    'defaultLegendFontSizeMode',  'manual')

%% ── Derive T/S/sigma0 on pH grid ─────────────────────────────────────────
% _LocNESS.mat ships without data.ph.{s,t,sigma0} or data.ESPER.sigma0 —
% recompute here so the pipeline is self-contained. (These previously only
% existed transiently in whatever workspace had run pH_pipeline_workingScript.m
% and were never saved back to disk, so most _LocNESS.mat files never got them.)
if ~isfield(data.ph, 'sigma0')
    n_enrich    = numel(data.ph.ph);
    n_fallback  = 0;
    for ii = 1:n_enrich
        lat_ii = mean(data.lat(ii,:), 'omitmissing');
        lon_ii = mean(data.lon(ii,:), 'omitmissing');

        shp_ph = size(data.ph.depth{ii});
        dep_ph = data.ph.depth{ii}(:);

        if isequal(size(data.ESPER.s{ii}), shp_ph)
            % ESPER is already reported on the pH depth grid — use directly.
            data.ph.s{ii} = data.ESPER.s{ii};
            data.ph.t{ii} = data.ESPER.t{ii};
        else
            % Grids don't match for this profile — interpolate CTD onto the
            % pH depth grid instead of assuming ESPER shares it. Reshape back
            % to data.ph.depth{ii}'s orientation so it matches data.ph.p{ii}
            % (mismatched row/column vectors would silently broadcast into a
            % matrix in gsw_SA_from_SP instead of erroring).
            n_fallback = n_fallback + 1;
            dep_ctd = data.ctd.depth{ii}(:);
            s_ctd   = data.ctd.s{ii}(:);
            t_ctd   = data.ctd.t{ii}(:);
            valid   = isfinite(dep_ctd) & isfinite(s_ctd) & isfinite(t_ctd);
            [dep_ctd_u, iu] = unique(dep_ctd(valid));
            s_ctd_v = s_ctd(valid);  s_ctd_u = s_ctd_v(iu);
            t_ctd_v = t_ctd(valid);  t_ctd_u = t_ctd_v(iu);

            if numel(dep_ctd_u) >= 2
                s_interp = interp1(dep_ctd_u, s_ctd_u, dep_ph, 'linear', NaN);
                t_interp = interp1(dep_ctd_u, t_ctd_u, dep_ph, 'linear', NaN);
            else
                s_interp = nan(size(dep_ph));
                t_interp = nan(size(dep_ph));
            end
            data.ph.s{ii} = reshape(s_interp, shp_ph);
            data.ph.t{ii} = reshape(t_interp, shp_ph);
        end

        SA_ph = gsw_SA_from_SP(data.ph.s{ii}, data.ph.p{ii}, lon_ii, lat_ii);
        CT_ph = gsw_CT_from_t(SA_ph, data.ph.t{ii}, data.ph.p{ii});
        data.ph.SA{ii}     = SA_ph;
        data.ph.CT{ii}     = CT_ph;
        data.ph.sigma0{ii} = gsw_sigma0(SA_ph, CT_ph);

        dep_esp = data.ESPER.depth{ii};
        p_esp   = gsw_p_from_z(-dep_esp, lat_ii);

        SA_esp = gsw_SA_from_SP(data.ESPER.s{ii}, p_esp, lon_ii, lat_ii);
        CT_esp = gsw_CT_from_t(SA_esp, data.ESPER.t{ii}, p_esp);
        data.ESPER.SA{ii}     = SA_esp;
        data.ESPER.CT{ii}     = CT_esp;
        data.ESPER.sigma0{ii} = gsw_sigma0(SA_esp, CT_esp);
    end
    fprintf('Derived T/S/sigma0 on pH grid for %d profiles (%d via CTD interpolation fallback)\n', ...
            n_enrich, n_fallback);
end

ndive = numel(data.dox.oxumolkg);

%% QC — O2
for ii = 1:ndive
    d = data.qual.dox.ox{ii} == 8;
    data.dox.oxumolkg{ii}(d) = NaN;
end
ndive = numel(data.ph.ph);

%% QC — pH (time window + range)
% Exclude a brief start-up transient, and NaN everything after dive 224
% where the pH sensor drifted bad (s210 / 2508021001 only). No equivalent
% fault window for s209.
if strcmp(mission, '2508021001')
for ii = 1:ndive
    d = data.time(ii,1) < 1754934764;
    data.ph.ph{ii}(d) = NaN;
    data.ph.Vrse{ii}(d) = NaN;
    data.ESPER.ph_corrected{ii}(d) = NaN;
end
for ii = 225:ndive
    data.ph.ph{ii}(:)              = NaN;
    data.ph.Vrse{ii}(:)              = NaN;
    data.ESPER.ph_corrected{ii}(:) = NaN;
end
end
%% ── User-facing toggles ──────────────────────────────────────────────────
ref_mode         = 'isopycnal';   % 'depth' | 'isopycnal'
correction_space = 'delta_{k0}';    % 'delta_ph' | 'delta_{k0}'
fit_method       = 'mean'; % 'changepoint' | 'mean'

errorLim_ph = 0.004;    % noise floor [pH units] — BIC-sage, delta_ph
errorLim_k0 = 0.001;    % noise floor [V]         — BIC-sage, delta_{k0}

%% ── Depth-bin extraction ─────────────────────────────────────────────────
if strcmp(mission,'2507020902')
    ref_depth    = 275;   % reference depth for extraction and plots [m]
elseif strcmp(mission,'2508021001')
    ref_depth    = 180;   % reference depth for extraction and plots [m]
end

dz           = 10;    % bin half-width [m]
depth_levels = ref_depth;
ndepths      = 1;

pH_depth     = nan(ndive, ndepths);
ESPER_depth  = nan(ndive, ndepths);
s_depth      = nan(ndive, ndepths);
t_depth      = nan(ndive, ndepths);
s_esp_depth  = nan(ndive, ndepths);
t_esp_depth  = nan(ndive, ndepths);
VRS_depth    = nan(ndive, ndepths);   % raw voltage on pH grid
T_depth_ph   = nan(ndive, ndepths);   % T on pH grid (ESPER-interpolated)
S_depth_ph   = nan(ndive, ndepths);   % S on pH grid (ESPER-interpolated)
P_depth_ph   = nan(ndive, ndepths);   % pressure on pH grid

for prof = 1:ndive
    for id = 1:ndepths
        z = depth_levels(id);
        iuse_ph  = data.ph.depth{prof}   >= z & data.ph.depth{prof}   <= z+dz & data.ph.phase{prof}  == 0;
        iuse_ctd = data.ctd.depth{prof}  >= z & data.ctd.depth{prof}  <= z+dz & data.ctd.phase{prof} == 0;
        iuse_esp = data.ESPER.depth{prof} >= z & data.ESPER.depth{prof} <= z+dz & data.ph.phase{prof}  == 0;

        pH_depth(prof,id)    = mean(data.ph.ph{prof}(iuse_ph),             'omitmissing');
        ESPER_depth(prof,id) = mean(data.ESPER.ph_corrected{prof}(iuse_ph), 'omitmissing');
        VRS_depth(prof,id)   = mean(data.ph.Vrse{prof}(iuse_ph),           'omitmissing');
        T_depth_ph(prof,id)  = mean(data.ph.t{prof}(iuse_ph),              'omitmissing');
        S_depth_ph(prof,id)  = mean(data.ph.s{prof}(iuse_ph),              'omitmissing');
        P_depth_ph(prof,id)  = mean(data.ph.p{prof}(iuse_ph),              'omitmissing');
        s_depth(prof,id)     = mean(data.ctd.s{prof}(iuse_ctd),            'omitmissing');
        t_depth(prof,id)     = mean(data.ctd.t{prof}(iuse_ctd),            'omitmissing');
        s_esp_depth(prof,id) = mean(data.ESPER.s{prof}(iuse_esp),          'omitmissing');
        t_esp_depth(prof,id) = mean(data.ESPER.t{prof}(iuse_esp),          'omitmissing');
    end
end

%% ── Isopycnal-bin extraction ─────────────────────────────────────────────
sigma_window = 0.01;   % kg/m³ half-width

ref_sigma = nan(1, ndepths);
for d = 1:ndepths
    sigma_at_depth = nan(1, ndive);
    for prof = 1:ndive
        iuse = data.ph.depth{prof} >= depth_levels(d) & ...
               data.ph.depth{prof} <= depth_levels(d) + 1 & ...
               data.ph.phase{prof} == 0;
        if any(iuse)
            sigma_at_depth(prof) = mean(data.ph.sigma0{prof}(iuse), 'omitmissing');
        end
    end
    ref_sigma(d) = median(sigma_at_depth, 'omitmissing');
end
fprintf('Reference sigmas: '); fprintf('%.4f  ', ref_sigma); fprintf('\n');

pH_iso      = cell(ndepths, 1);
VRS_iso     = cell(ndepths, 1);
ESPER_iso   = cell(ndepths, 1);
s_iso       = cell(ndepths, 1);
s_ESPER_iso = cell(ndepths, 1);
t_iso       = cell(ndepths, 1);
t_ESPER_iso = cell(ndepths, 1);
t_iso_ph    = cell(ndepths, 1);
s_iso_ph    = cell(ndepths, 1);
p_iso_ph    = cell(ndepths, 1);

for d = 1:ndepths
    pH_iso{d}      = nan(1, ndive);
    VRS_iso{d}     = nan(1, ndive);
    ESPER_iso{d}   = nan(1, ndive);
    s_iso{d}       = nan(1, ndive);
    s_ESPER_iso{d} = nan(1, ndive);
    t_iso{d}       = nan(1, ndive);
    t_ESPER_iso{d} = nan(1, ndive);
    t_iso_ph{d}    = nan(1, ndive);
    s_iso_ph{d}    = nan(1, ndive);
    p_iso_ph{d}    = nan(1, ndive);

    for prof = 1:ndive
        % pH sensor — bin by sigma0, ascents only
        iuse = abs(data.ph.sigma0{prof} - ref_sigma(d)) < sigma_window;
        if any(iuse)
            ph_sub  = data.ph.ph{prof}(iuse);
            vrs_sub = data.ph.Vrse{prof}(iuse);
            t_sub   = data.ph.t{prof}(iuse);
            s_sub   = data.ph.s{prof}(iuse);
            p_sub   = data.ph.p{prof}(iuse);
            phases  = data.ph.phase{prof}(iuse);
            asc     = phases == 0;
            pH_iso{d}(prof)   = mean(ph_sub(asc),  'omitmissing');
            VRS_iso{d}(prof)  = mean(vrs_sub(asc), 'omitmissing');
            t_iso_ph{d}(prof) = mean(t_sub(asc),   'omitmissing');
            s_iso_ph{d}(prof) = mean(s_sub(asc),   'omitmissing');
            p_iso_ph{d}(prof) = mean(p_sub(asc),   'omitmissing');
        end

        % ESPER — bin by sigma0
        iuse = abs(data.ESPER.sigma0{prof} - ref_sigma(d)) < sigma_window;
        if any(iuse)
            ESPER_iso{d}(prof)   = mean(data.ESPER.ph_corrected{prof}(iuse), 'omitmissing');
            s_ESPER_iso{d}(prof) = mean(data.ESPER.s{prof}(iuse),           'omitmissing');
            t_ESPER_iso{d}(prof) = mean(data.ESPER.t{prof}(iuse),           'omitmissing');
        end

        % CTD — bin by data.ctd.sigma
        iuse = abs(data.ctd.sigma{prof} - ref_sigma(d)) < sigma_window;
        if any(iuse)
            temp   = data.ctd.t{prof}(iuse);
            sal    = data.ctd.s{prof}(iuse);
            phases = data.ctd.phase{prof}(iuse);
            s_iso{d}(prof) = mean(sal(phases == 0),  'omitmissing');
            t_iso{d}(prof) = mean(temp(phases == 0), 'omitmissing');
        end
    end
end

%% ── Exploratory figures ─────────────────────────────────────────────────
figure('Position', [67 44 1149 822])
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Reference: %.0f m depth  |  \\sigma = %.4f', ref_depth, ref_sigma(1)), ...
     'fontsize', 22)
xlabel(tl, 'profile', 'fontsize', 19)

ax1 = nexttile; hold(ax1,'on')
scatter(1:ndive, pH_depth(:,1),    'o', 'MarkerEdgeColor', [0 0.4470 0.7410], 'LineWidth', 1.5)
scatter(1:ndive, ESPER_depth(:,1), 'o', 'MarkerEdgeColor', [1 0 0],           'LineWidth', 1.5)
ylabel('pH'); xlim([0 ndive]); grid on
title(sprintf('pH at %.0f m', ref_depth))
legend('pH_{meas}', 'pH_{ESPER}', 'Location', 'best')

ax2 = nexttile;
scatter(1:ndive, pH_depth(:,1) - ESPER_depth(:,1), 'o', ...
        'MarkerEdgeColor', [0.4706 0.8118 0.0235], 'LineWidth', 1.5)
yline(0, 'k:')
ylabel('\DeltapH'); xlim([0 ndive]); grid on
title(sprintf('\\DeltapH at %.0f m', ref_depth))

ax3 = nexttile; hold(ax3,'on')
scatter(1:ndive, pH_iso{1},    'o', 'MarkerEdgeColor', [0 0.4470 0.7410], 'LineWidth', 1.5)
scatter(1:ndive, ESPER_iso{1}, 'o', 'MarkerEdgeColor', [1 0 0],           'LineWidth', 1.5)
ylabel('pH'); xlim([0 ndive]); grid on
title(sprintf('pH at \\sigma = %.4f', ref_sigma(1)))
legend('pH_{meas}', 'pH_{ESPER}', 'Location', 'best')

ax4 = nexttile;
scatter(1:ndive, pH_iso{1} - ESPER_iso{1}, 'o', ...
        'MarkerEdgeColor', [0.4706 0.8118 0.0235], 'LineWidth', 1.5)
yline(0, 'k:')
ylabel('\DeltapH'); xlim([0 ndive]); grid on
title(sprintf('\\DeltapH at \\sigma = %.4f', ref_sigma(1)))

% Link axes
linkaxes([ax1 ax3], 'xy');   % left column
linkaxes([ax2 ax4], 'xy');   % right column
save_pipeline_fig(gcf, 'ref_depth_vs_isopycnal', mission)

%% ── Load calibration ────────────────────────────────────────────────────
calfile = fullfile(GDRIVE_DATA, 'ph_cal_locness_corrected.csv');
opts = delimitedTextImportOptions('NumVariables', 11);
opts.DataLines     = [2, Inf];
opts.Delimiter     = ',';
opts.VariableNames = {'Mission','FETSN','k0','k2','fp_k0','fp_k1','fp_k2','fp_k3','fp_k4','fp_k5','fp_k6'};
opts.VariableTypes = {'string','string','double','double','double','double','double','double','double','double','double'};
opts.ExtraColumnsRule = 'ignore';
opts.EmptyLineRule    = 'read';
opts = setvaropts(opts, 'FETSN', 'WhitespaceRule', 'preserve');
opts = setvaropts(opts, 'FETSN', 'EmptyFieldRule',  'auto');
ph_cal   = readtable(calfile, opts);
missions = ph_cal{:, 1};
imission = find(strcmp(missions, mission));

k0_lab = ph_cal{imission, 3};   % reference k0 from lab calibration [V]
k2     = ph_cal{imission, 4};
Pcoefs = ph_cal{imission, 6:11}';

data.cal.ph = true;

%% ── Reference selection ─────────────────────────────────────────────────
% Produces per-profile scalars at the deepest reference level:
%   ph_meas_ref   — measured pH
%   ph_esper_ref  — ESPER reference pH
%   VRS_ref       — raw voltage (for k0frompH)
%   T_ref_k0      — temperature on pH grid
%   S_ref_k0      — salinity on pH grid
%   P_ref_k0      — pressure on pH grid

n_prof = numel(data.ph.ph);
cyc    = (1:n_prof)';

ref_depth_min = depth_levels(ndepths);
ref_depth_max = depth_levels(ndepths) + dz;

switch ref_mode
    case 'depth'
        ph_meas_ref  = pH_depth(:, ndepths);
        ph_esper_ref = ESPER_depth(:, ndepths);
        VRS_ref      = VRS_depth(:, ndepths);
        T_ref_k0     = T_depth_ph(:, ndepths);
        S_ref_k0     = S_depth_ph(:, ndepths);
        P_ref_k0     = P_depth_ph(:, ndepths);
        ref_str = sprintf('%d\x2013%d m (depth)', ref_depth_min, ref_depth_max);

    case 'isopycnal'
        ph_meas_ref  = pH_iso{ndepths}(:);
        ph_esper_ref = ESPER_iso{ndepths}(:);
        VRS_ref      = VRS_iso{ndepths}(:);
        T_ref_k0     = t_iso_ph{ndepths}(:);
        S_ref_k0     = s_iso_ph{ndepths}(:);
        P_ref_k0     = p_iso_ph{ndepths}(:);
        ref_str = sprintf('\\sigma=%.4f (isopycnal)', ref_sigma(ndepths));

    otherwise
        error('ref_mode must be ''depth'' or ''isopycnal''');
end

ref_str = strtrim(ref_str);
fprintf('Reference: %s\n', ref_str);

%% ── k0 implied by ESPER reference pH ────────────────────────────────────
% Back-calculate k0 from Vrse/P/T/S at the reference surface using ESPER pH
% as "truth". Used both as the delta_{k0} drift signal and in the k0
% diagnostic plot further down.
k0_from_esper = nan(n_prof, 1);
for ii = 1:n_prof
    if any(isnan([VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), S_ref_k0(ii), ph_esper_ref(ii)]))
        continue
    end
    k0_from_esper(ii) = k0frompH(VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), ...
                                  S_ref_k0(ii), ph_esper_ref(ii), k2, Pcoefs);
end

%% ── Compute signal to fit ────────────────────────────────────────────────
%
%  delta_ph : signal = pH_meas − pH_ESPER  [pH units]
%
%  delta_{k0} : k0_insitu(i) computed from Vrse, P, T, S at reference surface
%             using ESPER pH as the "truth" to back-calculate k0.
%             signal = k0_lab − k0_insitu  [V]

switch correction_space

    case 'delta_ph'
        signal      = ph_meas_ref - ph_esper_ref;
        signal_lbl  = '\DeltapH (meas - ESPER)';
        signal_unit = 'pH';
        elim        = errorLim_ph;

    case 'delta_{k0}'
        k0_insitu = k0_from_esper;
        fprintf('k0_insitu computed for %d / %d profiles\n', ...
                sum(isfinite(k0_insitu)), n_prof);

        signal      = k0_lab - k0_insitu;
        signal_lbl  = '\Deltak_0 (lab - in situ)';
        signal_unit = 'V';
        elim        = errorLim_k0;

    otherwise
        error('correction_space must be ''delta_ph'' or ''delta_{k0}''');
end

has_data     = ~isnan(signal);
has_data_idx = find(has_data);
signal_use   = signal(has_data);
n_v          = numel(signal_use);
NN           = (1:n_v)';

fprintf('Profiles with valid reference obs: %d / %d\n', sum(has_data), n_prof);

%% ── Fit drift ────────────────────────────────────────────────────────────
switch fit_method

    % ── Single constant offset (mean, zero drift) ────────────────────────
    case 'mean'
        k0_mean_val = mean(signal_use, 'omitmissing');
        linfit   = k0_mean_val * ones(n_prof, 1);
        best_k   = 0;
        cp_local = [];
        BIC_val  = nan;
        fprintf('[mean]  mean = %.6f %s  (n=%d, zero drift)\n', ...
                k0_mean_val, signal_unit, n_v);

    % ── BIC-sage piecewise linear ─────────────────────────────────────────
    case 'changepoint'
        if ~exist('ischange', 'file')
            error('ischange not found — requires Signal Processing Toolbox R2017a+');
        end

        sig_sage = signal_use;
        xnan = isnan(sig_sage);
        if any(xnan)
            sig_sage(xnan) = interp1(NN(~xnan), sig_sage(~xnan), ...
                                     NN(xnan), 'linear', 'extrap');
            fprintf('[BIC-sage]  interpolated %d NaN(s) for ischange\n', sum(xnan));
        end

        max_cp = max(1, min(round(n_v/4 - 1), 10));
        % k=0 baseline
        p0     = polyfit(NN, sig_sage, 1);
        resid0 = sig_sage - polyval(p0, NN);
        BIC0   = log(sum(resid0.^2)/n_v + elim^2) + 4 * log(n_v) / n_v;

        BIC_val  = nan(1, max_cp);
        best_BIC = inf;
        best_k   = 0;
        cp_local = [];
        cp_local_all = cell(1, max_cp);

        for k = 1:max_cp
            [TF, S1, S2] = ischange(sig_sage, 'linear', 'MaxNumChanges', k);
            if sum(TF) == 0, continue, end
            segline  = S1 .* NN + S2;
            R        = sum((sig_sage - segline).^2);
            n_found  = sum(TF);
            K        = (n_found + 1) * 2 + 2;
            BIC_val(k) = log(R/n_v + elim^2) + K * log(n_v) / n_v;
            cp_local_all{k} = find(TF)';
            if BIC_val(k) < best_BIC
                best_BIC = BIC_val(k);
                best_k   = n_found;
                cp_local = cp_local_all{k};
            end
        end

        if BIC0 < best_BIC
            best_k   = 0;
            cp_local = [];
        end

        fprintf('[BIC-sage]  optimal changepoints: %d  (BIC=%.4f)\n', ...
                best_k, min([BIC0, BIC_val], [], 'omitmissing'));

        % Build piecewise linear fit over full cyc vector
        seg_bl = [1; cp_local(:); n_v];
        linfit = nan(n_prof, 1);
        for s = 1:numel(seg_bl)-1
            loc  = seg_bl(s):seg_bl(s+1);        % indices into signal_use
            full = has_data_idx(seg_bl(s)):has_data_idx(seg_bl(s+1));  % into cyc
            p_s       = polyfit(cyc(has_data_idx(loc)), signal_use(loc), 1);
            linfit(full) = polyval(p_s, cyc(full));
        end
        % Hold constant outside the observed range
        f1 = has_data_idx(1);   fl = has_data_idx(end);
        if f1 > 1,      linfit(1:f1-1)   = linfit(f1);  end
        if fl < n_prof, linfit(fl+1:end) = linfit(fl);  end

    otherwise
        error('fit_method must be ''changepoint'' or ''mean''');
end

cp_idx = has_data_idx(cp_local);
cp_cyc = cyc(cp_idx);

%% ── Segment parameters (node, offset, drift) ─────────────────────────────
% For each piecewise linear segment: fit a line, record the node (first
% profile index), the offset (linfit value at that node), and the slope.
% Drift is fit against decimal years elapsed since the first profile.

% Time axis: Unix seconds → years since first profile
t_years = (data.time(1:n_prof, 1) - data.time(1, 1)) / (365.25 * 86400);

seg_starts = [1; cp_idx(:)];      % first node is always profile 1
n_segs_fit = numel(seg_starts);
seg_ends   = [cp_idx(:); n_prof];

seg_params = struct('node',   num2cell(nan(n_segs_fit, 1)), ...
                    'offset', num2cell(nan(n_segs_fit, 1)), ...
                    'drift',  num2cell(nan(n_segs_fit, 1)));

for s = 1:n_segs_fit
    si   = seg_starts(s);
    ei   = seg_ends(s);
    use  = si:ei;
    use  = use(has_data(use));   % only profiles with valid signal
    if numel(use) < 2
        seg_params(s).node   = si;
        seg_params(s).offset = linfit(si);
        seg_params(s).drift  = 0;
    else
        p_s = polyfit(t_years(use), signal(use), 1);
        seg_params(s).node   = si;
        seg_params(s).offset = polyval(p_s, t_years(si));   % linfit at node
        seg_params(s).drift  = p_s(1);                      % slope [signal_unit/yr]
    end
end

fprintf('\nCorrection matrix:\n');
fprintf('  %8s  %+14s  %+20s\n', 'node(i)', ...
        sprintf('offset (%s)', signal_unit), ...
        sprintf('drift (%s/yr)', signal_unit));
for s = 1:n_segs_fit
    fprintf('  %8d  %+14.6f  %+20.6f\n', ...
            seg_params(s).node, seg_params(s).offset, seg_params(s).drift);
end

%% ── Derive corrected k0 ──────────────────────────────────────────────────
%
%  delta_ph: the drift-corrected reference pH = ph_meas_ref − linfit.
%            Back-calculate k0 from that corrected pH using the measured
%            Vrse, P, T, S at the reference surface.
%
%  delta_{k0}: k0_corrected = k0_lab − linfit  (directly in k0 space).
%
%  Both modes then recompute full profiles via phcalc.

switch correction_space

    case 'delta_ph'
        ph_ref_corrected = ph_meas_ref - linfit;   % drift-corrected ref pH

        k0_corrected = nan(n_prof, 1);
        for ii = 1:n_prof
            if any(isnan([VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), ...
                          S_ref_k0(ii), ph_ref_corrected(ii)]))
                continue
            end
            k0_corrected(ii) = k0frompH(VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), ...
                                        S_ref_k0(ii), ph_ref_corrected(ii), k2, Pcoefs);
        end

    case 'delta_{k0}'
        k0_corrected = k0_lab - linfit;
end

% Fill gaps: hold-first, then linear interpolation/extrapolation
valid_k0c = find(isfinite(k0_corrected));
if isempty(valid_k0c)
    error('k0_corrected is all NaN — check reference surface coverage.');
end
k0_filled = k0_corrected;
k0_filled(1:valid_k0c(1)-1) = k0_corrected(valid_k0c(1));
k0_filled = interp1(cyc(isfinite(k0_filled)), k0_filled(isfinite(k0_filled)), ...
                    cyc, 'linear', 'extrap');

fprintf('k0_corrected computed for %d / %d profiles (rest filled)\n', ...
        sum(isfinite(k0_corrected)), n_prof);

%% ── Recompute full pH profiles via phcalc ────────────────────────────────
ph_corrected = cell(n_prof, 1);

for ii = 1:n_prof
    Vrs_ii = data.ph.Vrse{ii}(:);
    P_ii   = data.ph.p{ii}(:);
    T_ii   = data.ph.t{ii}(:);
    S_ii   = data.ph.s{ii}(:);
    k0_ii  = k0_filled(ii);

    if isnan(k0_ii) || isempty(Vrs_ii)
        ph_corrected{ii} = data.ph.ph{ii}(:);
        continue
    end
    [~, phtot_ii]    = phcalc(Vrs_ii, P_ii, T_ii, S_ii, k0_ii, k2, Pcoefs);
    ph_corrected{ii} = phtot_ii;
end
fprintf('Full profiles recomputed via phcalc for %d dives\n', n_prof);

%% ── Post-correction reference scalar (diagnostics) ───────────────────────
ph_corr_ref = nan(n_prof, 1);
for ii = 1:n_prof
    if isempty(ph_corrected{ii}), continue, end
    switch ref_mode
        case 'depth'
            iref = data.ph.depth{ii} >= ref_depth_min & ...
                   data.ph.depth{ii} <= ref_depth_max & ...
                   data.ph.phase{ii} == 0;
        case 'isopycnal'
            iref = abs(data.ph.sigma0{ii} - ref_sigma(ndepths)) < sigma_window & ...
                   data.ph.phase{ii} == 0;
    end
    if any(iref) && any(isfinite(ph_corrected{ii}(iref)))
        ph_corr_ref(ii) = mean(ph_corrected{ii}(iref), 'omitmissing');
    end
end

anomaly  = ph_meas_ref - ph_esper_ref;
resid    = ph_corr_ref - ph_esper_ref;
rms_post = sqrt(nanmean(resid(has_data).^2));

fprintf('\n--- Correction summary ---\n');
fprintf('Pre-correction:  bias = %+.4f  RMS = %.4f pH\n', ...
        nanmean(anomaly(has_data)), sqrt(nanmean(anomaly(has_data).^2)));
fprintf('Post-correction: bias = %+.4f  RMS = %.4f pH\n', ...
        nanmean(resid(has_data)), rms_post);

%% ── 4-panel diagnostic figure ────────────────────────────────────────────
n_segs = numel(cp_cyc) + 1;
cmap   = lines(max(n_segs, 1));

figure('Position', [50 50 1400 900]);
sgtitle({sprintf('pH Correction — mission %s', mission), ...
         sprintf('ref: %s | space: %s | method: %s | k=%d', ...
                 ref_str, correction_space, fit_method, best_k)}, ...
        'FontSize', 21, 'FontWeight', 'bold');

ax1 = subplot(2, 2, 1);  hold on
plot(cyc, ph_meas_ref,                     'bo', 'MarkerSize', 6);
plot(cyc(has_data), ph_esper_ref(has_data), 'ro', 'MarkerSize', 6);
for k = 1:numel(cp_cyc)
    xline(cp_cyc(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('pH_{total}');
title(sprintf('(1) pH_{meas} vs ESPER  [%s]', ref_str));
legend({'pH_{meas}', 'pH_{ESPER}'}, 'Location', 'best');  grid on

ax2 = subplot(2, 2, 2);  hold on
plot(cyc(has_data), signal(has_data), 'ko', 'MarkerSize', 6);
yline(0, 'k:', 'LineWidth', 1);
if numel(cp_cyc) == 0
    plot(cyc, linfit, '-', 'Color', cmap(1,:), 'LineWidth', 2, 'DisplayName', 'drift fit');
else
    seg_bp = [cyc(has_data_idx(1)); cp_cyc(:); cyc(has_data_idx(end))];
    for s = 1:numel(seg_bp)-1
        mask = cyc >= seg_bp(s) & cyc <= seg_bp(s+1);
        plot(cyc(mask), linfit(mask), '-', 'Color', cmap(s,:), 'LineWidth', 2, ...
             'HandleVisibility', 'off');
    end
    plot(nan, nan, 'k-', 'LineWidth', 2, 'DisplayName', 'drift fit');
    for k = 1:numel(cp_cyc)
        xline(cp_cyc(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
end
xlabel('Dive number');  ylabel(signal_lbl);
title(sprintf('(2) %s + drift fit', signal_lbl));
legend('Location', 'northeast');  grid on

ax3 = subplot(2, 2, 3);  hold on
plot(cyc, ph_corr_ref,                     'bo', 'MarkerSize', 6);
plot(cyc(has_data), ph_esper_ref(has_data), 'ro', 'MarkerSize', 6);
for k = 1:numel(cp_cyc)
    xline(cp_cyc(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('pH_{total}');
title(sprintf('(3) Corrected pH vs ESPER  [%s]', ref_str));
legend({'pH_{corrected}', 'pH_{ESPER}'}, 'Location', 'best');  grid on

ax4 = subplot(2, 2, 4);  hold on
plot(cyc(has_data), resid(has_data), 'ko', 'MarkerSize', 6, 'HandleVisibility', 'off');
yline(0,           'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
yline( rms_post,   'r--', 'LineWidth', 1, 'DisplayName', sprintf('+/-RMS = %.4f', rms_post));
yline(-rms_post,   'r--', 'LineWidth', 1, 'HandleVisibility', 'off');
for k = 1:numel(cp_cyc)
    xline(cp_cyc(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('\DeltapH  (corr - ESPER)');
title(sprintf('(4) Residuals  |  RMS = %.4f', rms_post));
legend('Location', 'best');  grid on

linkaxes([ax1 ax2 ax3 ax4], 'x');
linkaxes([ax1 ax3], 'y');
set([ax1 ax2 ax3 ax4], 'FontSize', 16);
save_pipeline_fig(gcf, 'pH_correction_4panel', mission)

%% ── k0 diagnostic ────────────────────────────────────────────────────────
% Show k0 computed from ESPER-referenced Vrse (ideal in-situ k0, computed
% above as k0_from_esper), the corrected k0 applied to phcalc, and the lab
% calibration reference.

figure; hold on
plot(cyc, k0_from_esper, 'k.', 'MarkerSize', 20, 'DisplayName', 'k0 from ESPER')
plot(cyc, k0_filled,     'b-', 'LineWidth',   2,  'DisplayName', 'k0 corrected')
yline(k0_lab, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('k0 lab = %.5f V', k0_lab))
for k = 1:numel(cp_cyc)
    xline(cp_cyc(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off')
end
xlabel('Dive number');  ylabel('k_0  [V]')
text(1,nanmean(k0_filled)+1e-4,sprintf('k_0=%0.6f',nanmean(k0_filled)),'Color','b')
title(sprintf('k_0  |  ref: %s  |  space: %s  |  fit: %s, k=%d', ...
              ref_str, correction_space, fit_method, best_k))
legend('Location', 'best');  grid on
ylim([min([k0_from_esper; k0_filled])-1e-4 max([k0_from_esper; k0_filled])+1e-4]);
save_pipeline_fig(gcf, 'k0_diagnostic', mission)

%% ── Store results ────────────────────────────────────────────────────────
data.ESPER.pH_meas_ref       = ph_meas_ref;
data.ESPER.pH_ESPER_ref      = ph_esper_ref;
data.ESPER.anomaly           = anomaly;
data.ESPER.signal            = signal;
data.ESPER.linfit            = linfit;
data.ESPER.correction_space  = correction_space;
data.ESPER.fit_method        = fit_method;
data.ESPER.cp_divenum        = cp_cyc;
data.ESPER.BIC_vals          = BIC_val;
data.ESPER.best_k            = best_k;
data.ESPER.pH_corr_ref       = ph_corr_ref;
data.ESPER.residual          = resid;
data.ESPER.rms_post          = rms_post;
data.ph.k0_lab               = k0_lab;
data.ph.k0_from_esper        = k0_from_esper;
data.ph.k0_corrected         = k0_filled;
data.ph.pH_corrected         = ph_corrected;

if strcmp(correction_space, 'delta_{k0}')
    data.ph.k0_insitu = k0_insitu;
end

fprintf('\nResults stored in data.ESPER and data.ph\n');

% Persist pH_corrected (and the rest of data.ph/data.ESPER touched above)
% back to the *_LocNESS.mat this was loaded from, so downstream tools
% (e.g. glider_matchup_viewer.m) always read the latest correction rather
% than needing this script to have just run in the same MATLAB session.
% `data` was loaded via a bare `load(data_file)` above and only ever had
% individual fields assigned into its existing substructs here (never
% replaced wholesale), so this append is safe -- nothing else in
% data.ph/data.ESPER gets dropped.
save(data_file, 'data', '-append');
fprintf('Saved data.ph.pH_corrected (and related fields) back to %s\n', data_file);

%% ── Surface/deep summary for cross-platform comparison ───────────────────
% Per-dive corrected pH at a near-surface depth bin, and a deep bin defined
% along an isopycnal rather than a fixed depth: s209 and s210 use different
% fixed depths for their own k0 correction (see ref_depth above), so a
% shared fixed depth isn't a fair cross-mission comparison — a shared
% density surface is. sigma_window is the same half-width already used for
% isopycnal binning elsewhere in this script (see "Isopycnal-bin
% extraction" above). s210 has fewer deep dives than s209, so expect fewer
% points there.
surf_min   = 3;   surf_max = 7;    % near-surface bin [m]
sigma_deep = 26.3;                 % target isopycnal for the deep comparison [kg/m^3]

clear surf_rhodamine
surf_pH  = nan(n_prof, 1);
deep_pH  = nan(n_prof, 1);
dive_lat = nan(n_prof, 1);
dive_lon = nan(n_prof, 1);
for ii = 1:n_prof
    asc  = data.ph.phase{ii} == 0;
    dep  = data.ph.depth{ii};
    sig  = data.ph.sigma0{ii};
    ph_c = ph_corrected{ii};
    rhod = data.opt.fl{ii} ;

    iu_r = data.opt.phase{ii} & data.opt.depth{ii} >= surf_min & data.opt.depth{ii} <= surf_max;
    iu_s = asc & dep >= surf_min & dep <= surf_max;
    iu_d = asc & abs(sig - sigma_deep) < sigma_window;

    if any(iu_s), surf_pH(ii) = mean(ph_c(iu_s), 'omitmissing'); end
    if any(iu_r), surf_rhodamine(ii) = mean(rhod(iu_r), 'omitmissing'); end
    if any(iu_d), deep_pH(ii) = mean(ph_c(iu_d), 'omitmissing'); end

    dive_lat(ii) = mean(data.lat(ii,:), 'omitmissing');
    dive_lon(ii) = mean(data.lon(ii,:), 'omitmissing');
    
end

surfdeep = table((1:n_prof)', data.time(1:n_prof,1), dive_lat, dive_lon, surf_pH, deep_pH, surf_rhodamine',...
    'VariableNames', {'dive','time_unix','lat','lon','pH_surf','pH_deep', 'rhod'});

outfile = fullfile(GDRIVE_DATA, sprintf('%s_surfdeep_pH.mat', mission));
save(outfile, 'surfdeep', 'sigma_deep', 'sigma_window');
fprintf('Saved surface/deep pH summary to %s (%d/%d surf, %d/%d deep @ sigma0=%.2f)\n', outfile, ...
        sum(isfinite(surf_pH)), n_prof, sum(isfinite(deep_pH)), n_prof, sigma_deep);

%% plot correction
figure(3423); clf;
i = min(476, n_prof);
i=100;
d = data.ph.phase{i} == 0;   % ascent

ax1 = subplot(1,2,1); hold on
plot(data.ph.ph{i}(d),data.ph.depth{i}(d),'.')
plot(data.ph.pH_corrected{i}(d),data.ph.depth{i}(d),'.')
plot(data.ESPER.ph_corrected{i}(d),data.ph.depth{i}(d),'.');
legend('pH_{orig}','pH_{corr}','pH_{ESPER}','location','SE')
axis ij
ylabel('Depth'); xlabel('pH'); grid on
title(sprintf('mission %s, ascent %d', mission,i),'FontSize', 18);

ax2 = subplot(1,2,2); hold on
delta_pH_i = data.ph.pH_corrected{i}(d) - data.ESPER.ph_corrected{i}(d);
plot(delta_pH_i, data.ph.depth{i}(d), '.')
xline(0, 'k:')
axis ij
xlabel('\DeltapH (corr - ESPER)'); grid on
title('Residual vs ESPER', 'FontSize', 18);

linkaxes([ax1 ax2], 'y')
save_pipeline_fig(gcf, sprintf('example_ascent_%d', i), mission)

%% ── Full-dataset residual profile (mean +/- RMS envelope) ────────────────
% Aggregate ΔpH = pH_corrected - pH_ESPER across every ascending profile,
% binned by depth, to see how bias and spread vary over the water column
% (as opposed to the single-ascent check above).
dz_resid = 10;   % depth bin width [m]

depth_all = cell(n_prof, 1);
delta_all = cell(n_prof, 1);
for ii = 1:n_prof
    asc = data.ph.phase{ii} == 0;
    depth_all{ii} = data.ph.depth{ii}(asc);  depth_all{ii} = depth_all{ii}(:);
    delta_all{ii} = data.ph.pH_corrected{ii}(asc) - data.ESPER.ph_corrected{ii}(asc);
    delta_all{ii} = delta_all{ii}(:);
end
depth_all = vertcat(depth_all{:});
delta_all = vertcat(delta_all{:});

valid     = isfinite(depth_all) & isfinite(delta_all);
depth_all = depth_all(valid);
delta_all = delta_all(valid);

edges   = (0:dz_resid:(max(depth_all) + dz_resid))';
centers = edges(1:end-1) + dz_resid/2;
mean_resid = nan(numel(centers), 1);
rms_resid  = nan(numel(centers), 1);
for b = 1:numel(centers)
    inbin = depth_all >= edges(b) & depth_all < edges(b+1);
    if any(inbin)
        mean_resid(b) = mean(delta_all(inbin),    'omitmissing');
        rms_resid(b)  = sqrt(mean(delta_all(inbin).^2, 'omitmissing'));
    end
end

vb = isfinite(mean_resid) & isfinite(rms_resid);

figure('Position', [100 100 600 800]); hold on
fill([mean_resid(vb) - rms_resid(vb); flipud(mean_resid(vb) + rms_resid(vb))], ...
     [centers(vb);                    flipud(centers(vb))], ...
     [0.7 0.7 0.9], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'DisplayName', '\pmRMS')
plot(mean_resid(vb), centers(vb), 'b-o', 'LineWidth', 2, 'MarkerSize', 4, 'DisplayName', 'mean \DeltapH')
xline(0, 'k:', 'HandleVisibility', 'off')
% full-profile (all depths, all ascents) mean residual and RMS
mean_all = mean(delta_all, 'omitmissing');
rms_all  = sqrt(mean(delta_all.^2, 'omitmissing'));
xline(mean_all, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('full-profile mean = %+.4f', mean_all))
text(0.03, 0.03, sprintf('full-profile mean \\DeltapH = %+.4f\nfull-profile RMS = %.4f', mean_all, rms_all), ...
     'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', 12, 'BackgroundColor', 'w')
fprintf('Full-profile residual: mean = %+.4f, RMS = %.4f pH (n=%d)\n', mean_all, rms_all, numel(delta_all));
axis ij
xlabel('\DeltapH (corrected - ESPER)'); ylabel('Depth [m]'); grid on
legend('Location', 'best')
title(sprintf('mission %s: full-dataset residual profile (n=%d obs)', mission, numel(delta_all)), ...
      'FontSize', 16)
save_pipeline_fig(gcf, 'residual_profile', mission)

% %% ── Bottle comparison ────────────────────────────────────────────────────
% load(fullfile(GDRIVE_DATA, 'bottles.mat'))
% 
% bottles.Spec_pH(bottles.Spec_pH_Flag  ~= 2) = NaN;
% bottles.TA(bottles.TA_Flag            ~= 2) = NaN;
% bottles.DIC(bottles.DIC_Flag          ~= 2) = NaN;
% 
% run specpH_to_insitu.m
% 
% run plotIsopycnals.m
