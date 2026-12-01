%% Step 2: pH Reference Anomaly  (following BGC-Argo protocol)
%
%   Anomaly: pHmeas - pHref at reference depth, over time, ascents only.
%   BIC changepoint detection to identify sensor drift segments.
%   Linear drift correction per segment.
%
%   BGC-Argo protocol (Johnson et al. 2023):
%   https://archimer.ifremer.fr/doc/00866/97828/106985.pdf
%
%   Input:  data/data.mat  (Spray2 glider, data.ph, data.ESPER, data.dox)
%           phase encoding: 0 = ascent, 1 = descent
%
%   Four plots:
%     1) Raw measured pH and ESPER reference pH vs dive number
%     2) Reference anomaly (meas - ESPER) + per-segment drift fit
%     3) Corrected pH alongside ESPER reference
%     4) Post-correction residuals
%   BIC changepoint lines overlain on all panels.
%
%   Outputs stored in data.ESPER (workspace).

%% Load data
load('data/2508021001_esper.mat');
mission = '2508021001';

set(groot, ...
'defaultAxesFontSize',20, ...
'DefaultLineLineWidth',2.5, ...
'defaultTextFontSize',20, ...
'defaultTextFontSizeMode','manual', ...
'defaultLegendFontSize',18, ...
'defaultLegendFontSizeMode','manual' ...
)

ndive = numel(data.dox.oxumolkg);

% clear bad O2 data
for ii = 1:ndive
    d = data.qual.dox.ox{ii} == 8 ;
    data.dox.oxumolkg{ii}(d) = NaN;
end
ndive = numel(data.ph.ph);

% clear bad ph data
for ii = 1:ndive
    d = data.ph.ph{ii} >8.2 ;
    d = data.ph.time_unix{ii} > 1755205680 | data.ph.time_unix{ii} < 1754934764 ;
    data.ph.ph{ii}(d) = NaN;
    data.ESPER.ph_adjusted{ii}(d) = NaN;
end

%data.ESPER.ph_adjusted = data.ESPER.ph_corrected ;


% %% Interpolate CTD s,t onto pH depth grid; compute GSW density
% % CTD and pH are sampled on different depth grids per profile.
% % data.ESPER.s/t are already on the same depth grid as data.ph (confirmed).
% % Pressure is approximated as gsw_p_from_z(-depth, lat).
% 
% ndive = numel(data.ph.ph);
% 
% for ii = 1:ndive
%     lat_ii = mean(data.lat(ii,:), 'omitmissing');
%     lon_ii = mean(data.lon(ii,:), 'omitmissing');
% 
%     dep_ph = data.ph.depth{ii};
%     p_ph   = gsw_p_from_z(-dep_ph, lat_ii);
% 
%     % % --- Interpolate CTD s, t onto pH depth grid ---
%     % dep_ctd = data.ctd.depth{ii};
%     % s_ctd   = data.ctd.s{ii};
%     % t_ctd   = data.ctd.t{ii};
%     % valid   = isfinite(dep_ctd) & isfinite(s_ctd) & isfinite(t_ctd);
%     % dep_ctd_v = dep_ctd(valid);
%     % s_ctd_v   = s_ctd(valid);
%     % t_ctd_v   = t_ctd(valid);
%     % [dep_ctd_u, iu] = unique(dep_ctd_v);        % sort + deduplicate finite obs
%     % s_ph = interp1(dep_ctd_u, s_ctd_v(iu), dep_ph, 'linear', NaN);
%     % t_ph = interp1(dep_ctd_u, t_ctd_v(iu), dep_ph, 'linear', NaN);
%     %
%     % data.ph.s{ii} = s_ph;
%     % data.ph.t{ii} = t_ph;
%     data.ph.s{ii} = data.ESPER.s{ii};
%     data.ph.t{ii} = data.ESPER.t{ii};
% 
%     % GSW density on pH grid
%     SA_ph = gsw_SA_from_SP(data.ph.s{ii}, data.ph.p{ii}, lon_ii, lat_ii);
%     CT_ph = gsw_CT_from_t(SA_ph, data.ph.t{ii}, data.ph.p{ii});
%     data.ph.SA{ii}     = SA_ph;
%     data.ph.CT{ii}     = CT_ph;
%     data.ph.sigma0{ii} = gsw_sigma0(SA_ph, CT_ph);
% 
%     % --- GSW density on ESPER grid (s, t already co-located with pH) ---
%     dep_esp = data.ESPER.depth{ii};
%     p_esp   = gsw_p_from_z(-dep_esp, lat_ii);
% 
%     SA_esp = gsw_SA_from_SP(data.ESPER.s{ii}, p_esp, lon_ii, lat_ii);
%     CT_esp = gsw_CT_from_t(SA_esp, data.ESPER.t{ii}, p_esp);
%     data.ESPER.SA{ii}     = SA_esp;
%     data.ESPER.CT{ii}     = CT_esp;
%     data.ESPER.sigma0{ii} = gsw_sigma0(SA_esp, CT_esp);
% 
%     % --- Absolute timestamp for each pH observation ---
%     % data.time(ii,1) is the Unix start time of segment ii [s since 1970-01-01 UTC]
%     % data.ph.time{ii} is seconds elapsed since that segment start
%     t_unix = data.time(ii,1) + data.ph.time{ii};
%     data.ph.time_unix{ii}     = t_unix;
%     data.ph.time_datetime{ii} = datetime(t_unix, 'ConvertFrom', 'posixtime', ...
%                                          'TimeZone', 'UTC');
%     data.ESPER.time_unix{ii}     = t_unix;
%     data.ESPER.time_datetime{ii} = datetime(t_unix, 'ConvertFrom', 'posixtime', ...
%                                          'TimeZone', 'UTC');
% end
% fprintf('GSW density computed and timestamps created for %d profiles\n', ndive);

%% plotting for my sanity
% plot timeseries of pH and ESPER pH across depths
ndive = numel(data.ph.ph);   % number of dives

depth_min  = 150;
deltaDepth = 10;
dz = 10;
depth_levels = depth_min + (0:3) * deltaDepth;   % [250 260 270 280]
ndepths      = numel(depth_levels);

pH_depth    = nan(ndive, ndepths);
ESPER_depth = nan(ndive, ndepths);
s_depth     = nan(ndive, ndepths);
t_depth     = nan(ndive, ndepths);
s_esp_depth = nan(ndive, ndepths);
t_esp_depth = nan(ndive, ndepths);

for prof = 1:ndive
    for id = 1:ndepths
        z = depth_levels(id);
        iuse_ph  = data.ph.depth{prof}   >= z & data.ph.depth{prof}   <= z+dz & data.ph.phase{prof}  == 0;
        iuse_ctd = data.ctd.depth{prof}  >= z & data.ctd.depth{prof}  <= z+dz & data.ctd.phase{prof} == 0;
        iuse_esp = data.ESPER.depth{prof} >= z & data.ESPER.depth{prof} <= z+dz & data.ph.phase{prof}  == 0;
        pH_depth(prof,id)    = mean(data.ph.ph{prof}(iuse_ph),             'omitmissing');
        ESPER_depth(prof,id) = mean(data.ESPER.ph_adjusted{prof}(iuse_ph), 'omitmissing');
        s_depth(prof,id)     = mean(data.ctd.s{prof}(iuse_ctd),            'omitmissing');
        t_depth(prof,id)     = mean(data.ctd.t{prof}(iuse_ctd),            'omitmissing');
        s_esp_depth(prof,id) = mean(data.ESPER.s{prof}(iuse_esp),          'omitmissing');
        t_esp_depth(prof,id) = mean(data.ESPER.t{prof}(iuse_esp),          'omitmissing');
    end
end

% --- pH timeseries ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: pH','Interpreter','none','fontsize',24)
xlabel(tl,'profile','fontsize',19)
for id = 1:ndepths
    nexttile; hold on
    scatter(1:ndive, pH_depth(:,id),    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(1:ndive, ESPER_depth(:,id), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('%.0fm', depth_levels(id)), 'Interpreter', 'none')
    xlim([0 ndive]); grid on
end
saveas(fig,'SN210_pH_ESPER_comparison.png');

% --- delta pH timeseries ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: \DeltapH (raw-ESPER)','fontsize',24)
xlabel(tl,'profile','fontsize',19)
for id = 1:ndepths
    nexttile
    scatter(1:ndive, pH_depth(:,id) - ESPER_depth(:,id), 'o', 'MarkerEdgeColor', [0.4706    0.8118    0.0235],'LineWidth',1.5)
    ylabel(sprintf('\x0394pH %.0fm', depth_levels(id)), 'Interpreter', 'none')
    xlim([0 ndive]); grid on
    %ylim([-.08 -.04])
end
saveas(fig,'SN210_deltapH.png');

% --- Salinity timeseries ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: salinity','Interpreter','none','fontsize',24)
xlabel(tl,'profile','fontsize',19)
for id = 1:ndepths
    nexttile; hold on
    scatter(1:ndive, s_depth(:,id),     'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(1:ndive, s_esp_depth(:,id), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('%.0fm', depth_levels(id)), 'Interpreter', 'none')
    xlim([0 ndive]); grid on
end
saveas(fig,'SN210_sal_ESPER_comparison.png');

% --- Temperature timeseries ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: temperature','Interpreter','none','fontsize',24)
xlabel(tl,'profile','fontsize',19)
for id = 1:ndepths
    nexttile; hold on
    scatter(1:ndive, t_depth(:,id),     'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(1:ndive, t_esp_depth(:,id), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('%.0fm', depth_levels(id)), 'Interpreter', 'none')
    xlim([0 ndive]); grid on
end
saveas(fig,'SN210_temp_ESPER_comparison.png');

% --- pH vs salinity ---
fig = figure;
set(gcf,'Position',[67 44 495 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: pH vs salinity','Interpreter','none','fontsize',24)
xlabel(tl,'salinity','fontsize',19)
for id = 1:ndepths
    nexttile; hold on
    scatter(s_depth(:,id),     pH_depth(:,id),    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(s_esp_depth(:,id), ESPER_depth(:,id), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('%.0fm', depth_levels(id)), 'Interpreter', 'none')
    grid on
end
legend('CTD', 'ESPER')
saveas(fig,'SN210_pH_vs_sal.png');

% --- pH vs temperature ---
fig = figure;
set(gcf,'Position',[67 44 495 822])
tl = tiledlayout(ndepths,1);
title(tl,'SN210: pH vs temperature','Interpreter','none','fontsize',24)
xlabel(tl,'temperature','fontsize',19)
for id = 1:ndepths
    nexttile; hold on
    scatter(t_depth(:,id),     pH_depth(:,id),    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(t_esp_depth(:,id), ESPER_depth(:,id), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('%.0fm', depth_levels(id)), 'Interpreter', 'none')
    grid on
end
legend('CTD', 'ESPER')
saveas(fig,'SN210_pH_vs_temp.png');


%% plot timeseries of pH and ESPER pH on isopycnals
sigma_window = 0.01; % kg/m³ half-width for isopycnal bin — adjust as needed

% First pass: find reference sigma at each target depth from a reference profile
% (use the median sigma across all profiles at each target depth)
target_depths = depth_min + (0:3)*deltaDepth;
ndepths = length(target_depths);
depth_labels = target_depths;

% Get reference sigma at each target depth (median across all profiles)
ref_sigma = nan(1, ndepths);
for d = 1:ndepths
    sigma_at_depth = nan(1, ndive);
    for prof = 1:ndive
        iuse = data.ph.depth{prof} >= target_depths(d) & data.ph.depth{prof} <= target_depths(d) + 1 & data.ph.phase{prof} == 0;
        if any(iuse)
            sigma_at_depth(prof) = mean(data.ph.sigma0{prof}(iuse), 'omitmissing');
        end
    end
    ref_sigma(d) = median(sigma_at_depth, 'omitmissing');
end
fprintf('Reference sigmas: '); fprintf('%.4f  ', ref_sigma); fprintf('\n');

% Main loop: average pH and ESPER on isopycnals
pH_iso      = cell(ndepths,1);
VRS_iso     = cell(ndepths,1);
ESPER_iso   = cell(ndepths,1);
s_iso       = cell(ndepths,1);
s_ESPER_iso = cell(ndepths,1);
t_iso       = cell(ndepths,1);
t_ESPER_iso = cell(ndepths,1);
t_iso_ph    = cell(ndepths,1);   % T from data.ph at ref isopycnal
s_iso_ph    = cell(ndepths,1);   % S from data.ph at ref isopycnal
p_iso_ph    = cell(ndepths,1);   % P from data.ph at ref isopycnal

for d = 1:ndepths
    pH_iso{d}       = nan(1, ndive);
    VRS_iso{d}      = nan(1, ndive);
    ESPER_iso{d}    = nan(1, ndive);
    s_iso{d}        = nan(1, ndive);
    s_ESPER_iso{d}  = nan(1, ndive);
    t_iso{d}        = nan(1, ndive);
    t_ESPER_iso{d}  = nan(1, ndive);
    t_iso_ph{d}     = nan(1, ndive);
    s_iso_ph{d}     = nan(1, ndive);
    p_iso_ph{d}     = nan(1, ndive);

    for prof = 1:ndive
        % pH sensor — bin by sigma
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

        % ESPER — bin by sigma
        iuse = abs(data.ESPER.sigma0{prof} - ref_sigma(d)) < sigma_window;
        if any(iuse)
            ESPER_iso{d}(prof)   = mean(data.ESPER.ph_adjusted{prof}(iuse), 'omitmissing');
            s_ESPER_iso{d}(prof) = mean(data.ESPER.s{prof}(iuse),           'omitmissing');
            t_ESPER_iso{d}(prof) = mean(data.ESPER.t{prof}(iuse),           'omitmissing');
        end

        % CTD — data.ctd.sigma
        iuse = abs(data.ctd.sigma{prof} - ref_sigma(d)) < sigma_window;
        if any(iuse)
            temp = data.ctd.t{prof}(iuse) ;
            sal = data.ctd.s{prof}(iuse) ;
            phases = data.ctd.phase{prof}(iuse) ;
            s_iso{d}(prof) = mean(sal(phases ==0), 'omitmissing');
            t_iso{d}(prof) = mean(temp(phases ==0), 'omitmissing');
        end
    end
end

% --- pH timeseries figure ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: pH (isopycnal)', 'Interpreter', 'none', 'fontsize', 24)
xlabel(tl, 'profile')
for d = 1:ndepths
    nexttile
    scatter(1:ndive, pH_iso{d},    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    hold on
    scatter(1:ndive, ESPER_iso{d}, 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('\\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    xlim([0 ndive]); grid on
end
legend('raw', 'ESPER_{corr}')
saveas(fig, 'SN210_pH_ESPER_isopycnal.png');

% --- delta pH figure ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: \DeltapH raw-ESPER (isopycnal)', 'fontsize', 24)
xlabel(tl, 'profile')
for d = 1:ndepths
    nexttile
    scatter(1:ndive, pH_iso{d} - ESPER_iso{d}, 'o', 'MarkerEdgeColor', [0.4706    0.8118    0.0235],'LineWidth',1.5)
    ylabel(sprintf('\\Delta pH \\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    xlim([0 ndive]); grid on
    %ylim([-.08 -.04])
end
saveas(fig, 'SN210_deltapH_isopycnal.png');

% --- Salinity timeseries figure ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: salinity (isopycnal)', 'Interpreter', 'none', 'fontsize', 24)
xlabel(tl, 'profile')
for d = 1:ndepths
    nexttile
    scatter(1:ndive, s_iso{d},       'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    hold on
    scatter(1:ndive, s_ESPER_iso{d}, 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('\\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    xlim([0 ndive]); grid on
end
legend('CTD', 'ESPER')
saveas(fig, 'SN210_sal_isopycnal.png');

% --- Temperature timeseries figure ---
fig = figure;
set(gcf,'Position',[67 44 1149 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: temperature (isopycnal)', 'Interpreter', 'none', 'fontsize', 24)
xlabel(tl, 'profile')
for d = 1:ndepths
    nexttile
    scatter(1:ndive, t_iso{d},       'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    hold on
    scatter(1:ndive, t_ESPER_iso{d}, 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('\\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    xlim([0 ndive]); grid on
end
legend('CTD', 'ESPER')
saveas(fig, 'SN210_temp_isopycnal.png');

% --- pH vs salinity figure ---
fig = figure;
set(gcf,'Position',[67 44 495 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: pH vs salinity (isopycnal)', 'Interpreter', 'none', 'fontsize', 24)
xlabel(tl, 'salinity')
for d = 1:ndepths
    nexttile
    scatter(s_iso{d},       pH_iso{d},    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    hold on
    scatter(s_ESPER_iso{d}, ESPER_iso{d}, 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('\\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    grid on
end
legend('CTD', 'ESPER')
saveas(fig, 'SN210_pH_vs_sal_isopycnal.png');

% --- pH vs temperature figure ---
fig = figure;
set(gcf,'Position',[67 44 495 822])
tl = tiledlayout(ndepths, 1);
title(tl, 'SN210: pH vs temperature (isopycnal)', 'Interpreter', 'none', 'fontsize', 24)
xlabel(tl, 'temperature')
for d = 1:ndepths
    nexttile
    scatter(t_iso{d},       pH_iso{d},    'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    hold on
    scatter(t_ESPER_iso{d}, ESPER_iso{d}, 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    ylabel(sprintf('\\sigma=%.4f', ref_sigma(d)), 'Interpreter', 'tex')
    grid on
end
legend('CTD', 'ESPER')
saveas(fig, 'SN210_pH_vs_temp_isopycnal.png');


% %% cross-correlation between raw pH and ESPER pH at each isopycnal
% fig = figure;
% ...
% %saveas(fig, 'SN210_xcorr_pH_ESPER.png');


%% salinity-normalized pH
% pH_norm = pH - b*(S - S_ref)
% where b = dpH/dS from linear regression, S_ref = mean salinity
%
% norm_mode: 'depth'     — use depth-aligned matrices (pH_depth, s_depth, etc.)
%            'isopycnal' — use isopycnal cell arrays  (pH_iso, s_iso, etc.)

norm_mode = 'depth';   % <-- switch here

switch norm_mode
    case 'depth'
        norm_pH    = num2cell(pH_depth,    1);  % convert columns to cell array
        norm_ESPER = num2cell(ESPER_depth, 1);
        norm_s     = num2cell(s_depth,     1);
        norm_s_esp = num2cell(s_esp_depth, 1);
        norm_labels = arrayfun(@(z) sprintf('%.0f m', z), depth_levels, 'UniformOutput', false);
        norm_title_sfx = '(depth-aligned)';
    case 'isopycnal'
        norm_pH    = pH_iso;
        norm_ESPER = ESPER_iso;
        norm_s     = s_iso;
        norm_s_esp = s_ESPER_iso;
        norm_labels = arrayfun(@(s) sprintf('\\sigma=%.4f', s), ref_sigma, 'UniformOutput', false);
        norm_title_sfx = '(isopycnal)';
    otherwise
        error('norm_mode must be ''depth'' or ''isopycnal''');
end

pH_norm    = cell(ndepths, 1);
ESPER_norm = cell(ndepths, 1);

fig_depth = figure;
set(gcf,'Position',[67 44 1149 822])
tl_depth = tiledlayout(ndepths, 1);
title(tl_depth, ['SN210: salinity-normalized pH ' norm_title_sfx], 'Interpreter', 'tex', 'fontsize', 24)
xlabel(tl_depth, 'profile')

fig_scatter = figure;
set(fig_scatter,'Position',[67 44 495 822])
tl_sc = tiledlayout(ndepths, 1);
title(tl_sc, ['SN210: pH vs salinity with regression ' norm_title_sfx], 'Interpreter', 'tex', 'fontsize', 24)
xlabel(tl_sc, 'salinity')

for d = 1:ndepths
    x_s   = norm_s{d}(:);
    x_se  = norm_s_esp{d}(:);
    y_ph  = norm_pH{d}(:);
    y_esp = norm_ESPER{d}(:);

    iuse_ph  = ~isnan(x_s)  & ~isnan(y_ph);
    iuse_esp = ~isnan(x_se) & ~isnan(y_esp);

    p_ph  = polyfit(x_s(iuse_ph),   y_ph(iuse_ph),   1);
    p_esp = polyfit(x_se(iuse_esp), y_esp(iuse_esp), 1);

    S_ref_ph  = mean(x_s(iuse_ph),   'omitmissing');
    S_ref_esp = mean(x_se(iuse_esp), 'omitmissing');

    pH_norm{d}    = y_ph  - p_ph(1)  .* (x_s  - S_ref_ph);
    ESPER_norm{d} = y_esp - p_esp(1) .* (x_se - S_ref_esp);

    % Save deepest level coefficients for post-correction renormalization
    if d == ndepths
        snorm_b_ph    = p_ph(1);    % dpH/dS slope for measured pH
        snorm_Sref_ph = S_ref_ph;   % mean salinity reference
    end

    % --- timeseries tile ---
    figure(fig_depth)
    nexttile; hold on
    scatter(1:ndive, y_ph,          'o', 'MarkerEdgeColor', [0.7 0.7 0.7],'LineWidth',1.5)
    scatter(1:ndive, y_esp,         'o', 'MarkerEdgeColor', [1.0 0.7 0.7],'LineWidth',1.5)
    scatter(1:ndive, pH_norm{d},    'o', 'MarkerEdgeColor', [0   0.4470 0.7410],'LineWidth',1.5)
    scatter(1:ndive, ESPER_norm{d}, 'o', 'MarkerEdgeColor', [1   0      0     ],'LineWidth',1.5)
    ylabel(norm_labels{d}, 'Interpreter', 'tex')
    xlim([0 ndive]); grid on

    % --- scatter tile ---
    figure(fig_scatter)
    nexttile; hold on
    s_fit = linspace(min(x_s(iuse_ph)), max(x_s(iuse_ph)), 100);
    scatter(x_s(iuse_ph),   y_ph(iuse_ph),   'o', 'MarkerEdgeColor', [0 0.4470 0.7410],'LineWidth',1.5)
    scatter(x_se(iuse_esp), y_esp(iuse_esp), 'o', 'MarkerEdgeColor', [1 0 0],'LineWidth',1.5)
    plot(s_fit, polyval(p_ph,  s_fit), '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 1.5)
    plot(s_fit, polyval(p_esp, s_fit), '-', 'Color', [1 0 0],           'LineWidth', 1.5)
    ylabel(norm_labels{d}, 'Interpreter', 'tex')
    title(sprintf('dpH/dS: raw=%.4f  ESPER=%.4f', p_ph(1), p_esp(1)), 'fontsize', 16)
    grid on
end

figure(fig_depth)
legend('raw pH', 'raw ESPER', 'S-norm pH', 'S-norm ESPER', 'Location', 'best')
saveas(fig_depth,      'SN210_pH_sal_normalized_depth.png');

figure(fig_scatter)
legend('raw pH', 'raw ESPER', 'fit pH', 'fit ESPER', 'Location', 'best')
saveas(fig_scatter, 'SN210_pH_sal_normalized_scatter.png');

% delta pH before and after normalization
fig_delta = figure;
set(gcf,'Position',[67 44 1149 822])
tl_d = tiledlayout(ndepths, 1);
title(tl_d, 'SN210: \DeltapH raw-ESPER before/after S-normalization', 'fontsize', 24)
xlabel(tl_d, 'profile')

for d = 1:ndepths
    nexttile; hold on
    scatter(1:ndive, norm_pH{d}(:) - norm_ESPER{d}(:), 'o', 'MarkerEdgeColor', [0.7 0.7 0.7],'LineWidth',1.5)
    scatter(1:ndive, pH_norm{d}    - ESPER_norm{d},    'o', 'MarkerEdgeColor', [0.4706    0.8118    0.0235],'LineWidth',1.5)
    yline(0, '--k')
    ylabel(norm_labels{d}, 'Interpreter', 'tex')
    xlim([0 ndive]); grid on
   % ylim([-0.08 -0.04])
end
legend('\DeltapH raw', '\DeltapH S-norm', 'Location', 'best')
saveas(fig_delta, 'SN210_deltapH_sal_normalized.png');

%% mean anomalies
nanmean(pH_depth(:,id) - ESPER_depth(:,id))
nanstd(pH_depth(:,id) - ESPER_depth(:,id))

nanmean(pH_iso{d}    - ESPER_iso{d})
nanstd(pH_iso{d}    - ESPER_iso{d})

nanmean(pH_norm{d}    - ESPER_norm{d})
nanstd(pH_norm{d}    - ESPER_norm{d})

%% Use the plots from above to choose how to find the drifts in pH

% Reference selection
% ref_mode: 'depth'     — deepest depth level (pH_depth / ESPER_depth)
%           'isopycnal' — deepest isopycnal level (pH_iso / ESPER_iso)
%           'snorm'     — S-normalised series (pH_norm / ESPER_norm)

ref_mode = 'isopycnal';   % <-- switch here: 'depth', 'isopycnal', or 'snorm'

ref_depth_min = depth_levels(ndepths);       % [m]  narrow 1 m window
ref_depth_max = depth_levels(ndepths) + dz;   % consistent with >= / <= indexing

n_prof = numel(data.ph.ph);
dn_asc = (1:n_prof)';
cyc    = (1:n_prof)';
n_asc  = n_prof;

switch ref_mode
    case 'depth'
        ph_meas_ref  = pH_depth(:, ndepths);
        ph_esper_ref = ESPER_depth(:, ndepths);
        ref_str = sprintf('%d\x2013%d m (depth)', ref_depth_min, ref_depth_max);
    case 'isopycnal'
        ph_meas_ref  = pH_iso{ndepths}(:);
        VRS_meas_ref  = VRS_iso{ndepths}(:);
        ph_esper_ref = ESPER_iso{ndepths}(:);
        ref_str = sprintf('\\sigma=%.4f (isopycnal)', ref_sigma(ndepths));
    case 'snorm'
        ph_meas_ref  = pH_norm{ndepths}(:);
        ph_esper_ref = ESPER_norm{ndepths}(:);
        ref_str = sprintf('%d m S-norm', depth_levels(ndepths));
    otherwise
        error('ref_mode must be ''depth'', ''isopycnal'', or ''snorm''');
end

ref_str = strtrim(ref_str);
fprintf('Reference depth: %s\n', ref_str);
fprintf('Profiles with valid ref obs: %d / %d\n', ...
    sum(~isnan(ph_meas_ref) & ~isnan(ph_esper_ref)), n_prof);

%% Reference anomaly  (scalar per profile)
% CORRECTION(I,P) = PH_IN_SITU_TOTAL(I,P) - REF(I,P)   [BGC-Argo Eq. 5]
anomaly  = ph_meas_ref - ph_esper_ref;
has_data = ~isnan(anomaly);

%% BIC changepoint detection
% -------------------------------------------------------------------------
%  TOGGLE: set bic_method to choose detection approach
%    'mean'  — piecewise constant means (findchangepts, standard BIC)
%    'sage'  — SAGE-like: piecewise linear trends (ischange, modified BIC
%              with errorLim noise floor and per-observation penalty)
% -------------------------------------------------------------------------
bic_method = 'sage';   % <-- switch here: 'mean' or 'sage'
errorLim   = 0.004;    % pH noise floor [pH units] — used in 'sage' mode only

anom_use = anomaly(has_data);
n_v      = numel(anom_use);

% ---- profile indices for the non-NaN subset -----------------------------
has_data_idx = find(has_data);

switch bic_method

    % ======================================================================
    case 'mean'
    % Standard BIC: piecewise constant means via findchangepts
    % BIC(k) = n*log(RSS/n) + (k+1)*log(n)
    % ======================================================================
        max_cp = min(3, floor(n_v / 10));

        BIC_val    = nan(max_cp + 1, 1);
        rss0       = sum((anom_use - mean(anom_use, 'omitmissing')).^2);
        BIC_val(1) = n_v * log(rss0 / n_v) + 1 * log(n_v);   % k=0: 1 segment mean

        for k = 1:max_cp
            [~, rss_k]   = findchangepts(anom_use, 'MaxNumChanges', k, 'Statistic', 'mean');
            BIC_val(k+1) = n_v * log(rss_k / n_v) + (k + 1) * log(n_v);
        end

        [~, best_idx] = min(BIC_val);
        best_k        = best_idx - 1;
        fprintf('[BIC-mean]  optimal changepoints: %d\n', best_k);

        if best_k > 0
            cp_local = findchangepts(anom_use, 'MaxNumChanges', best_k, 'Statistic', 'mean');
        else
            cp_local = [];
        end

    % ======================================================================
    case 'sage'
    % SAGE-like BIC: piecewise linear trends via ischange
    % BIC(k) = log(RSS/n + errorLim^2) + K*log(n)/n
    % K = (k+1)*2 + 2  (2 params per linear segment + 2 extra)
    % errorLim regularises against fitting noise below sensor precision
    % ======================================================================
        if ~exist('ischange', 'file')
            error('ischange not found — requires Signal Processing Toolbox R2017a+');
        end

        % Interpolate over any remaining NaNs (ischange cannot handle them)
        anom_sage = anom_use;
        xnan = isnan(anom_sage);
        if any(xnan)
            t_local = (1:n_v)';
            anom_sage(xnan) = interp1(t_local(~xnan), anom_sage(~xnan), ...
                                      t_local(xnan), 'linear', 'extrap');
            fprintf('[BIC-sage]  interpolated %d NaN(s) for ischange\n', sum(xnan));
        end

        max_cp = min(round(n_v/4 - 1), 10);   % SAGE cap: n/4-1, hard cap at 10
        max_cp = max(max_cp, 1);

        BIC_val      = nan(1, max_cp);
        Nchpts_found = zeros(1, max_cp);
        cp_local_all = cell(1, max_cp);
        best_BIC     = inf;
        best_k       = 0;
        cp_local     = [];

        % k=0 baseline — one linear segment
        NN     = (1:n_v)';
        p0     = polyfit(NN, anom_sage, 1);
        resid0 = anom_sage - polyval(p0, NN);
        R0     = sum(resid0.^2, 'omitmissing');
        K0     = 4;   % 1 segment × 2 params + 2
        BIC0   = log(R0/n_v + errorLim^2) + K0 * log(n_v) / n_v;

        for k = 1:max_cp
            [TF, S1, S2] = ischange(anom_sage, 'linear', 'MaxNumChanges', k);
            if sum(TF) == 0
                continue
            end

            % Reconstruct piecewise linear fit
            segline  = S1 .* NN + S2;
            myresids = anom_sage - segline;
            R        = sum(myresids.^2, 'omitmissing');

            n_cp_found      = sum(TF);
            Nchpts_found(k) = n_cp_found;
            K               = (n_cp_found + 1) * 2 + 2;
            BIC_val(k)      = log(R/n_v + errorLim^2) + K * log(n_v) / n_v;

            cp_local_all{k} = find(TF)';   % local indices into anom_use

            if BIC_val(k) < best_BIC
                best_BIC = BIC_val(k);
                best_k   = n_cp_found;
                cp_local = cp_local_all{k};
            end
        end

        % Check if k=0 (single linear segment) beats all changepoint models
        if BIC0 < best_BIC
            best_k   = 0;
            cp_local = [];
            fprintf('[BIC-sage]  k=0 (single linear segment) is optimal\n');
        end

        fprintf('[BIC-sage]  optimal changepoints: %d  (BIC=%.4f)\n', ...
            best_k, min([BIC0, BIC_val], [], 'omitmissing'));

    otherwise
        error('bic_method must be ''mean'' or ''sage''');
end

% Map local indices in anom_use back to full profile indices
cp_idx = has_data_idx(cp_local);
cp_dn  = dn_asc(cp_idx);

fprintf('Changepoint profile indices: '); fprintf('%d  ', cp_idx); fprintf('\n');

%% Drift correction: piecewise linear fit per segment (BGC-Argo §3.4.1, Eq. 8-9)
%
%  The CORRECTION time series is modelled as a segmented set of piecewise
%  discontinuous linear fits (Maurer et al. 2021), with each segment defined
%  by a node (breakpoint) at profile index i.
%
%  At node i (Eq. 8):
%    CORRECTION(i) = O(i)
%
%  At profile j within the segment starting at node i (Eq. 9):
%    CORRECTION(j) = O(i) + D(i) * (T(j) - T(i)) / 365
%
%  where:
%    O(i) = offset at node i          [pH]
%    D(i) = drift rate                [pH yr⁻¹]
%    T(i) = absolute time at node i   [days since deployment start]
%    T(j) = absolute time at profile j [days since deployment start]
%
%  O(i) and D(i) are estimated by fitting anomaly ~ O + D*(T-T_i)/365
%  within each segment, so the intercept p(2) = O(i) (correction at the
%  node exactly) and the slope p(1) = D(i).

% Time axis: Unix seconds → days since first profile
% data.time(:,1) = Unix start time of each dive segment [s since 1970-01-01]
t_days = (data.time(1:n_prof, 1) - data.time(1, 1)) / 86400;

seg_bounds = [1; cp_idx(:); n_asc];
n_segs     = numel(seg_bounds) - 1;
correction = nan(n_asc, 1);

% Pre-allocate correction matrix (one row per segment, per §3.4.1 Table)
seg_params = struct( ...
    'node',   num2cell(nan(n_segs, 1)), ...
    'gain',   num2cell(ones(n_segs, 1)), ...
    'offset', num2cell(nan(n_segs, 1)), ...
    'drift',  num2cell(nan(n_segs, 1)));   % [pH yr⁻¹]

for s = 1:n_segs
    si    = seg_bounds(s);       % profile index of node i (segment start)
    ei    = seg_bounds(s + 1);   % profile index of segment end
    seg   = si:ei;               % all profile indices in this segment
    use   = seg(has_data(seg));  % profiles with valid anomaly observations
    T_i   = t_days(si);          % T(i): absolute time at node i [days]

    seg_params(s).node = si;

    if numel(use) < 2
        % Too few obs — constant offset only (Eq. 8, D=0)
        off = nanmean(anomaly(use));
        seg_params(s).offset = off;
        seg_params(s).drift  = 0;
        correction(seg) = off;   % CORRECTION(j) = O(i) for all j
    else
        % Fit anomaly ~ O(i) + D(i)*(T(j)-T(i))/365
        % dt_yr(j) = (T(j) - T(i)) / 365  [years since node i, zero at node]
        dt_yr = (t_days(use) - T_i) / 365;
        p     = polyfit(dt_yr, anomaly(use), 1);  % p(1)=D(i), p(2)=O(i)

        seg_params(s).offset = p(2);   % O(i): correction at node  (Eq. 8)
        seg_params(s).drift  = p(1);   % D(i): drift rate [pH yr⁻¹]

        % Evaluate Eq. 9 at every profile j in this segment
        correction(seg) = p(2) + p(1) .* ((t_days(seg) - T_i) / 365);
    end
end

fprintf('\nCorrection matrix (BGC-Argo §3.4.1, Eq. 8-9):\n');
fprintf('  %6s  %5s  %+10s  %+14s\n', 'node(i)', 'gain', 'offset O(i)', 'drift D(i) [pH/yr]');
for s = 1:n_segs
    fprintf('  %6d  %5.1f  %+10.4f  %+14.4f\n', ...
        seg_params(s).node, seg_params(s).gain, ...
        seg_params(s).offset, seg_params(s).drift);
end

%% Calculate k0 from Vrse and ESPER reference pH
% Only valid when ref_mode = 'isopycnal' — Vrse, T, S, P are all averaged
% on the same isopycnal surface, ensuring consistent thermodynamic state.
% k0frompH signature: k0 = k0frompH(Vrse, P, T, S, pH_ref, k2, Pcoefs)
% k2 and Pcoefs must be loaded from your sensor calibration file before this.
% e.g.: load('data/sensor_cal.mat');   % provides k2, Pcoefs
calfile = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data/ph_cal_locness_corrected.csv';
opts = delimitedTextImportOptions("NumVariables", 11);
% Specify range and delimiter
opts.DataLines = [2, Inf];
opts.Delimiter = ",";
% Specify column names and types
opts.VariableNames = ["Mission", "FETSN", "k0", "k2", "fp_k0", "fp_k1", "fp_k2", "fp_k3", "fp_k4", "fp_k5", "fp_k6"];
opts.VariableTypes = ["string", "string", "double", "double", "double", "double", "double", "double", "double", "double", "double"];
% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";
% Specify variable properties
opts = setvaropts(opts, "FETSN", "WhitespaceRule", "preserve");
opts = setvaropts(opts, "FETSN", "EmptyFieldRule", "auto");
ph_cal = readtable(calfile,opts);
missions = ph_cal{:,1};
imission = find(strcmp(missions,mission));
data.cal.ph = true;
k0 = ph_cal{imission,3};
k2 = ph_cal{imission,4};
Pcoefs = ph_cal{imission,6:11}';

if strcmp(ref_mode, 'isopycnal')

    % Per-profile scalars at the deepest reference isopycnal (ndepths level)
    VRS_ref  = VRS_iso{ndepths}(:);      % Vrse averaged at ref isopycnal
    T_ref_k0 = t_iso_ph{ndepths}(:);    % T from data.ph at ref isopycnal
    S_ref_k0 = s_iso_ph{ndepths}(:);    % S from data.ph at ref isopycnal
    P_ref_k0 = p_iso_ph{ndepths}(:);    % P from data.ph at ref isopycnal
    pH_ref   = ESPER_iso{ndepths}(:);   % ESPER pH at ref isopycnal

    k0_vec = nan(n_prof, 1);

    for ii = 1:n_prof
        if any(isnan([VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), ...
                      S_ref_k0(ii), pH_ref(ii)]))
            continue
        end
        k0_vec(ii) = k0frompH(VRS_ref(ii), P_ref_k0(ii), T_ref_k0(ii), ...
                               S_ref_k0(ii), pH_ref(ii), k2, Pcoefs);
    end

    data.ESPER.k0 = k0_vec;
    fprintf('k0 computed for %d / %d profiles\n', sum(isfinite(k0_vec)), n_prof);

    % --- Diagnostic plot ---
    figure; hold on
    plot(dn_asc, k0_vec, 'k.', 'MarkerSize', 34)
    for kk = 1:numel(cp_dn)
        xline(cp_dn(kk), 'r--', 'LineWidth', 1.2)
    end
    yline(nanmean(k0_vec), 'r--', 'LineWidth', 2)
    text(10, nanmean(k0_vec)+2e-4, sprintf('mean k_0 = %.6f', nanmean(k0_vec)),'fontsize',16)
    xlabel('Dive number'); ylabel('k_0 [V]')
    title(sprintf('k_0 at \\sigma=%.4f', ref_sigma(ndepths)))
    grid on

else
    fprintf('k0 calculation skipped — ref_mode is ''%s'', not ''isopycnal''\n', ref_mode);
end
%% Apply correction to full profiles by recalculating pH from Vrse with k0
%
%  When ref_mode = 'isopycnal', two options controlled by k0_mode:
%
%    'perprofile' — interpolate k0 timeseries, apply each profile's own k0.
%                  Captures temporal drift in sensor reference potential.
%
%    'mean'       — use a single mean k0 (nanmean of valid k0_vec) for all
%                  profiles. Appropriate when k0 is stable and you want a
%                  single best-estimate calibration applied uniformly.
%
%  When ref_mode = 'depth' or 'snorm':
%    Falls back to the BGC-Argo TCOR scalar correction (Eq. 6-7).
%
%  k2 and Pcoefs must be loaded from your sensor calibration file.

k0_mode = 'perprofile';   % <-- switch here: 'perprofile' or 'mean'

ph_corrected  = cell(n_prof, 1);
ph_free_store = cell(n_prof, 1);   % phfree output from phcalc (isopycnal only)

if strcmp(ref_mode, 'isopycnal')

    valid_k0 = find(isfinite(k0_vec));
    if isempty(valid_k0)
        error('k0_vec is all NaN — cannot recalculate pH. Check isopycnal window and k0frompH inputs.');
    end

    switch k0_mode

        case 'perprofile'
            % Interpolate k0 timeseries over profiles that didn't reach the
            % reference isopycnal (hold-first before first valid, linear elsewhere)
            k0_filled = k0_vec;
            k0_filled(1:valid_k0(1)-1) = k0_vec(valid_k0(1));   % hold-first
            all_idx   = (1:n_prof)';
            k0_filled = interp1(all_idx(isfinite(k0_filled)), k0_filled(isfinite(k0_filled)), ...
                                all_idx, 'linear', 'extrap');
            fprintf('k0 [per-profile]: %d missing profiles filled by interpolation/hold-first\n', ...
                n_prof - numel(valid_k0));

        case 'mean'
            k0_mean   = nanmean(k0_vec);
            k0_filled = repmat(k0_mean, n_prof, 1);
            fprintf('k0 [mean]: k0 = %.6f V applied to all %d profiles\n', k0_mean, n_prof);

        otherwise
            error('k0_mode must be ''perprofile'' or ''mean''');
    end

    % Recalculate pH at every depth using the selected k0
    for ii = 1:n_prof
        Vrs_ii = data.ph.Vrse{ii}(:);
        P_ii   = data.ph.p{ii}(:);
        T_ii   = data.ph.t{ii}(:);
        S_ii   = data.ph.s{ii}(:);
        k0_ii  = k0_filled(ii);

        if isnan(k0_ii)
            ph_corrected{ii}  = data.ph.ph{ii}(:);
            ph_free_store{ii} = nan(size(Vrs_ii));
            continue
        end

        [phfree_ii, phtot_ii] = phcalc(Vrs_ii, P_ii, T_ii, S_ii, k0_ii, k2, Pcoefs);
        ph_corrected{ii}  = phtot_ii;
        ph_free_store{ii} = phfree_ii;
    end

    fprintf('pH recalculated from Vrse + k0 (%s) for %d profiles\n', k0_mode, n_prof);

else
    % ---- Fallback: BGC-Argo TCOR scalar correction (Eq. 6-7) --------------
    %  Used when ref_mode is 'depth' or 'snorm' (k0 not computed).

    gain = 1.0;

    % Extract per-profile reference temperature for TCOR pivot
    T_ref = nan(n_prof, 1);
    for ii = 1:n_prof
        switch ref_mode
            case {'depth', 'snorm'}
                iref = data.ph.depth{ii} >= ref_depth_min & ...
                       data.ph.depth{ii} <= ref_depth_max & ...
                       data.ph.phase{ii} == 0;
        end
        if any(iref) && any(isfinite(data.ph.t{ii}(iref)))
            T_ref(ii) = mean(data.ph.t{ii}(iref), 'omitmissing');
        end
    end

    valid_tref  = find(isfinite(T_ref));
    first_valid = valid_tref(1);
    T_ref(1:first_valid-1) = T_ref(first_valid);
    all_idx = (1:n_prof)';
    T_ref = interp1(all_idx(isfinite(T_ref)), T_ref(isfinite(T_ref)), ...
                    all_idx, 'linear', 'extrap');
    fprintf('T_ref: %d missing profiles filled\n', n_prof - numel(valid_tref));

    for ii = 1:n_prof
        raw_ph  = data.ph.ph{ii}(:);
        temp_z  = data.ph.t{ii}(:);
        corr_ii = correction(ii);
        Tref_ii = T_ref(ii);

        if isnan(corr_ii)
            ph_corrected{ii} = raw_ph;
            continue
        end

        TCOR = (Tref_ii + 273.15) ./ (temp_z + 273.15);
        TCOR(~isfinite(TCOR) | TCOR < 0.9 | TCOR > 1.1) = NaN;
        ph_corrected{ii} = (raw_ph - corr_ii .* TCOR) ./ gain;
    end

    fprintf('pH corrected via TCOR scalar method (ref_mode = ''%s'')\n', ref_mode);
end

% ---- Corrected reference scalar for diagnostics -------------------------
% Scalar form (ph_meas_ref - correction) is used for RMS regardless of method,
% since the correction was fit to this quantity and it avoids losing profiles
% that don't reach the reference depth/isopycnal.
ph_corr_ref = ph_meas_ref - correction;

resid    = ph_corr_ref - ph_esper_ref;
rms_post = sqrt(nanmean(resid(has_data).^2));

fprintf('\n--- Correction summary ---\n');
fprintf('Pre-correction:  bias = %+.4f  RMS = %.4f\n', ...
    nanmean(anomaly(has_data)), sqrt(nanmean(anomaly(has_data).^2)));
fprintf('Post-correction: bias = %+.4f  RMS = %.4f\n', ...
    nanmean(resid(has_data)), rms_post);

%% ---- Plotting ----
cmap = lines(n_segs);

figure('Position', [50 50 1400 900]);
sgtitle({'pH Reference Anomaly Spray Glider 209', ...
         sprintf('BGC-Argo protocol | ref: %s | BIC-%s: %d changepoint(s)', ...
                 ref_str, bic_method, best_k)}, ...
        'FontSize', 23, 'FontWeight', 'bold');

% ---- Plot 1: Measured and ESPER reference pH ----------------------------
ax1 = subplot(2, 2, 1);  hold on;
plot(dn_asc,           ph_meas_ref,            'bo', 'MarkerSize', 7);
plot(dn_asc(has_data), ph_esper_ref(has_data), 'ro', 'MarkerSize', 7);
for k = 1:numel(cp_dn)
    xline(cp_dn(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('pH_{total}');
title(sprintf('(1) Measured vs ESPER reference pH  [%s]', ref_str));
legend({'pH_{meas}', 'pH_{ESPER}'}, 'Location', 'best');
grid on;

% ---- Plot 2: Reference anomaly and drift fit ----------------------------
ax2 = subplot(2, 2, 2);  hold on;
plot(dn_asc(has_data), anomaly(has_data), 'ko', 'MarkerSize', 7);
yline(0, 'k:', 'LineWidth', 1);
for s = 1:n_segs
    si  = seg_bounds(s);  ei = seg_bounds(s + 1);
    seg = si:ei;
    use = seg(has_data(seg));
    if ~isempty(use)
        plot(dn_asc(seg), correction(seg), '-', ...
             'Color', cmap(s, :), 'LineWidth', 2);
    end
end
for k = 1:numel(cp_dn)
    xline(cp_dn(k), 'k--', 'LineWidth', 1.2);
end
xlabel('Dive number');  ylabel('\DeltapH  (meas - ESPER)');
title(sprintf('(2) Reference anomaly + drift fit  [%s]', ref_str));
grid on;

% ---- Plot 3: Corrected pH alongside ESPER reference --------------------
ax3 = subplot(2, 2, 3);  hold on;
plot(dn_asc,           ph_corr_ref,            'bo', 'MarkerSize', 7);
plot(dn_asc(has_data), ph_esper_ref(has_data), 'ro', 'MarkerSize', 7);
for k = 1:numel(cp_dn)
    xline(cp_dn(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('pH_{total}');
title(sprintf('(3) Corrected pH vs ESPER reference  [%s]', ref_str));
legend({'pH_{corrected}', 'pH_{ESPER}'}, 'Location', 'best');
grid on;

% ---- Plot 4: Post-correction residuals ----------------------------------
ax4 = subplot(2, 2, 4);  hold on;
plot(dn_asc(has_data), resid(has_data), 'ko', 'MarkerSize', 7, 'HandleVisibility', 'off');
yline(0,          'k:',  'LineWidth', 1, 'HandleVisibility', 'off');
yline( rms_post,  'r--', 'LineWidth', 1, ...
       'DisplayName', sprintf('+/-RMS = %.4f', rms_post));
yline(-rms_post,  'r--', 'LineWidth', 1, 'HandleVisibility', 'off');
for k = 1:numel(cp_dn)
    xline(cp_dn(k), 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
xlabel('Dive number');  ylabel('\DeltapH  (corr - ESPER)');
title(sprintf('(4) Residuals  [%s]  |  RMS = %.4f', ...
              ref_str, rms_post));
legend('Location', 'best');
grid on;

linkaxes([ax1 ax2 ax3 ax4], 'x');
set(ax1, 'FontSize', 16);
set(ax2, 'FontSize', 16);
set(ax3, 'FontSize', 16);
set(ax4, 'FontSize', 16);


%% Store results in data.ESPER
data.ESPER.pH_meas_ref   = ph_meas_ref;    % per-profile ref pH (measured)
data.ESPER.pH_ESPER_ref  = ph_esper_ref;   % per-profile ref pH (ESPER)
data.ESPER.bias          = anomaly;        % pre-correction anomaly (Eq. 5)
data.ESPER.correction    = correction;     % modelled CORRECTION(j) (Eq. 9)
data.ph.pH_corrected     = ph_corrected;   % full profiles, corrected phtot
data.ph.pH_free          = ph_free_store;  % phfree from phcalc (isopycnal mode only)
data.ESPER.pH_corr_ref   = ph_corr_ref;    % corrected reference scalar
data.ESPER.residual      = resid;          % post-correction residual
data.ESPER.rms_post      = rms_post;
data.ESPER.cp_divenum    = cp_dn;
data.ESPER.BIC_vals      = BIC_val;
data.ESPER.seg_params    = seg_params;     % correction matrix (node, gain, O, D)
if strcmp(ref_mode, 'isopycnal')
    data.ph.k0        = k0_vec;         % per-profile k0 at ref isopycnal [V]
    data.ph.k0_filled = k0_filled;      % k0 after interpolation/hold-first
    data.ph.k0_mode   = k0_mode;        % 'perprofile' or 'mean'
else
    data.ESPER.T_ref     = T_ref;          % TEMPQCdepth per profile (TCOR method)
    data.ESPER.gain      = gain;           % GAIN (TCOR method)
end

fprintf('\nResults stored in data.ESPER\n');

%% plot deep bottle samples over this
load('./data/bottles.mat') % from 'LOC02_Bottles_Combined'

% Apply QA/QC flags
bottles.Spec_pH(bottles.Spec_pH_Flag ~=2) = NaN;
bottles.TA(bottles.TA_Flag ~=2) = NaN;
bottles.DIC(bottles.DIC_Flag ~=2) = NaN;

% convert spec pH to in situ
run specpH_to_insitu.m

%% Find nearest profile in time to that deep cast (must reach > 200 m)
d = bottles.Depth > ref_depth_min;
dn = mean(bottles.Datetime_UTC(d));
dn = posixtime(dn);

% Find which glider profiles reach > 200 m depth
max_depth = cellfun(@(x) max([x(:); -Inf], [], 'omitmissing'), data.ph.depth);
is_deep   = max_depth > ref_depth_min;

% Find nearest in time among deep profiles only
t_diff           = abs(data.time(:, 2) - dn);
t_diff(~is_deep) = Inf;
[off, i]         = min(t_diff);

% Sanity check
fprintf('Bottle cast mean time:  %s\n', char(mean(bottles.Datetime_UTC(d))));
fprintf('Nearest deep profile:   %s  (profile %d, %.1f h offset)\n', ...
    char(datetime(data.time(i,2), 'ConvertFrom', 'posixtime')), i, off/3600);
fprintf('Max depth of profile %d: %.1f m\n', i, max_depth(i));

%% Evaluate impact of correction
phase_all = data.ph.phase{i}(:);
depth_all = data.ph.depth{i}(:);

% ---- Raw (uncorrected) ----
ph_raw = data.ph.ph{i}(:);

ph_raw_dive = ph_raw(phase_all == 1);   dep_raw_dive = depth_all(phase_all == 1);
ph_raw_asc  = ph_raw(phase_all == 0);   dep_raw_asc  = depth_all(phase_all == 0);

vd = isfinite(dep_raw_dive) & isfinite(ph_raw_dive);
va = isfinite(dep_raw_asc)  & isfinite(ph_raw_asc);
dep_raw_dive = dep_raw_dive(vd);  ph_raw_dive = ph_raw_dive(vd);
dep_raw_asc  = dep_raw_asc(va);   ph_raw_asc  = ph_raw_asc(va);
[dep_raw_dive, si] = sort(dep_raw_dive);  ph_raw_dive = ph_raw_dive(si);
[dep_raw_asc,  si] = sort(dep_raw_asc);   ph_raw_asc  = ph_raw_asc(si);

% Remove duplicate depths (keep first occurrence after sort)
[dep_raw_dive, ui] = unique(dep_raw_dive);  ph_raw_dive = ph_raw_dive(ui);
[dep_raw_asc,  ui] = unique(dep_raw_asc);   ph_raw_asc  = ph_raw_asc(ui);

dep_common_raw = linspace(max([min(dep_raw_dive), min(dep_raw_asc)]), ...
                          min([max(dep_raw_dive), max(dep_raw_asc)]), 200)';
ph_raw_dive_i = interp1(dep_raw_dive, ph_raw_dive, dep_common_raw, 'linear', NaN);
ph_raw_asc_i  = interp1(dep_raw_asc,  ph_raw_asc,  dep_common_raw, 'linear', NaN);
ph_diff_raw   = ph_raw_dive_i - ph_raw_asc_i;

% ---- Corrected ----
ph_corr = data.ph.pH_corrected{i}(:);

ph_corr_dive = ph_corr(phase_all == 1);   dep_corr_dive = depth_all(phase_all == 1);
ph_corr_asc  = ph_corr(phase_all == 0);   dep_corr_asc  = depth_all(phase_all == 0);

vd = isfinite(dep_corr_dive) & isfinite(ph_corr_dive);
va = isfinite(dep_corr_asc)  & isfinite(ph_corr_asc);
dep_corr_dive = dep_corr_dive(vd);  ph_corr_dive = ph_corr_dive(vd);
dep_corr_asc  = dep_corr_asc(va);   ph_corr_asc  = ph_corr_asc(va);
[dep_corr_dive, si] = sort(dep_corr_dive);  ph_corr_dive = ph_corr_dive(si);
[dep_corr_asc,  si] = sort(dep_corr_asc);   ph_corr_asc  = ph_corr_asc(si);
[dep_corr_dive, ui] = unique(dep_corr_dive); ph_corr_dive = ph_corr_dive(ui);
[dep_corr_asc,  ui] = unique(dep_corr_asc);  ph_corr_asc  = ph_corr_asc(ui);

dep_common_corr = linspace(max([min(dep_corr_dive), min(dep_corr_asc)]), ...
                           min([max(dep_corr_dive), max(dep_corr_asc)]), 200)';
ph_corr_dive_i = interp1(dep_corr_dive, ph_corr_dive, dep_common_corr, 'linear', NaN);
ph_corr_asc_i  = interp1(dep_corr_asc,  ph_corr_asc,  dep_common_corr, 'linear', NaN);
ph_diff_corr   = ph_corr_dive_i - ph_corr_asc_i;

% ---- ESPER reference ----
ph_esp = data.ESPER.ph_adjusted{i}(:);

ph_esp_dive = ph_esp(phase_all == 1);   dep_esp_dive = depth_all(phase_all == 1);
ph_esp_asc  = ph_esp(phase_all == 0);   dep_esp_asc  = depth_all(phase_all == 0);

vd = isfinite(dep_esp_dive) & isfinite(ph_esp_dive);
va = isfinite(dep_esp_asc)  & isfinite(ph_esp_asc);
dep_esp_dive = dep_esp_dive(vd);  ph_esp_dive = ph_esp_dive(vd);
dep_esp_asc  = dep_esp_asc(va);   ph_esp_asc  = ph_esp_asc(va);
[dep_esp_dive, si] = sort(dep_esp_dive);  ph_esp_dive = ph_esp_dive(si);
[dep_esp_asc,  si] = sort(dep_esp_asc);   ph_esp_asc  = ph_esp_asc(si);
[dep_esp_dive, ui] = unique(dep_esp_dive); ph_esp_dive = ph_esp_dive(ui);
[dep_esp_asc,  ui] = unique(dep_esp_asc);  ph_esp_asc  = ph_esp_asc(ui);

dep_common_esp = linspace(max([min(dep_esp_dive), min(dep_esp_asc)]), ...
                          min([max(dep_esp_dive), max(dep_esp_asc)]), 200)';
ph_esp_dive_i = interp1(dep_esp_dive, ph_esp_dive, dep_common_esp, 'linear', NaN);
ph_esp_asc_i  = interp1(dep_esp_asc,  ph_esp_asc,  dep_common_esp, 'linear', NaN);
ph_diff_esp   = ph_esp_dive_i - ph_esp_asc_i;

% ---- Correction magnitude vs depth ----
dep_both = linspace(max([min(dep_raw_dive); min(dep_raw_asc); ...
                         min(dep_corr_dive); min(dep_corr_asc)]), ...
                    min([max(dep_raw_dive); max(dep_raw_asc); ...
                         max(dep_corr_dive); max(dep_corr_asc)]), 200)';
raw_asc_both  = interp1(dep_raw_asc,  ph_raw_asc,  dep_both, 'linear', NaN);
corr_asc_both = interp1(dep_corr_asc, ph_corr_asc, dep_both, 'linear', NaN);
correction_profile = corr_asc_both - raw_asc_both;   % should vary with TCOR

%%
figure(46); clf
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- Panel 1: raw vs corrected profiles + ESPER ----------
ax1 = nexttile; hold on
scatter(ax1, bottles.pH_insitu, bottles.Depth, 106, '+', 'linewidth', 2, 'DisplayName', 'Bottles')
plot(ph_raw_dive,  dep_raw_dive,  '.', 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');
plot(ph_raw_asc,   dep_raw_asc,   '-', 'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw');
plot(ph_corr_dive, dep_corr_dive, 'b.', 'HandleVisibility', 'off');
plot(ph_corr_asc,  dep_corr_asc,  'b-', 'DisplayName', 'Corrected');
plot(ph_esp_dive,  dep_esp_dive,  'r.', 'HandleVisibility', 'off');
plot(ph_esp_asc,   dep_esp_asc,   'r-', 'DisplayName', 'ESPER');
axis ij
xlabel('pH'); ylabel('Depth [m]');
title(sprintf('Dive %d — profiles', i));
legend('Location', 'best'); grid on

% ---- Panel 2: dive-ascent hysteresis before and after correction --------
ax2 = nexttile; hold on
plot(ph_diff_raw,  dep_common_raw,  '-',  'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, 'DisplayName', 'Raw');
plot(ph_diff_corr, dep_common_corr, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Corrected');
plot(ph_diff_esp,  dep_common_esp,  'r-', 'LineWidth', 1.5, 'DisplayName', 'ESPER');
xline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
axis ij
xlabel('\DeltapH (dive - ascent)'); ylabel('Depth [m]');
title(sprintf('Dive %d — hysteresis', i));
legend('Location', 'best'); grid on

% ---- Panel 3: correction magnitude vs depth (TCOR effect) ---------------
ax3 = nexttile; hold on
plot(correction_profile, dep_both, 'k-', 'LineWidth', 1.5, 'DisplayName', 'corr profile');
xline(-correction(i), '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, ...
      'DisplayName', sprintf('offset = %.4f', -correction(i)));
axis ij
xlabel('\DeltapH (corrected - raw)'); ylabel('Depth [m]');
title(sprintf('Dive %d — correction vs depth', i));
legend('Location', 'best'); grid on

linkaxes([ax1 ax2 ax3], 'y');

%% Plot deep bottle samples vs nearest glider profile (8/13 cast)
figure(543); clf
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Filter bottles to the 8/13 deep cast
cast_date = datetime(2025, 8, 13,08,38,00);
d_bottle  = bottles.Depth > 10 & ...
            bottles.Datetime_UTC >= cast_date & ...
            bottles.Datetime_UTC <  cast_date + days(1);

% ---- Panel 1: oxygen ----
ax1 = nexttile; hold on
plot(data.ESPER.oxumolkg{i}, data.ESPER.depth{i}, 'r-', ...
    'DisplayName', sprintf('ESPER', i))

plot(data.dox.oxumolkg{i}, data.dox.depth{i}, 'b-', ...
    'DisplayName', sprintf('Glider dive %d', i))

scatter(bottles.doxy(d_bottle), bottles.Depth(d_bottle), 80, '+', ...
        'MarkerEdgeColor', [0.8500 0.3250 0.0980], 'LineWidth', 2, ...
        'DisplayName', 'bottles')
axis ij
xlabel('O_2 [\mumol kg^{-1}]'); ylabel('Depth [m]')
title('Oxygen')
legend('Location', 'best'); grid on

% ---- Panel 2: pH ----
ax2 = nexttile; hold on
asc = data.ph.phase{i} == 0;
plot(data.ph.ph{i}(asc),             data.ph.depth{i}(asc), '-',  'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw')
plot(data.ph.pH_corrected{i}(asc),   data.ph.depth{i}(asc), 'b-', 'DisplayName', 'Corrected')
plot(data.ESPER.ph_adjusted{i}(asc), data.ph.depth{i}(asc), 'r-', 'DisplayName', 'ESPER')
scatter(bottles.pH_insitu(d_bottle), bottles.Depth(d_bottle), 80, '+', ...
        'MarkerEdgeColor', [0.8500 0.3250 0.0980], 'LineWidth', 2, ...
        'DisplayName', 'bottles')

axis ij
xlabel('pH_{total}'); ylabel('Depth [m]')
title('pH')
legend('Location', 'best'); grid on

linkaxes([ax1 ax2], 'y')
sgtitle(sprintf('Glider dive %d vs bottles 8/13  (%.1f h offset)', i, off/3600), ...
        'FontSize', 18)

%%
run plotIsopycnals.m

%% apply lag
Ctd_Good = 0;
dt = 14 ; % lag in seconds

% determine if flash or sat data;
if isfield(data.eng,'psurf') % flash
    isflash = true;
else % sat
    isflash = false;
end

% version control
nop=length(data.qual.operator)+1;
data.qual.operator(nop).name='test';
data.qual.operator(nop).function='ph_sp2';
data.qual.operator(nop).params.calfile = 'updated k0';
data.qual.operator(nop).params.Ctd_Good = Ctd_Good;
data.qual.operator(nop).params.dt = dt;
data.qual.operator(nop).opentime=round(dn2ut(now));

ndive = length(data.ph.p);
data.ph.depth = cell(ndive,1);
data.qual.ph.ph = cell(ndive,1);

% time shift for flash
if isflash & dt ~= 0
    
    % Check if ph_sp2 has already been run, so that data.orig.ph exists.
    % Then save original data, or bring it forward to use in the calculation.
    if ~isfield(data.orig,'ph') % ph_sp2 has not previously been run
        data.orig.ph.time = data.ph.time;
        data.orig.ph.p = data.ph.p;
        % should phase be adjusted???-------------------------------------
    else % ph_sp2 has been run before
        data.ph.time = data.orig.ph.time;
        data.ph.p = data.orig.ph.p;
    end

    % shift time backwards by dt, get pressure by interpolation from CTD
    for n = 1:ndive
        if ~isempty(data.ph.time{n}) & ~isempty(data.ctd.time{n})
            data.ph.time{n} = data.ph.time{n}-dt;
            t = data.ctd.time{n};
            p = data.ctd.p{n}+data.eng.psurf(n); % psurf not yet applied to data.ph.p, so being consistent here
            [t,ii] = unique(t);
            p = p(ii);
            data.ph.p{n} = interp1(t,p,data.ph.time{n});
        end
    end

end

for n = 1:ndive
    % compute depth for pH
    if ~any(isnan(data.lat(n,:)))
        t = data.ph.time{n}+data.time(n,1);
        lat = interp1(data.time(n,:),data.lat(n,:),t);
    elseif any(~isnan(data.lat(n,:))) % then use the one good fix
        lat = mean(data.lat(n,:),'omitnan');
    else
        lat = NaN;
    end
    if isflash
        data.ph.p{n}=data.ph.p{n}-data.eng.psurf(n);
    end
    data.ph.depth{n}=sw_dpth(data.ph.p{n},lat);

    % initialize qc field
    data.qual.ph.ph{n}=Ctd_Good*ones(size(data.ph.time{n}));
end

%write what is happening
fprintf(1,'pH %s %f %f\n',mission,nanmean(k0_vec),k2);

data.qual.operator(nop).params.k0 = nanmean(k0_vec);
data.qual.operator(nop).params.k2 = k2;
data.qual.operator(nop).params.Pcoefs = Pcoefs;

% interpolate t,s to p of pressure and compute ph
data.ph.ph_lag = cell(ndive,1);
for n = 1:ndive

    if ~isempty(data.ph.Vrse{n})

        [~,iuse] = unique(data.ctd.time{n});
        if length(iuse)>1
            ss = interp1(data.ctd.time{n}(iuse),data.ctd.s{n}(iuse),data.ph.time{n},'linear','extrap'); % interpolate in time rather than pressure since time is monotonic
            tt = interp1(data.ctd.time{n}(iuse),data.ctd.t{n}(iuse),data.ph.time{n},'linear','extrap');

            [~,data.ph.ph_lag{n}] = phcalc(data.ph.Vrse{n},data.ph.p{n},tt,ss,nanmean(k0_vec),k2,Pcoefs);

        else
            data.ph.ph{n} = nan(size(data.ph.Vrse{n}));
        end

    end

end

% version control
data.qual.operator(nop).closetime=round(dn2ut(now));
%%
% --- Side figure: dive (phase=1) vs ascent (phase=0) pH difference ---
i = 310;

% ---- Lag-corrected data ----
ph_all    = data.ph.ph_lag{i}(:);
depth_all = data.ph.depth{i}(:);
phase_all = data.ph.phase{i}(:);

ph_dive = ph_all(phase_all == 1);
dep_dive = depth_all(phase_all == 1);
ph_asc  = ph_all(phase_all == 0);
dep_asc = depth_all(phase_all == 0);

valid_dive = isfinite(dep_dive) & isfinite(ph_dive);
valid_asc  = isfinite(dep_asc)  & isfinite(ph_asc);
dep_dive = dep_dive(valid_dive);  ph_dive = ph_dive(valid_dive);
dep_asc  = dep_asc(valid_asc);   ph_asc  = ph_asc(valid_asc);

[dep_dive, si] = sort(dep_dive);  ph_dive = ph_dive(si);
[dep_asc,  si] = sort(dep_asc);   ph_asc  = ph_asc(si);

dep_common = linspace(max([min(dep_dive), min(dep_asc)]), ...
                      min([max(dep_dive), max(dep_asc)]), 200)';
ph_dive_interp = interp1(dep_dive, ph_dive, dep_common, 'linear', NaN);
ph_asc_interp  = interp1(dep_asc,  ph_asc,  dep_common, 'linear', NaN);
ph_diff = ph_dive_interp - ph_asc_interp;

% ---- Original (uncorrected) data ----
ph_all_orig    = data.ph.pH_corrected{i}(:);
depth_all_orig = data.ph.depth{i}(:);
phase_all_orig = data.ph.phase{i}(:);

ph_dive_orig = ph_all_orig(phase_all_orig == 1);
dep_dive_orig = depth_all_orig(phase_all_orig == 1);
ph_asc_orig  = ph_all_orig(phase_all_orig == 0);
dep_asc_orig = depth_all_orig(phase_all_orig == 0);

valid_dive_orig = isfinite(dep_dive_orig) & isfinite(ph_dive_orig);
valid_asc_orig  = isfinite(dep_asc_orig)  & isfinite(ph_asc_orig);
dep_dive_orig = dep_dive_orig(valid_dive_orig);  ph_dive_orig = ph_dive_orig(valid_dive_orig);
dep_asc_orig  = dep_asc_orig(valid_asc_orig);    ph_asc_orig  = ph_asc_orig(valid_asc_orig);

[dep_dive_orig, si] = sort(dep_dive_orig);  ph_dive_orig = ph_dive_orig(si);
[dep_asc_orig,  si] = sort(dep_asc_orig);   ph_asc_orig  = ph_asc_orig(si);

dep_common_orig = linspace(max([min(dep_dive_orig), min(dep_asc_orig)]), ...
                           min([max(dep_dive_orig), max(dep_asc_orig)]), 200)';
ph_dive_interp_orig = interp1(dep_dive_orig, ph_dive_orig, dep_common_orig, 'linear', NaN);
ph_asc_interp_orig  = interp1(dep_asc_orig,  ph_asc_orig,  dep_common_orig, 'linear', NaN);
ph_diff_orig = ph_dive_interp_orig - ph_asc_interp_orig;

%%
figure(46); clf
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Left panel: dive and ascent profiles overlaid
ax1 = nexttile;
scatter(ax1, bottles.pH_insitu, bottles.Depth, 106, '+k', 'linewidth', 2, 'DisplayName', 'Bottles'); hold on
plot(data.ph.ph{i}(:), data.ph.depth{i}(:), '.', 'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw'); 
plot(data.ph.pH_corrected{i}(:), data.ph.depth{i}(:), '.', 'Color', [0.4 0.4 0.4], 'DisplayName', 'k0 corr');
plot(ph_dive, dep_dive, 'b.', 'DisplayName', 'Dive (phase=1)');
plot(ph_asc,  dep_asc,  'r.', 'DisplayName', 'Ascent (phase=0)');
axis ij
xlabel('pH'); ylabel('Depth [m]');
title(sprintf('Dive %d — pH profiles', i));
legend('Location', 'best');
grid on

% Right panel: dive minus ascent difference
ax2 = nexttile;
plot(ph_diff_orig, dep_common_orig, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, 'DisplayName', 'Original'); hold on
plot(ph_diff,      dep_common,      'k-', 'LineWidth', 1.5, 'DisplayName', sprintf('Lag = %ds', lag_in_seconds));
xline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
axis ij
xlabel('\DeltapH (dive - ascent)'); ylabel('Depth [m]');
title(sprintf('Dive %d — pH hysteresis', i));
legend('Location', 'best');
grid on

linkaxes([ax1 ax2], 'y');