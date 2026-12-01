function glider_matchup_viewer()
%GLIDER_MATCHUP_VIEWER  Interactive viewer for matched glider profile pairs
%
%   Plots profiles for matched dives, colored by descent/ascent, plus a
%   third panel showing glider1 ascent minus glider2 ascent, for one of:
%     O2 (umol/kg), O2 (% sat)   -- from bindata (fixed 150-bin depth grid)
%     pH                         -- data.ph.pH_corrected (NOT raw bindata.ph)
%     ESPER pH                   -- data.ESPER.ph_corrected
%     Temperature, Salinity      -- data.ESPER.t / data.ESPER.s (the S/T
%                                   ESPER itself was evaluated at)
%
%   GLIDER PAIR: the dropdown lists all 4 matchup files (s210 vs s209,
%   s210 vs 069, s209 vs 069, and the pH top-10 pre-dive-224 s210-vs-s209
%   subset), and any of them can be used with ANY variable -- e.g. you can
%   view Temperature or O2 on the same 10 matched dives the pH top-10 file
%   picks out, not just pH itself. Nothing auto-locks the pair to the
%   variable.
%
%   Y-AXIS TOGGLE: Depth (default) or Sigma0 (potential density anomaly).
%   For bindata this swaps in bindata.sigma (a per-dive-segment matrix,
%   same shape as bindata.ph/oxumolkg -- NOT a shared vector like
%   bindata.depth is). For the ph/ESPER cell-array source this swaps in
%   data.ph.sigma0{n} (always from data.ph, same as depth/phase, even
%   when the plotted VALUE itself is data.ESPER.*).
%
%   Panels 1 and 2 (the two glider profile panels) have their axes linked
%   (linkaxes, 'xy') so zooming/panning one view moves the other in sync
%   -- re-asserted after every redraw since cla('reset') can in principle
%   drop a link.
%
%   A "Summary (all matches)" button produces a separate 3-panel figure for
%   every matchup row currently listed (not just the one row selected):
%   panel 1 = every glider1 ascent profile (thin, colored by match number
%   from one shared colormap) + its mean (bold) +/- std (dashed, toggle
%   checkbox); panel 2 = the same for glider2; panel 3 = glider1-mean minus
%   glider2-mean, with overall bias/RMSE in the title. A profile's color is
%   the same match number in both panel 1 and panel 2, so a pair is easy to
%   trace across the two panels. Respects the current Y-axis toggle too.
%
%   TWO DATA REPRESENTATIONS, TWO PHASE CONVENTIONS:
%   bindata (O2 fields, raw pH) uses phase==0 -> Descent, phase==1 ->
%   Ascent, on a shared 150-bin depth grid per dive (see style_ax/
%   plot_profile/get_ascent, unchanged from before).
%   data.ph / data.ESPER (pH_corrected, ESPER pH, T, S) use this repo's
%   OTHER, separately-established convention: phase == -1 (surface/skip),
%   0 (ascent), 1 (descent) -- the OPPOSITE of bindata's 0/1 meaning --
%   on each profile's own irregular sample depths (see plot_profile_cell/
%   get_ascent_cell, which normalize labels to match bindata's Ascent/
%   Descent wording so the two feel consistent in the UI, without ever
%   conflating the two conventions' numeric values).
%
%   SETUP: set DATA_DIR to the folder containing your .mat files. Hardcoded
%   by default; uncomment the uigetdir line below instead when sharing this
%   with colleagues who won't have this exact path.

DATA_DIR = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';

% % -- Uncomment to prompt for the data folder instead of hardcoding it --
% DATA_DIR = uigetdir(pwd, 'Select the LOCNESS data folder');
% if isequal(DATA_DIR, 0)
%     error('No folder selected -- aborting.');
% end

% ── glider bindata .mat files ────────────────────────────────────────────
MAT = struct( ...
    's210', fullfile(DATA_DIR, '2508021001_LocNESS.mat'), ...
    's209', fullfile(DATA_DIR, '2507020902_LocNESS.mat'), ...
    'g069', fullfile(DATA_DIR, '25706901_LocNESS.mat')  );

% ── matchup .mat files ───────────────────────────────────────────────────
MFILES = { ...
    fullfile(DATA_DIR, 'matchups_s210_vs_s209.mat'), 's210 vs s209'; ...
    fullfile(DATA_DIR, 'matchups_s210_vs_g069.mat'), 's210 vs 069';  ...
    fullfile(DATA_DIR, 'matchups_s209_vs_g069.mat'), 's209 vs 069'   };

% ── pH-specific matchup: s210 pre-dive-224 top 10 vs s209 ───────────────
PH_PAIR = 's210 vs s209';
PH_FILE = fullfile(DATA_DIR, 'matchups_s210_pre224_vs_s209_top10.mat');

% ── load glider bindata + per-profile data struct ────────────────────────
fprintf('Loading glider .mat files...\n');
G = struct();
D = struct();
for fn = fieldnames(MAT)'
    gn = fn{1};
    fprintf('  %s\n', gn);
    tmp = load(MAT.(gn), 'bindata');
    G.(gn) = tmp.bindata;

    % Also load the per-profile `data` struct (cell arrays keyed by dive
    % number, matching bindata.divenumber 1:1) needed for pH_corrected /
    % ESPER pH / temperature / salinity / sigma0. Older files (e.g. g069)
    % may lack data.ph.pH_corrected / data.ESPER entirely -- handled
    % gracefully at plot time (plot_profile_cell / get_ascent_cell), not
    % here.
    try
        tmp2 = load(MAT.(gn), 'data');
        D.(gn) = tmp2.data;
    catch
        warning(['Could not load ''data'' struct from %s -- pH (corrected), ' ...
                 'ESPER pH, Temperature, and Salinity will show as ' ...
                 'unavailable for %s.'], MAT.(gn), gn);
        D.(gn) = [];
    end
end

% ── load matchup tables ──────────────────────────────────────────────────
% All matchup files -- the 3 regular ones AND the pH top-10 one -- go into
% ONE combined list, selectable from the same dropdown for every variable
% (O2/T/S/pH/ESPER pH alike). Nothing restricts which pair goes with which
% variable; pick whichever matchup set you want to look at.
fprintf('Loading matchup files...\n');
PAIRS = {};
for k = 1:size(MFILES,1)
    fpath = MFILES{k,1};
    if ~isfile(fpath), warning('Not found: %s', fpath); continue; end
    m = load(fpath);
    PAIRS{end+1} = struct( ...
        'times',   {cellstr(m.times)}, ...
        'dive1',   m.dive1(:), ...
        'dive2',   m.dive2(:), ...
        'dt_hr',   m.dt_hr(:), ...
        'dist_km', m.dist_km(:), ...
        'g1',      strtrim(m.g1), ...
        'g2',      strtrim(m.g2), ...
        'label',   MFILES{k,2} );
    fprintf('  %s: %d rows\n', MFILES{k,2}, numel(m.dive1));
end

% ── pH top-10 (s210 pre-dive-224 vs s209) -- appended as a normal pair ───
if isfile(PH_FILE)
    m = load(PH_FILE);
    PAIRS{end+1} = struct( ...
        'times',   {cellstr(m.times_s210)}, ...
        'dive1',   m.dive_s210(:), ...
        'dive2',   m.dive_s209(:), ...
        'dt_hr',   m.dt_hr(:), ...
        'dist_km', m.dist_km(:), ...
        'g1',      's210', ...
        'g2',      's209', ...
        'label',   [PH_PAIR ' (pH — pre-dive 224, top 10)'] );
    fprintf('  pH top-10: %d rows\n', numel(m.dive_s210));
else
    warning('pH top-10 file not found: %s', PH_FILE);
end

if isempty(PAIRS), error('No matchup files found in %s', DATA_DIR); end
pair_labels = cellfun(@(p) p.label, PAIRS, 'UniformOutput', false);

% ── build UI ─────────────────────────────────────────────────────────────
fig = uifigure('Name','Glider Matchup Viewer','Position',[60 60 1700 780]);

ctrl = uipanel(fig,'Position',[10 10 220 760], ...
    'Title','Controls','FontSize',13,'FontWeight','bold', ...
    'BackgroundColor',[0.91 0.91 0.95]);

uilabel(ctrl,'Position',[8 700 204 20],'Text','Variable:','FontWeight','bold','FontSize',11);
var_dd = uidropdown(ctrl,'Position',[8 672 204 28],'FontSize',11, ...
    'Items',{'O2 (umol/kg)','O2 (% sat)','pH','ESPER pH','Temperature','Salinity'}, ...
    'Value','O2 (umol/kg)');

uilabel(ctrl,'Position',[8 640 204 20],'Text','Glider pair:','FontWeight','bold','FontSize',11);
pair_dd = uidropdown(ctrl,'Position',[8 612 204 28],'FontSize',11, ...
    'Items',pair_labels,'Value',pair_labels{1});

uilabel(ctrl,'Position',[8 582 204 20],'Text','Y-axis:','FontWeight','bold','FontSize',11);
yaxis_dd = uidropdown(ctrl,'Position',[8 554 204 28],'FontSize',11, ...
    'Items',{'Depth','Sigma0'},'Value','Depth');

uilabel(ctrl,'Position',[8 524 204 20],'Text','Matchup:','FontWeight','bold','FontSize',11);
match_lb = uilistbox(ctrl,'Position',[8 345 204 179],'FontSize',10,'Multiselect','off');

summary_btn = uibutton(ctrl,'Position',[8 310 204 28],'Text','Summary (all matches)', ...
    'FontSize',11,'ButtonPushedFcn',@show_summary);

uilabel(ctrl,'Position',[8 285 204 20],'Text','Details:','FontWeight','bold','FontSize',11);
info_box = uitextarea(ctrl,'Position',[8 10 204 272],'Editable','off', ...
    'FontSize',10,'FontName','Courier New','BackgroundColor',[0.98 0.98 1.0]);

% three profile axes
ax1 = uiaxes(fig,'Position',[242  50 450 690]);
ax2 = uiaxes(fig,'Position',[708  50 450 690]);
ax3 = uiaxes(fig,'Position',[1174 50 490 690]);
style_ax(ax1); style_ax(ax2); style_ax(ax3);
linkaxes([ax1 ax2], 'xy');   % panels 1 & 2 (the two glider plots) move together

% ── helper: get active pair struct ───────────────────────────────────────
% Whichever pair is selected in the dropdown, for any variable -- O2/T/S/
% pH/ESPER pH can all use any of the 4 matchup lists, including the pH
% top-10 one.
    function P = active_pair()
        pidx = find(strcmp(pair_labels, pair_dd.Value), 1);
        P = PAIRS{pidx};
    end

% ── callbacks ────────────────────────────────────────────────────────────
    function populate_list(~,~)
        pidx = find(strcmp(pair_labels, pair_dd.Value), 1);
        if isempty(pidx), return; end
        P = active_pair();
        n = numel(P.dive1);
        items = cell(n,1);
        for ii = 1:n
            items{ii} = sprintf('%3d | %.3f km  %.2f hr  %s', ...
                ii, P.dist_km(ii), P.dt_hr(ii), P.times{ii});
        end
        match_lb.Items = items;
        match_lb.Value = items(1);
        update_plot();
    end

    function update_plot(~,~)
        pidx = find(strcmp(pair_labels, pair_dd.Value), 1);
        if isempty(pidx), return; end
        P = active_pair();
        if isempty(match_lb.Value), return; end
        row = find(strcmp(match_lb.Items, match_lb.Value), 1);
        if isempty(row), row = 1; end

        dive1 = P.dive1(row);
        dive2 = P.dive2(row);
        [vfield, vlab, source] = var_info(var_dd.Value);
        [yfield_bd, yfield_cell, ylab] = yaxis_info(yaxis_dd.Value);
        g1 = P.g1;  g2 = P.g2;
        g1_lbl = strrep(g1,'g','');
        g2_lbl = strrep(g2,'g','');

        if strcmp(source, 'bindata')
            plot_profile(ax1, G.(g1), dive1, vfield, vlab, ...
                sprintf('%s  —  dive %d', g1_lbl, dive1), yfield_bd, ylab);
            plot_profile(ax2, G.(g2), dive2, vfield, vlab, ...
                sprintf('%s  —  dive %d', g2_lbl, dive2), yfield_bd, ylab);
        else
            plot_profile_cell(ax1, D.(g1), dive1, vfield, source, vlab, ...
                sprintf('%s  —  dive %d', g1_lbl, dive1), yfield_cell, ylab);
            plot_profile_cell(ax2, D.(g2), dive2, vfield, source, vlab, ...
                sprintf('%s  —  dive %d', g2_lbl, dive2), yfield_cell, ylab);
        end
        linkaxes([ax1 ax2], 'xy');   % re-assert -- cla('reset') can drop it

        % difference plot (ascent only, either source)
        [dep, diffval] = get_diff_profile(G.(g1), G.(g2), D.(g1), D.(g2), ...
            dive1, dive2, vfield, source, yfield_bd, yfield_cell);
        plot_diff_vals(ax3, dep, diffval, vlab, ylab, ...
            sprintf('%s minus %s  (ascent)', g1_lbl, g2_lbl));

        info_box.Value = { ...
            sprintf('Pair:  %s', P.label), ...
            sprintf('Row:   %d / %d', row, numel(P.dive1)), ...
            '', ...
            sprintf('Time:  %s', P.times{row}), ...
            sprintf('Dive1: %d', dive1), ...
            sprintf('Dive2: %d', dive2), ...
            '', ...
            sprintf('Dist:  %.3f km', P.dist_km(row)), ...
            sprintf('Dt:    %.3f hr', P.dt_hr(row)) };
    end

    function show_summary(~,~)
        if isempty(match_lb.Items)
            return
        end
        P = active_pair();
        [vfield, vlab, source] = var_info(var_dd.Value);
        [yfield_bd, yfield_cell, ylab] = yaxis_info(yaxis_dd.Value);
        g1 = P.g1;  g2 = P.g2;
        g1_lbl = strrep(g1,'g','');
        g2_lbl = strrep(g2,'g','');

        n = numel(P.dive1);

        % Collect every individual ascent profile for each glider
        % separately (column ii always corresponds to matchup row ii for
        % BOTH gliders, even if one side is missing -- kept as an all-NaN
        % column -- so the two panels' colors stay in correspondence).
        dep1_all = cell(n,1); val1_all = cell(n,1);
        dep2_all = cell(n,1); val2_all = cell(n,1);
        for ii = 1:n
            [dep1_all{ii}, val1_all{ii}] = fetch_ascent_dispatch(G.(g1), D.(g1), P.dive1(ii), vfield, source, yfield_bd, yfield_cell);
            [dep2_all{ii}, val2_all{ii}] = fetch_ascent_dispatch(G.(g2), D.(g2), P.dive2(ii), vfield, source, yfield_bd, yfield_cell);
        end
        have1 = ~cellfun(@isempty, dep1_all);
        have2 = ~cellfun(@isempty, dep2_all);

        sfig = figure('Name', sprintf('Summary: %s vs %s (%s)', g1_lbl, g2_lbl, vlab), ...
            'Position',[100 80 1500 700]);

        if ~any(have1) || ~any(have2)
            ax = axes(sfig);
            text(ax,0.5,0.5,'No valid profiles for this pair/variable', ...
                'Units','normalized','HorizontalAlignment','center', ...
                'FontSize',14,'Color',[0.5 0.5 0.5]);
            title(ax, sprintf('%s vs %s  —  %s  (%s)', g1_lbl, g2_lbl, vlab, P.label), 'Interpreter','none');
            return
        end

        % Common 1-unit grid (m for depth, kg/m^3 for sigma0) spanning
        % every profile from either glider -- only for this summary view.
        dlo = min([cellfun(@(d) min(d,[],'omitnan'), dep1_all(have1)); ...
                   cellfun(@(d) min(d,[],'omitnan'), dep2_all(have2))]);
        dhi = max([cellfun(@(d) max(d,[],'omitnan'), dep1_all(have1)); ...
                   cellfun(@(d) max(d,[],'omitnan'), dep2_all(have2))]);
        if strcmp(yaxis_dd.Value, 'Sigma0')
            dgrid = (dlo:0.01:dhi)';   % finer step for a density axis
        else
            dgrid = (dlo:1:dhi)';
        end

        stack1 = nan(numel(dgrid), n);
        stack2 = nan(numel(dgrid), n);
        for ii = 1:n
            if have1(ii), stack1(:,ii) = interp_col(dep1_all{ii}, val1_all{ii}, dgrid); end
            if have2(ii), stack2(:,ii) = interp_col(dep2_all{ii}, val2_all{ii}, dgrid); end
        end

        mean1 = mean(stack1, 2, 'omitnan');  std1 = std(stack1, 0, 2, 'omitnan');
        mean2 = mean(stack2, 2, 'omitnan');  std2 = std(stack2, 0, 2, 'omitnan');
        mean_diff = mean1 - mean2;

        % One shared colormap/index -> match row ii is the SAME color in
        % both glider panels, so a profile is easy to trace across panels
        % while still reading as "one consistent color family" rather
        % than the default categorical color cycle.
        cmap = parula(n);

        tl = tiledlayout(sfig, 1, 3, 'TileSpacing','compact','Padding','compact');

        % NOTE: named sax1/sax2/sax3, NOT ax1/ax2/ax3 -- this is a nested
        % function sharing the outer function's workspace, and ax1/ax2/ax3
        % there are the main window's uiaxes. Reusing those names here
        % would silently overwrite them with this figure's axes and break
        % the main viewer as soon as this summary figure is closed.
        sax1 = nexttile(tl); hold(sax1,'on');
        for ii = 1:n
            if have1(ii)
                plot(sax1, stack1(:,ii), dgrid, '-', 'Color', cmap(ii,:), ...
                    'LineWidth', 0.9, 'HandleVisibility', 'off');
            end
        end
        plot(sax1, mean1, dgrid, 'k-', 'LineWidth', 3, 'DisplayName','Mean');
        h_std1 = plot(sax1, [mean1+std1, mean1-std1], [dgrid, dgrid], 'k--', ...
            'LineWidth', 1.3, 'HandleVisibility', 'off');
        set(sax1,'YDir','reverse'); grid(sax1,'on'); box(sax1,'on');
        xlabel(sax1, vlab,'FontSize',12); ylabel(sax1,ylab,'FontSize',12);
        title(sax1, sprintf('%s  (n=%d profiles)', g1_lbl, sum(have1)),'FontSize',13);
        legend(sax1,'Location','best','FontSize',10);

        sax2 = nexttile(tl); hold(sax2,'on');
        for ii = 1:n
            if have2(ii)
                plot(sax2, stack2(:,ii), dgrid, '-', 'Color', cmap(ii,:), ...
                    'LineWidth', 0.9, 'HandleVisibility', 'off');
            end
        end
        plot(sax2, mean2, dgrid, 'k-', 'LineWidth', 3, 'DisplayName','Mean');
        h_std2 = plot(sax2, [mean2+std2, mean2-std2], [dgrid, dgrid], 'k--', ...
            'LineWidth', 1.3, 'HandleVisibility', 'off');
        set(sax2,'YDir','reverse'); grid(sax2,'on'); box(sax2,'on');
        xlabel(sax2, vlab,'FontSize',12); ylabel(sax2,ylab,'FontSize',12);
        title(sax2, sprintf('%s  (n=%d profiles)', g2_lbl, sum(have2)),'FontSize',13);
        legend(sax2,'Location','best','FontSize',10);

        linkaxes([sax1 sax2], 'xy');

        sax3 = nexttile(tl); hold(sax3,'on');
        plot(sax3, [0 0], [dlo dhi], 'k:','LineWidth',1,'HandleVisibility','off');
        plot(sax3, mean_diff, dgrid, '-', 'Color',[0.75 0.15 0.15], ...
            'LineWidth', 2.5, 'DisplayName', sprintf('%s - %s', g1_lbl, g2_lbl));
        set(sax3,'YDir','reverse'); grid(sax3,'on'); box(sax3,'on');
        bias = mean(mean_diff, 'omitnan');
        rmse = sqrt(mean(mean_diff.^2, 'omitnan'));
        xlabel(sax3, ['\Delta' vlab],'FontSize',12); ylabel(sax3,ylab,'FontSize',12);
        title(sax3, sprintf('%s minus %s  (bias %+.4f, RMSE %.4f)', g1_lbl, g2_lbl, bias, rmse),'FontSize',13);
        legend(sax3,'Location','best','FontSize',10);

        linkaxes([sax1 sax2 sax3], 'y');
        title(tl, sprintf('%s  —  %d matched profiles (%s)', vlab, n, P.label), ...
            'Interpreter','none','FontSize',14,'FontWeight','bold');

        % Standard-deviation toggle, default shown
        std_handles = [h_std1(:); h_std2(:)];
        uicontrol(sfig, 'Style','checkbox', 'String','Show ± std (dashed)', ...
            'Units','normalized', 'Position',[0.01 0.01 0.22 0.04], ...
            'Value', 1, 'FontSize', 10, ...
            'Callback', @(src,~) set(std_handles, 'Visible', logical(src.Value)));
    end

var_dd.ValueChangedFcn   = @populate_list;
pair_dd.ValueChangedFcn  = @populate_list;
yaxis_dd.ValueChangedFcn = @(~,~) update_plot();
match_lb.ValueChangedFcn = @(~,~) update_plot();

populate_list();

end  % main

% ════════════════════════════════════════════════════════════════════════
% Variable lookup: field name, axis label, and data SOURCE.
%   'bindata' -> G.(glider).(field), fixed 150-bin depth grid, phase
%                0=Descent/1=Ascent (unchanged, original behavior)
%   'ph'      -> D.(glider).ph.(field), per-profile cell array, phase
%                -1=skip/0=ascent/1=descent (this repo's other convention)
%   'ESPER'   -> D.(glider).ESPER.(field), same grid/phase as 'ph' (ESPER
%                shares data.ph.depth/data.ph.phase by construction)
% ════════════════════════════════════════════════════════════════════════
function [field, label, source] = var_info(sel)
switch sel
    case 'O2 (umol/kg)', field = 'oxumolkg';    label = 'O_2 (\mumol kg^{-1})'; source = 'bindata';
    case 'O2 (% sat)',   field = 'ox';          label = 'O_2 (% sat)';         source = 'bindata';
    case 'pH',           field = 'pH_corrected'; label = 'pH (corrected)';     source = 'ph';
    case 'ESPER pH',     field = 'ph_corrected'; label = 'ESPER pH';           source = 'ESPER';
    case 'Temperature',  field = 't';            label = 'Temperature (\circC)'; source = 'ESPER';
    case 'Salinity',     field = 's';            label = 'Salinity (PSU)';     source = 'ESPER';
    otherwise,           field = 'oxumolkg';    label = 'O_2 (\mumol kg^{-1})'; source = 'bindata';
end
end

% ════════════════════════════════════════════════════════════════════════
% Y-axis lookup: field name to use for bindata sources, field name to use
% for the ph/ESPER cell-array source (always read off data.ph, matching
% how depth/phase are already always sourced from data.ph regardless of
% which struct the plotted VALUE itself comes from), and the axis label.
% ════════════════════════════════════════════════════════════════════════
function [field_bindata, field_cell, label] = yaxis_info(sel)
switch sel
    case 'Sigma0'
        field_bindata = 'sigma';   field_cell = 'sigma0';  label = '\sigma_0 (kg m^{-3})';
    otherwise   % 'Depth'
        field_bindata = 'depth';   field_cell = 'depth';   label = 'Depth (m)';
end
end

% ════════════════════════════════════════════════════════════════════════
% Build a (depth-bins x n-columns) Y-axis matrix for a bindata source,
% matching data_mat's shape/column indexing exactly, whether the chosen
% Y-axis is a value shared across every column (depth: bindata.depth is
% one 150-element vector for every dive) or itself per-column (sigma0:
% bindata.sigma is a full (150 x n) matrix, same shape as bindata.ph/
% oxumolkg, since density varies dive-to-dive even at the same depth bin).
% ════════════════════════════════════════════════════════════════════════
function y_mat = bindata_y(BD, yfield, data_mat)
ncols = size(data_mat, 2);
switch yfield
    case 'sigma'
        if isfield(BD, 'sigma') && isequal(size(double(BD.sigma)), size(data_mat))
            y_mat = double(BD.sigma);
        else
            y_mat = nan(size(data_mat));   % not available -- degrade gracefully
        end
    otherwise   % 'depth'
        y_mat = repmat(double(BD.depth(:)), 1, ncols);
end
end

% ════════════════════════════════════════════════════════════════════════
% Extract ascent profile from bindata: returns (y, data) vectors (NaNs
% included), where y is depth or sigma0 per yfield (see bindata_y). Only
% used for 'bindata' source variables (O2 fields).
% ════════════════════════════════════════════════════════════════════════
function [y, dat] = get_ascent(BD, dive_num, vfield, yfield)
y = []; dat = [];
if ~isfield(BD, vfield), return; end

if ~isfield(BD,'divenumber')
    % 069-style: single profile per column, no phase — treat whole column
    dat   = double(BD.(vfield)(:, dive_num));
    y_mat = bindata_y(BD, yfield, double(BD.(vfield)));
    y     = y_mat(:, dive_num);
    return
end

divenumber = double(BD.divenumber(:));
phase      = double(BD.phase(:));
data_mat   = double(BD.(vfield));
y_mat      = bindata_y(BD, yfield, data_mat);

idx_a = find(divenumber == dive_num & phase == 0, 1);
if isempty(idx_a), return; end
y   = y_mat(:, idx_a);
dat = data_mat(:, idx_a);
end

% ════════════════════════════════════════════════════════════════════════
% Extract ascent profile from the data.ph / data.ESPER cell-array source.
% Returns (y, data) vectors on that profile's own irregular sample points
% -- NOT rebinned onto bindata's fixed grid. y is data.ph.depth{n} or
% data.ph.sigma0{n} per yfield (always off data.ph, see header). Ascent is
% phase==0 in THIS source's convention (opposite of bindata's phase==1 --
% see header docstring).
% ════════════════════════════════════════════════════════════════════════
function [y, dat] = get_ascent_cell(DATA, dive_num, vfield, source, yfield)
y = []; dat = [];
if isempty(DATA) || ~isfield(DATA, 'ph'), return; end
if ~isfield(DATA.ph, 'phase') || ~isfield(DATA.ph, yfield), return; end

n = dive_num;
if n < 1 || n > numel(DATA.ph.(yfield)) || isempty(DATA.ph.(yfield){n}), return; end

switch source
    case 'ph'
        if ~isfield(DATA.ph, vfield), return; end
        valcell = DATA.ph.(vfield);
    case 'ESPER'
        if ~isfield(DATA, 'ESPER') || ~isfield(DATA.ESPER, vfield), return; end
        valcell = DATA.ESPER.(vfield);
    otherwise
        return
end
if n > numel(valcell) || isempty(valcell{n}), return; end

raw_phase = double(DATA.ph.phase{n}(:));
y_full    = double(DATA.ph.(yfield){n}(:));
val_full  = double(valcell{n}(:));

idx = raw_phase == 0;   % ascent, this source's convention
y   = y_full(idx);
dat = val_full(idx);
end

% ════════════════════════════════════════════════════════════════════════
% Compute the ascent-only (glider1 - glider2) difference profile for one
% matched dive pair, dispatching on data source. For bindata both
% gliders already share the identical 150-bin y grid, so no interpolation
% is used. For the ph/ESPER cell-array source, each profile has its own
% irregular sample points, so both are linearly interpolated onto a
% common grid spanning their shared range before differencing -- only for
% this diff/summary view.
% ════════════════════════════════════════════════════════════════════════
function [y, diffval] = get_diff_profile(BD1, BD2, DATA1, DATA2, dive1, dive2, vfield, source, yfield_bd, yfield_cell)
y = []; diffval = [];

[y1, asc1] = fetch_ascent_dispatch(BD1, DATA1, dive1, vfield, source, yfield_bd, yfield_cell);
[y2, asc2] = fetch_ascent_dispatch(BD2, DATA2, dive2, vfield, source, yfield_bd, yfield_cell);

if strcmp(source, 'bindata') && strcmp(yfield_bd, 'depth')
    % both gliders share the identical fixed depth grid -- no interp needed
    if isempty(asc1) || isempty(asc2), return; end
    valid = ~isnan(asc1) & ~isnan(asc2);
    if ~any(valid), return; end
    y       = y1(valid);
    diffval = asc1(valid) - asc2(valid);
else
    % irregular per-profile y (sigma0 always, or ph/ESPER's own depths) --
    % interpolate both onto a common grid spanning their shared range
    v1 = isfinite(y1) & isfinite(asc1);
    v2 = isfinite(y2) & isfinite(asc2);
    if sum(v1) < 2 || sum(v2) < 2, return; end

    ylo = max(min(y1(v1)), min(y2(v2)));
    yhi = min(max(y1(v1)), max(y2(v2)));
    if yhi <= ylo, return; end

    step = 1;
    if strcmp(yfield_bd, 'sigma') || strcmp(yfield_cell, 'sigma0'), step = 0.01; end
    y = (ylo:step:yhi)';
    a1 = interp1(y1(v1), asc1(v1), y, 'linear');
    a2 = interp1(y2(v2), asc2(v2), y, 'linear');
    diffval = a1 - a2;
    keep = isfinite(diffval);
    y = y(keep); diffval = diffval(keep);
end
end

% ════════════════════════════════════════════════════════════════════════
% Dispatch to the right ascent-extraction function for a data source.
% ════════════════════════════════════════════════════════════════════════
function [y, dat] = fetch_ascent_dispatch(BD, DATA, dive_num, vfield, source, yfield_bd, yfield_cell)
if strcmp(source, 'bindata')
    [y, dat] = get_ascent(BD, dive_num, vfield, yfield_bd);
else
    [y, dat] = get_ascent_cell(DATA, dive_num, vfield, source, yfield_cell);
end
end

% ════════════════════════════════════════════════════════════════════════
% Interpolate one (possibly irregular) profile onto a common grid, NaN
% outside its own range. Used by show_summary to stack profiles from
% different dives/gliders into one common-grid matrix for averaging.
% ════════════════════════════════════════════════════════════════════════
function col = interp_col(d, v, dgrid)
col = nan(size(dgrid));
valid = isfinite(d) & isfinite(v);
if sum(valid) < 2, return; end
[du, iu] = unique(d(valid));
vv = v(valid); vv = vv(iu);
col = interp1(du, vv, dgrid, 'linear');
end

% ════════════════════════════════════════════════════════════════════════
% Plot glider1_ascent - glider2_ascent vs the active Y-axis, given
% precomputed vectors (see get_diff_profile).
% ════════════════════════════════════════════════════════════════════════
function plot_diff_vals(ax, y, diffval, vlab, ylab, ttl)
cla(ax,'reset');
style_ax(ax);

if isempty(y) || isempty(diffval) || ~any(isfinite(diffval))
    text(ax,0.5,0.5,'No overlapping valid data', ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',13,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

valid   = isfinite(diffval);
y       = y(valid);
diffval = diffval(valid);

hold(ax,'on');
fill(ax, [diffval; 0; 0], [y; y(end); y(1)], ...
    [0.85 0.85 0.95],'EdgeColor','none','FaceAlpha',0.5);
ylims = [min(y) max(y)];
plot(ax, [0 0], ylims, 'k--','LineWidth',1.2);
plot(ax, diffval, y, '-','Color',[0.20 0.35 0.70],'LineWidth',2);
hold(ax,'off');

set(ax,'YDir','reverse');
xlabel(ax, ['\Delta' vlab],'FontSize',12);
ylabel(ax,ylab,'FontSize',12);
title(ax, ttl,'Interpreter','none','FontSize',13);
grid(ax,'on'); box(ax,'on');
end

% ════════════════════════════════════════════════════════════════════════
% Plot a bindata-sourced profile (O2 fields).
% ════════════════════════════════════════════════════════════════════════
function plot_profile(ax, BD, dive_num, vfield, vlab, ttl, yfield, ylab)
cla(ax,'reset');
style_ax(ax);

if ~isfield(BD, vfield)
    text(ax,0.5,0.5,sprintf('"%s"\nnot available', vfield), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',14,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

if ~isfield(BD,'divenumber')
    data_col = double(BD.(vfield)(:, dive_num));
    y_mat    = bindata_y(BD, yfield, double(BD.(vfield)));
    y_col    = y_mat(:, dive_num);
    v = ~isnan(data_col) & ~isnan(y_col);
    if any(v)
        plot(ax, data_col(v), y_col(v), 'k-o','MarkerSize',3,'LineWidth',1.5,'DisplayName','Profile');
        legend(ax,'Location','best','FontSize',11);
    end
    set(ax,'YDir','reverse');
    xlabel(ax,vlab,'FontSize',12); ylabel(ax,ylab,'FontSize',12);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    grid(ax,'on'); box(ax,'on');
    return
end

divenumber = double(BD.divenumber(:));
phase      = double(BD.phase(:));
data_mat   = double(BD.(vfield));
y_mat      = bindata_y(BD, yfield, data_mat);

idx_d = find(divenumber == dive_num & phase == 1);
idx_a = find(divenumber == dive_num & phase == 0);

if isempty(idx_d) && isempty(idx_a)
    text(ax,0.5,0.5,sprintf('Dive %d\nnot found', dive_num), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',14,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

clr_d = [0.18 0.45 0.80];
clr_a = [0.85 0.20 0.20];
hold(ax,'on');
plotted = {};
for ii = 1:numel(idx_d)
    dat = data_mat(:, idx_d(ii));
    yy  = y_mat(:, idx_d(ii));
    v = ~isnan(dat) & ~isnan(yy);
    if any(v)
        lbl = 'Descent'; if ismember(lbl,plotted), lbl = ''; end
        plot(ax, dat(v), yy(v), '-o','Color',clr_d,'MarkerFaceColor',clr_d, ...
            'MarkerSize',3,'LineWidth',1.5,'DisplayName',lbl);
        if ~isempty(lbl), plotted{end+1} = lbl; end
    end
end
for ii = 1:numel(idx_a)
    dat = data_mat(:, idx_a(ii));
    yy  = y_mat(:, idx_a(ii));
    v = ~isnan(dat) & ~isnan(yy);
    if any(v)
        lbl = 'Ascent'; if ismember(lbl,plotted), lbl = ''; end
        plot(ax, dat(v), yy(v), '-o','Color',clr_a,'MarkerFaceColor',clr_a, ...
            'MarkerSize',3,'LineWidth',1.5,'DisplayName',lbl);
        if ~isempty(lbl), plotted{end+1} = lbl; end
    end
end
hold(ax,'off');

set(ax,'YDir','reverse');
xlabel(ax,vlab,'FontSize',12); ylabel(ax,ylab,'FontSize',12);
title(ax,ttl,'Interpreter','none','FontSize',13);
legend(ax,'Location','best','FontSize',11);
grid(ax,'on'); box(ax,'on');
end

% ════════════════════════════════════════════════════════════════════════
% Plot a data.ph / data.ESPER-sourced profile (pH_corrected, ESPER pH,
% Temperature, Salinity). Each profile has its own irregular sample
% points (not the fixed bindata grid); ascent/descent split via
% data.ph.phase's OWN convention (0=ascent, 1=descent -- opposite of
% bindata, see header docstring), relabeled to the same Ascent/Descent
% wording as plot_profile for a consistent UI. yfield selects depth or
% sigma0, both always read off data.ph regardless of the plotted VALUE's
% source.
% ════════════════════════════════════════════════════════════════════════
function plot_profile_cell(ax, DATA, dive_num, vfield, source, vlab, ttl, yfield, ylab)
cla(ax,'reset');
style_ax(ax);

if isempty(DATA) || ~isfield(DATA,'ph') || ~isfield(DATA.ph,'phase') || ~isfield(DATA.ph,yfield)
    text(ax,0.5,0.5,sprintf('"%s"\nnot available', vfield), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',14,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

n = dive_num;
switch source
    case 'ph'
        ok_field = isfield(DATA.ph, vfield);
        if ok_field, valcell = DATA.ph.(vfield); end
    case 'ESPER'
        ok_field = isfield(DATA,'ESPER') && isfield(DATA.ESPER, vfield);
        if ok_field, valcell = DATA.ESPER.(vfield); end
    otherwise
        ok_field = false;
end

if ~ok_field || n > numel(DATA.ph.(yfield)) || n > numel(valcell) || ...
        isempty(DATA.ph.(yfield){n}) || isempty(valcell{n})
    text(ax,0.5,0.5,sprintf('"%s"\nnot available\nfor dive %d', vfield, dive_num), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',14,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

yy        = double(DATA.ph.(yfield){n}(:));
raw_phase = double(DATA.ph.phase{n}(:));
val       = double(valcell{n}(:));

% data-struct phase convention: -1 skip, 0 ascent, 1 descent (see header)
idx_d = raw_phase == 1 & isfinite(val) & isfinite(yy);
idx_a = raw_phase == 0 & isfinite(val) & isfinite(yy);

if ~any(idx_d) && ~any(idx_a)
    text(ax,0.5,0.5,sprintf('Dive %d\nnot found', dive_num), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',14,'Color',[0.5 0.5 0.5]);
    title(ax,ttl,'Interpreter','none','FontSize',13);
    return
end

clr_d = [0.18 0.45 0.80];
clr_a = [0.85 0.20 0.20];
hold(ax,'on');
if any(idx_d)
    plot(ax, val(idx_d), yy(idx_d), '-o','Color',clr_d,'MarkerFaceColor',clr_d, ...
        'MarkerSize',3,'LineWidth',1.5,'DisplayName','Descent');
end
if any(idx_a)
    plot(ax, val(idx_a), yy(idx_a), '-o','Color',clr_a,'MarkerFaceColor',clr_a, ...
        'MarkerSize',3,'LineWidth',1.5,'DisplayName','Ascent');
end
hold(ax,'off');

set(ax,'YDir','reverse');
xlabel(ax,vlab,'FontSize',12); ylabel(ax,ylab,'FontSize',12);
title(ax,ttl,'Interpreter','none','FontSize',13);
legend(ax,'Location','best','FontSize',11);
grid(ax,'on'); box(ax,'on');
end

% ════════════════════════════════════════════════════════════════════════
function style_ax(ax)
ax.FontSize  = 11;  ax.FontName = 'Arial';
ax.YDir      = 'reverse';
ax.XGrid     = 'on'; ax.YGrid = 'on'; ax.Box = 'on';
ax.GridColor = [0.8 0.8 0.8]; ax.GridAlpha = 0.6;
end
