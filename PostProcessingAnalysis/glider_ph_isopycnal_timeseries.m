%% glider_ph_isopycnal_timeseries.m
%  Deep pH tracked along constant-density (isopycnal) surfaces over time,
%  for each glider, rather than at a fixed depth -- removes the effect of
%  isopycnals heaving up/down so you're comparing the same water mass
%  over the mission instead of a fixed depth bin that samples different
%  water masses as they move.
%
%  METHOD: for each of several target sigma0 (potential density anomaly)
%  levels, and for each profile, average pH_corrected/ph_corrected over
%  whatever ascent samples in that profile fall within +/- sigma_window
%  of the target isopycnal, and record that average against the mean
%  time of the samples used. This mirrors the single-isopycnal method
%  already used in ph_pipeline5.m / compare_surfdeep_pH.m
%  (`abs(sig - sigma_deep) < sigma_window`, ascent-only), just repeated
%  across several sigma0 targets instead of one, and for both the mFET's
%  own corrected pH (data.ph.pH_corrected) and the ESPER-derived pH
%  (data.ESPER.ph_corrected) side by side.
%
%  GLIDERS: s209 (mission 2507020902) and s210 (mission 2508021001) --
%  the two Slocum gliders with a data.ph/data.ESPER struct. The third
%  platform in this dataset, g069 (mission 25706901), is NOT
%  included -- its LocNESS.mat has no data.ph or data.ESPER field at all
%  (confirmed directly against the file), so there's no pH to track.
%
%  REQUIREMENTS: none beyond base MATLAB -- just reads each mission's
%  *_LocNESS.mat directly.
%
%  ASSUMPTIONS:
%   1. Ascent-only (data.ph.phase{p} == 0), matching the "asc" convention
%      already used for deep-isopycnal comparisons elsewhere in this repo
%      (ph_pipeline5.m, compare_surfdeep_pH.m). Recall this repo has TWO
%      different phase numeric conventions: data.ph.phase (-1=surface/
%      skip, 0=ascent, 1=descent) is what's used here -- NOT bindata.phase
%      (0=Descent, 1=Ascent), which is a different field entirely.
%   2. sigma_window = 0.05 kg/m^3 (half-width) -- wider than the single-
%      target 0.01 used in ph_pipeline5.m, since scanning several
%      isopycnal levels at once needs enough samples per profile at each
%      one; narrower windows leave many profiles with zero matched
%      samples at a given level. Tune ISO_LEVELS/SIGMA_WINDOW below.
%   3. Per-profile absolute time is NOT stored directly -- data.ph.time{p}
%      is seconds ELAPSED since that profile's own start (confirmed
%      against ph_pipeline_workingScript.m / glider_carbonate_pipeline.m
%      usage), so absolute time is data.time(p,1) + data.ph.time{p},
%      converted via datetime(...,'ConvertFrom','posixtime') -- data.time
%      is an Nx2 (profile x [start,end]) POSIX-seconds matrix, confirmed
%      directly against the .mat file (range ~1.75e9, i.e. mid-2025).
%   4. data.ph and data.ESPER are indexed by the same profile number p
%      (same convention used throughout this repo, e.g. compare_esper_
%      s209.m), so data.ph.phase{p}/data.ph.time{p} are the correct
%      ascent/time mask and absolute-time source even when plotting the
%      ESPER value.
%
% =========================================================================

GDRIVE_DATA = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';

MISSIONS = {'2507020902', 's209'; ...
            '2508021001', 's210'};

ISO_LEVELS   = [24.5 25.0 25.5 26.0 26.3 26.6];   % target sigma0 levels [kg/m^3]
SIGMA_WINDOW = 0.05;                              % half-width [kg/m^3], see ASSUMPTION 2

n_gliders = size(MISSIONS, 1);
n_levels  = numel(ISO_LEVELS);
cmap      = cool(n_levels);

results = struct('label', {}, 't_mfet', {}, 'ph_mfet', {}, 'n_mfet', {}, ...
                              't_esper', {}, 'ph_esper', {}, 'n_esper', {});

for g = 1:n_gliders
    mission = MISSIONS{g, 1};
    label   = MISSIONS{g, 2};
    data_file = fullfile(GDRIVE_DATA, [mission '_LocNESS.mat']);
    fprintf('\n=== %s (%s) ===\n', label, data_file);

    S = load(data_file, 'data');
    data = S.data;
    n_prof = numel(data.ph.time);

    t_mfet   = nan(n_prof, n_levels);
    ph_mfet  = nan(n_prof, n_levels);
    n_mfet   = zeros(n_prof, n_levels);
    t_esper  = nan(n_prof, n_levels);
    ph_esper = nan(n_prof, n_levels);
    n_esper  = zeros(n_prof, n_levels);

    for p = 1:n_prof
        if isempty(data.ph.time{p}) || isempty(data.ph.sigma0{p}) || isempty(data.ph.phase{p})
            continue
        end
        t_abs = data.time(p,1) + double(data.ph.time{p}(:));   % see ASSUMPTION 3
        phase = data.ph.phase{p}(:);
        asc   = phase == 0;                                     % see ASSUMPTION 1

        sig_mfet = data.ph.sigma0{p}(:);
        ph_mfet_p = data.ph.pH_corrected{p}(:);

        for L = 1:n_levels
            idx = asc & isfinite(sig_mfet) & isfinite(ph_mfet_p) & ...
                  abs(sig_mfet - ISO_LEVELS(L)) < SIGMA_WINDOW;
            if any(idx)
                ph_mfet(p, L) = mean(ph_mfet_p(idx), 'omitnan');
                t_mfet(p, L)  = mean(t_abs(idx), 'omitnan');
                n_mfet(p, L)  = sum(idx);
            end
        end

        if isfield(data, 'ESPER') && isfield(data.ESPER, 'sigma0') && p <= numel(data.ESPER.sigma0) ...
                && ~isempty(data.ESPER.sigma0{p}) && ~isempty(data.ESPER.ph_corrected{p})
            sig_esper = data.ESPER.sigma0{p}(:);
            ph_esper_p = data.ESPER.ph_corrected{p}(:);
            % ESPER has no phase/time of its own -- reuse data.ph.phase{p}/
            % t_abs (see ASSUMPTION 4). Guard against length mismatch.
            if numel(sig_esper) == numel(phase) && numel(ph_esper_p) == numel(phase)
                for L = 1:n_levels
                    idx = asc & isfinite(sig_esper) & isfinite(ph_esper_p) & ...
                          abs(sig_esper - ISO_LEVELS(L)) < SIGMA_WINDOW;
                    if any(idx)
                        ph_esper(p, L) = mean(ph_esper_p(idx), 'omitnan');
                        t_esper(p, L)  = mean(t_abs(idx), 'omitnan');
                        n_esper(p, L)  = sum(idx);
                    end
                end
            end
        end
    end

    for L = 1:n_levels
        fprintf('  sigma0=%.2f: mFET matched in %d/%d profiles, ESPER matched in %d/%d profiles\n', ...
                ISO_LEVELS(L), sum(n_mfet(:,L) > 0), n_prof, sum(n_esper(:,L) > 0), n_prof);
    end

    results(g).label    = label;
    results(g).t_mfet   = t_mfet;
    results(g).ph_mfet  = ph_mfet;
    results(g).n_mfet   = n_mfet;
    results(g).t_esper  = t_esper;
    results(g).ph_esper = ph_esper;
    results(g).n_esper  = n_esper;
end

%% ── Plot: mFET pH (top row) and ESPER pH (bottom row), one column per glider ──
figure('Name', 'Deep pH by isopycnal', 'Position', [40 40 500*n_gliders 800]);
tl = tiledlayout(2, n_gliders, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Deep pH tracked along constant-density (isopycnal) surfaces', 'FontSize', 14)

for g = 1:n_gliders
    nexttile(g); hold on; grid on
    for L = 1:n_levels
        t = datetime(results(g).t_mfet(:,L), 'ConvertFrom', 'posixtime');
        ph = results(g).ph_mfet(:,L);
        plot(t, ph, 'o-', 'Color', cmap(L,:), 'MarkerFaceColor', cmap(L,:), ...
             'DisplayName', sprintf('\\sigma_0=%.2f', ISO_LEVELS(L)))
    end
    ylabel('pH_{corrected} (mFET)'); xlabel('Date')
    title(sprintf('%s: mFET pH', results(g).label))
    legend('Location', 'best')
end

for g = 1:n_gliders
    nexttile(n_gliders + g); hold on; grid on
    for L = 1:n_levels
        t = datetime(results(g).t_esper(:,L), 'ConvertFrom', 'posixtime');
        ph = results(g).ph_esper(:,L);
        plot(t, ph, 's-', 'Color', cmap(L,:), 'MarkerFaceColor', cmap(L,:), ...
             'DisplayName', sprintf('\\sigma_0=%.2f', ISO_LEVELS(L)))
    end
    ylabel('ph\_corrected (ESPER)'); xlabel('Date')
    title(sprintf('%s: ESPER pH', results(g).label))
    legend('Location', 'best')
end
