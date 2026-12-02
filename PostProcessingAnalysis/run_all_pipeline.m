%% run_all_pipeline.m — sequential driver for the LOCNESS post-processing pipeline
%
%  Runs the pipeline scripts built up this session in the order their
%  actual load()/save()/run() dependencies require -- verified by reading
%  every script's inputs/outputs directly, not just inferred from file
%  names. There are three independent chains (2, 3, 4 below); within each
%  chain order matters, but the chains themselves can run in any relative
%  order with respect to one another.
%
%  IMPORTANT CAVEATS -- read before running:
%
%  1. bottles.mat IS NOT PRODUCED BY ANYTHING IN THIS PIPELINE. It's a
%     pre-existing, manually-built file (originally imported from
%     20260605_LOC02_Bottles_Combined_with_lisst(in).csv via MATLAB's
%     Import Tool, not a script). compare_esper_s209.m,
%     bottle_calibration_check.m, bottleData.m, and mFET_corr.m all just
%     load() it directly. ph_ship_calibration.m (Section 3) appends a
%     column onto the CSV, but that append does NOT feed back into
%     bottles.mat -- the two are disconnected data products. If
%     bottles.mat ever needs rebuilding from a newer CSV, that's a
%     separate manual step, not something this script does.
%
%  3. Sections 3 and 4 do not depend on Section 2 (or on each other) --
%     they're ordered here for readability, not because of a real
%     dependency, so feel free to comment out whole sections you don't
%     need for a given run.
%
%  REQUIREMENTS: everything each individual script already requires
%  (LIARv2, CO2SYSv3, ESPER_TSO, CANYONB on path; see each script's own
%  header for specifics).

close all; clear;

GDRIVE_ROOT = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS';

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 1 — Prerequisite: underway TA/rhodamine slope
%  Required by glider_carbonate_pipeline.m (Section 2), which errors out
%  if its output (data/rhodamine_ta_slope.mat) is missing.
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n========== SECTION 1: derive_rhodamine_ta_slope.m ==========\n');
SLOPE_SOURCE = 'underway';   % slope passed to glider_carbonate_pipeline: 'underway' | 'sp209' | 'sp210' | 'LRAUV'
run derive_rhodamine_ta_slope.m
close all

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 2 — Glider pH + carbonate system pipeline (run once per mission)
%  glider_carbonate_pipeline.m internally `run`s ph_pipeline5.m, so each
%  call below produces BOTH <mission>_surfdeep_pH.mat (from
%  ph_pipeline5.m) AND <mission>_surfdeep_carbonate.mat, and appends
%  data.carb back into <mission>_LocNESS.mat.
%
%  glider_carbonate_pipeline.m now honors a pre-set `mission` variable
%  (falling back to a default only if one isn't set), so each mission is
%  selected here directly -- no manual hand-edit or pause() needed.
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n========== SECTION 2a: glider_carbonate_pipeline.m (mission 2507020902 / s209) ==========\n');
mission = '2507020902';
run glider_carbonate_pipeline.m
close all

fprintf('\n========== SECTION 2b: glider_carbonate_pipeline.m (mission 2508021001 / s210) ==========\n');
mission = '2508021001';
run glider_carbonate_pipeline.m
close all

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 2c — Cross-mission comparisons (need Section 2 done for BOTH
%  missions above)
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n========== SECTION 2c: cross-mission comparisons ==========\n');

run compare_surfdeep_carbonate.m
close all

run compare_surfdeep_pH.m
close all

run surface_salinity_convergence.m
close all

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 3 — Ship pH calibration (underway + bottle, DIC/TA-based)
%  Independent of Sections 1-2. ph_ship_calibration.m internally `run`s
%  underway_ph_calibration_dic_ta.m then bottle_ph_calibration_dic_ta.m,
%  so this one call covers all three. It appends pHext_tot_ph_calc onto
%  the bottle CSV (not bottles.mat -- see CAVEAT 2).
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n========== SECTION 3: ph_ship_calibration.m ==========\n');
run ph_ship_calibration.m
close all

fprintf('\n========== SECTION 3b: compare_underway_bottle_pH.m ==========\n');
run compare_underway_bottle_pH.m
close all

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 4 — ESPER / CANYON-B validation against bottle casts
%  Independent of Sections 1-3. Reads the pre-existing bottles.mat
%  directly (CAVEAT 2), plus each mission's LocNESS.mat/esper.mat/matchup
%  file -- loops over both missions internally, so only needs one call.
%  Appends data.ESPER and data.CANB back into each <mission>_LocNESS.mat.
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n========== SECTION 4: compare_esper_s209.m ==========\n');
run compare_esper_s209.m
close all

%% ════════════════════════════════════════════════════════════════════════
%  SECTION 5 (OPTIONAL) — Standalone diagnostics
%  Not required by anything else; these are exploratory/one-off checks
%  that only read bottles.mat, so they can run any time after it exists.
%  Located in the Google Drive folder, not this repo, so called by full
%  path rather than bare filename.
%% ════════════════════════════════════════════════════════════════════════
run_optional = false;   % flip to true to include these in a full run
if run_optional
    fprintf('\n========== SECTION 5: bottle_calibration_check.m (optional) ==========\n');
    run(fullfile(GDRIVE_ROOT, 'bottle_calibration_check.m'));
    close all
end

fprintf('\n=== run_all_pipeline.m complete ===\n');
