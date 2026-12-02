function save_pipeline_fig(fh, name, mission)
%SAVE_PIPELINE_FIG  Save a pipeline figure as PNG and .fig, overwriting the previous run.
%   save_pipeline_fig(gcf, 'residual_profile', mission)
%   Files go to Google Drive LOCNESS/figures/pipeline/<mission>/<mission>_<name>.png/.fig
%   Set SAVE_FIGS = false in the workspace before running to skip saving.
if evalin('base', 'exist(''SAVE_FIGS'',''var'')') && ~evalin('base', 'SAVE_FIGS')
    return
end
root = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/figures/pipeline';
outdir = fullfile(root, mission);
if ~exist(outdir, 'dir'), mkdir(outdir); end
base = fullfile(outdir, sprintf('%s_%s', mission, name));
exportgraphics(fh, [base '.png'], 'Resolution', 200);
savefig(fh, [base '.fig']);
fprintf('  saved figure: %s.png\n', base);
end
