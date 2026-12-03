function T = read_lrauv_polaris(csv_file)
%READ_LRAUV_POLARIS  Load a Polaris LRAUV level-1 CSV.
%
%   T = READ_LRAUV_POLARIS(CSV_FILE) reads whatever columns the CSV's own
%   header row actually declares, rather than hardcoding a fixed 30-column
%   layout as this function used to. That hardcoded layout is why this
%   broke on lrauv_corrected_20261202.csv: confirmed directly by diffing
%   its header row against polaris_lev1._20260316.csv's, the "corrected"
%   export has a different column count (33 vs 30), a different column
%   order, several renamed fields (temp->t, sal->s, sig0->sigma0,
%   pres->p, VbiasPos->Vbias), some columns dropped (days, dzdt), and
%   several new ones (profile, phase, rhodamine_unc, rhodamine_lagged,
%   ph_lagged, Vrse_lagged, oxumolkg). With the old hardcoded layout, the
%   corrected file's 2nd column (`dn`, a plain double) landed in the slot
%   this function forced to be parsed as a datetime string (`hr`), which
%   is what actually threw the error.
%
%   All columns are read as double except whichever one is the timestamp
%   text column, detected by name (`hr` in the original layout, `datetime`
%   in the corrected layout -- both use the same
%   'yyyy-MM-dd HH:mm:ss.SSS' format) -- that column is parsed as UTC
%   datetime and also copied to a normalized `time` column, so callers
%   never have to know which layout they're looking at for that part.
%
%   ph_adjusted is the QC'd/calibrated pH product where present; ph is the
%   pre-adjustment value -- prefer ph_adjusted unless you have a specific
%   reason not to.
%
%   NOTE -- renamed columns are NOT aliased back to their old names.
%   E.g. surface_salinity_convergence.m calls
%   lrauv_ascent_means(lrauv_raw, {'sal','ph_adjusted'}, ...), but the
%   corrected file has no 'sal' column (it's 's' now), so that call site
%   (and any other caller referencing temp/sal/sig0/pres/VbiasPos by their
%   old names) will need updating to use whatever this file's actual
%   header says once you switch it to a corrected-layout CSV. Deliberately
%   not auto-aliased here -- e.g. 'Vbias' isn't necessarily the same
%   quantity as the old 'VbiasPos', so silently renaming risks masking a
%   real change rather than just a cosmetic one.

if ~isfile(csv_file)
    error('read_lrauv_polaris:fileNotFound', 'File not found: %s', csv_file);
end

fid = fopen(csv_file, 'r');
header_line = fgetl(fid);
fclose(fid);
if ~ischar(header_line)
    error('read_lrauv_polaris:emptyFile', 'Could not read a header row from %s', csv_file);
end
varNames = matlab.lang.makeValidName(strtrim(strsplit(header_line, ',')));

% Whichever of these is present is the timestamp text column -- 'hr' in
% the original polaris_lev1*.csv layout, 'datetime' in the corrected
% layout. Both use the same 'yyyy-MM-dd HH:mm:ss.SSS' format.
time_candidates = {'hr', 'datetime'};
time_col = '';
for c = 1:numel(time_candidates)
    m = strcmpi(varNames, time_candidates{c});
    if any(m)
        time_col = varNames{find(m, 1)};
        break
    end
end
if isempty(time_col)
    error('read_lrauv_polaris:noTimeColumn', ...
          ['Neither ''hr'' nor ''datetime'' found in %s''s header -- don''t know ' ...
           'which column to parse as the timestamp. Header was: %s'], csv_file, header_line);
end

opts = delimitedTextImportOptions('NumVariables', numel(varNames));
opts.DataLines     = [2, Inf];
opts.Delimiter     = ',';
opts.VariableNames = varNames;
opts.VariableTypes = repmat({'double'}, 1, numel(varNames));
opts = setvartype(opts, time_col, 'datetime');
opts = setvaropts(opts, time_col, 'InputFormat', 'yyyy-MM-dd HH:mm:ss.SSS', ...
                   'DatetimeFormat', 'preserveinput');
opts.ExtraColumnsRule = 'ignore';
opts.EmptyLineRule    = 'read';

T = readtable(csv_file, opts);

T.time = T.(time_col);
T.time.TimeZone = 'UTC';

end
