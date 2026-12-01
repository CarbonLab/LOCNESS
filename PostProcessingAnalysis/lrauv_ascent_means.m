function asc = lrauv_ascent_means(lrauv, varnames, surf_min, surf_max, min_sep, min_prom)
%LRAUV_ASCENT_MEANS  One mean value per LRAUV ascent, for one or more variables.
%   ASC = LRAUV_ASCENT_MEANS(LRAUV, VARNAMES, SURF_MIN, SURF_MAX, MIN_SEP, MIN_PROM)
%   segments LRAUV (a table with time/depth/lat/lon/<varnames> columns, e.g.
%   from read_lrauv_polaris.m) into ascents by shallow turning points (local
%   minima) in the depth record, rather than by continuous-in-time stretches
%   inside the depth band. An ascent counts as "surface enough" if its apex
%   is <= SURF_MAX even if it never reaches SURF_MIN (e.g. tops out at
%   2.5 m); each variable's mean is then taken over whatever part of that
%   ascent falls in [SURF_MIN, SURF_MAX].
%
%   VARNAMES is a cellstr of column names in LRAUV to average per ascent
%   (e.g. {'ph_adjusted'} or {'ph_adjusted','sal'}).
%
%   MIN_SEP (duration) and MIN_PROM (m) suppress wave/pitch noise from being
%   mistaken for separate ascents — tune per-vehicle/deployment if the
%   resulting ascent count looks off against the actual depth record.
%
%   Returns a table with columns time, lat, lon, and one per entry in
%   VARNAMES.

lok = isfinite(lrauv.depth) & isfinite(lrauv.lat);
for v = 1:numel(varnames)
    lok = lok & isfinite(lrauv.(varnames{v}));
end

[t_all, isort] = sort(lrauv.time(lok));
d_all   = lrauv.depth(lok);  d_all   = d_all(isort);
lat_all = lrauv.lat(lok);    lat_all = lat_all(isort);
lon_all = lrauv.lon(lok);    lon_all = lon_all(isort);

var_all = cell(1, numel(varnames));
for v = 1:numel(varnames)
    x = lrauv.(varnames{v})(lok);
    var_all{v} = x(isort);
end

is_top  = islocalmin(d_all, 'SamplePoints', t_all, ...
                      'MinSeparation', min_sep, 'MinProminence', min_prom);
top_idx = find(is_top);

n_top = numel(top_idx);
time  = NaT(n_top, 1, 'TimeZone', t_all.TimeZone);
lat   = nan(n_top, 1);
lon   = nan(n_top, 1);
vals  = nan(n_top, numel(varnames));

n_asc = 0;
for k = 1:n_top
    if d_all(top_idx(k)) > surf_max, continue; end   % didn't get shallow enough to count

    % walk outward from the apex while still inside the surface band
    i0 = top_idx(k);
    while i0 > 1 && d_all(i0 - 1) <= surf_max
        i0 = i0 - 1;
    end
    i1 = top_idx(k);
    while i1 < numel(d_all) && d_all(i1 + 1) <= surf_max
        i1 = i1 + 1;
    end

    seg = i0:i1;
    use = seg(d_all(seg) >= surf_min & d_all(seg) <= surf_max);
    if isempty(use), continue; end

    n_asc = n_asc + 1;
    time(n_asc) = mean(t_all(use));
    lat(n_asc)  = mean(lat_all(use), 'omitmissing');
    lon(n_asc)  = mean(lon_all(use), 'omitmissing');
    for v = 1:numel(varnames)
        vals(n_asc, v) = mean(var_all{v}(use), 'omitmissing');
    end
end

time = time(1:n_asc);
lat  = lat(1:n_asc);
lon  = lon(1:n_asc);
vals = vals(1:n_asc, :);

asc = table(time, lat, lon);
for v = 1:numel(varnames)
    asc.(varnames{v}) = vals(:, v);
end

fprintf('LRAUV: %d ascents reached <= %g m and were averaged (of %d apexes found)\n', ...
        n_asc, surf_max, n_top);

end
