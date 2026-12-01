function T = glider_surface_salinity(locness_file, surf_min, surf_max)
%GLIDER_SURFACE_SALINITY  Per-dive mean CTD salinity in a surface depth bin.
%   T = GLIDER_SURFACE_SALINITY(LOCNESS_FILE, SURF_MIN, SURF_MAX) loads
%   <mission>_LocNESS.mat directly and averages data.ctd.s (ascent only,
%   phase == 0) over [SURF_MIN, SURF_MAX] m for each dive. Independent of
%   ph_pipeline5.m / the k0 correction — salinity is a raw CTD quantity, so
%   this doesn't need the pH pipeline to have been run first.
%
%   Returns a table with columns: dive, time (datetime, UTC), lat, lon, sal.

S = load(locness_file, 'data');
data = S.data;

n = numel(data.ctd.s);
dive = (1:n)';
time = datetime(data.time(1:n, 1), 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
lat  = nan(n, 1);
lon  = nan(n, 1);
sal  = nan(n, 1);

for ii = 1:n
    lat(ii) = mean(data.lat(ii, :), 'omitmissing');
    lon(ii) = mean(data.lon(ii, :), 'omitmissing');

    dep   = data.ctd.depth{ii};
    phase = data.ctd.phase{ii};
    s     = data.ctd.s{ii};
    use   = phase == 0 & dep >= surf_min & dep <= surf_max;
    if any(use)
        sal(ii) = mean(s(use), 'omitmissing');
    end
end

T = table(dive, time, lat, lon, sal);

end
