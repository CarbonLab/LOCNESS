function ok = near_track(pt_time, pt_lat, pt_lon, ref_time, ref_lat, ref_lon, max_dist_km, max_dt)
%NEAR_TRACK  True where some reference sample is within max_dt in time AND,
%   among those, within max_dist_km in space, of each point.
%   pt_time/ref_time are datetime; max_dt is a duration; max_dist_km is in km.
n = numel(pt_time);
ok = false(n, 1);
for i = 1:n
    if isnat(pt_time(i)) || isnan(pt_lat(i)), continue; end
    near_t = abs(ref_time - pt_time(i)) <= max_dt;
    if ~any(near_t), continue; end
    d = haversine_km(pt_lat(i), pt_lon(i), ref_lat(near_t), ref_lon(near_t));
    ok(i) = any(d <= max_dist_km);
end
end
