function ref_val = nearest_ref(pt_time, pt_lat, pt_lon, ref_time, ref_lat, ref_lon, ref_val_all, max_dist_km, max_dt)
%NEAREST_REF  Reference value at the closest-in-time sample among those
%   within max_dist_km AND max_dt of each point; NaN where none qualify.
n = numel(pt_time);
ref_val = nan(n, 1);
for i = 1:n
    if isnat(pt_time(i)) || isnan(pt_lat(i)), continue; end
    dt = abs(ref_time - pt_time(i));
    near_t = dt <= max_dt;
    if ~any(near_t), continue; end
    d = haversine_km(pt_lat(i), pt_lon(i), ref_lat(near_t), ref_lon(near_t));
    near_idx = find(near_t);
    d_ok = d <= max_dist_km;
    if ~any(d_ok), continue; end
    cand = near_idx(d_ok);
    [~, k] = min(dt(cand));
    ref_val(i) = ref_val_all(cand(k));
end
end
