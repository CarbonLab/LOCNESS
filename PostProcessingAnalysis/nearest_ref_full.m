function [ref_val, dist_km, dt_hr] = nearest_ref_full(pt_time, pt_lat, pt_lon, ...
        ref_time, ref_lat, ref_lon, ref_val_all, max_dist_km, max_dt)
%NEAREST_REF_FULL  Like nearest_ref, but also returns the matched sample's
%   actual distance [km] and time offset [hr]. Lets a caller compute the
%   match once at a generous (max_dist_km, max_dt) cap and then re-threshold
%   it afterward by the match's own recorded distance/dt, instead of
%   re-searching at every threshold — re-searching lets the selected match
%   flip to a different reference point as soon as a closer-in-time-but-
%   farther-in-space candidate becomes admissible, which produces spurious
%   non-monotonic jumps when sweeping a threshold (see
%   surface_salinity_convergence.m).
n = numel(pt_time);
ref_val = nan(n, 1);
dist_km = nan(n, 1);
dt_hr   = nan(n, 1);
for i = 1:n
    if isnat(pt_time(i)) || isnan(pt_lat(i)), continue; end
    dt = abs(ref_time - pt_time(i));
    near_t = dt <= max_dt;
    if ~any(near_t), continue; end
    d = haversine_km(pt_lat(i), pt_lon(i), ref_lat(near_t), ref_lon(near_t));
    near_idx = find(near_t);
    d_ok = d <= max_dist_km;
    if ~any(d_ok), continue; end
    cand  = near_idx(d_ok);
    dcand = d(d_ok);
    [~, k] = min(dt(cand));
    ref_val(i) = ref_val_all(cand(k));
    dist_km(i) = dcand(k);
    dt_hr(i)   = hours(dt(cand(k)));
end
end
