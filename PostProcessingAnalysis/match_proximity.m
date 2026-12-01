function pairs = match_proximity(t1, lat1, lon1, t2, lat2, lon2, max_dist_km, max_dt)
%MATCH_PROXIMITY  Nearest-in-space match from set 1 to set 2, restricted to
%   candidates within max_dt in time. Returns a table (idx1, idx2, dist_km,
%   dt_hr) with one row per set-1 point that found a qualifying match.
n1 = numel(t1);
idx1 = zeros(0, 1); idx2 = zeros(0, 1); dist_km = zeros(0, 1); dt_hr = zeros(0, 1);
for i = 1:n1
    if isnat(t1(i)) || isnan(lat1(i)), continue; end
    dt = abs(t2 - t1(i));
    near_t = dt <= max_dt;
    if ~any(near_t), continue; end
    d = haversine_km(lat1(i), lon1(i), lat2(near_t), lon2(near_t));
    near_idx = find(near_t);
    d_ok = d <= max_dist_km;
    if ~any(d_ok), continue; end
    cand  = near_idx(d_ok);
    dcand = d(d_ok);
    [dmin, k] = min(dcand);
    j = cand(k);
    idx1(end+1, 1)    = i;    %#ok<AGROW>
    idx2(end+1, 1)    = j;    %#ok<AGROW>
    dist_km(end+1, 1) = dmin; %#ok<AGROW>
    dt_hr(end+1, 1)   = hours(dt(j)); %#ok<AGROW>
end
pairs = table(idx1, idx2, dist_km, dt_hr);
end
