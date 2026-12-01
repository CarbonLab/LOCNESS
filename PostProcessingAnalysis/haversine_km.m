function d_km = haversine_km(lat1, lon1, lat2, lon2)
%HAVERSINE_KM  Great-circle distance [km] between (lat1,lon1) and (lat2,lon2).
%   Inputs broadcast like any elementwise MATLAB operation (scalar vs
%   vector, matching-size vectors, etc.).
R = 6371;
phi1 = deg2rad(lat1); phi2 = deg2rad(lat2);
dphi = deg2rad(lat2 - lat1);
dlam = deg2rad(lon2 - lon1);
a = sin(dphi/2).^2 + cos(phi1) .* cos(phi2) .* sin(dlam/2).^2;
d_km = 2 * R * asin(sqrt(min(1, a)));
end
