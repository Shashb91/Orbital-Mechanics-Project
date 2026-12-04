function kep = ephemerides(tt, id)
% tt [1xNt] time since 2030-01-01 [s]; id <= 9 planet, > 9 asteroid
t0  = date2mjd2000([2030 1 1 0 0 0]);
kep = zeros(6, numel(tt));
for k = 1:numel(tt)
    if id <= 9
        kep(:, k) = uplanet(t0 + tt(k)/86400, id)';
    else
        kep(:, k) = ephAsteroids(t0 + tt(k)/86400, id)';
    end
end
end