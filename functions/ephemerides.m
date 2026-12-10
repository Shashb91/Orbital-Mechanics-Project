function kep = ephemerides(t_days, id)
% t_days [1xNt] epochs [MJD2000 days]; id <= 9 planet, > 9 asteroid
kep = zeros(6, numel(t_days));
for k = 1:numel(t_days)
    if id <= 9
        kep(:, k) = uplanet(t_days(k), id)';
    else
        kep(:, k) = ephAsteroids(t_days(k), id)';
    end
end
end