function [dv_dep, dv_arr, vinf_m, vinf_p] = leg_porkchop(id1, id2, t_dep, tof_days, mu_sun)
%LEG_PORKCHOP Departure/arrival cost maps of a single heliocentric leg
%
% PROTOTYPE:
%   [dv_dep, dv_arr, vinf_m, vinf_p] = leg_porkchop(id1, id2, t_dep, tof_days, mu_sun)
%
% INPUT:
%   id1, id2  [1]    Departure / arrival body IDs (see body_state)
%   t_dep     [1xN]  Departure epochs                         [MJD2000 days]
%   tof_days  [1xM]  Times of flight                          [days]
%   mu_sun    [1]    Sun gravitational parameter              [km^3/s^2]
%
% OUTPUT:
%      dv_dep [MxN] |V_arc(t_dep) - v_body1| = v_inf at departure  [km/s]
%      dv_arr [MxN] |v_body2 - V_arc(t_arr)| = v_inf at arrival    [km/s]
%                   (rows: time of flight, columns: departure epoch; NaN if
%                    Lambert did not converge)
%      vinf_m [3xMxN] V_arc(t_arr) - v_body2, v_inf vector at arrival   [km/s]
%      vinf_p [3xMxN] V_arc(t_dep) - v_body1, v_inf vector at departure [km/s]
%                     (heliocentric ecliptic J2000 components)
%
% CONTRIBUTORS:
%   Group 2603
%
% VERSIONS:
%   2026-11-27: First version

N = numel(t_dep);  M = numel(tof_days);
dv_dep = NaN(M, N);dv_arr = NaN(M, N);
vinf_p = NaN(3, M, N); vinf_m = NaN(3, M, N);

for i = 1:N
    [r1, v1] = Kep2Car(ephemerides(t_dep(i),id1), mu_sun);
    for j = 1:M
        [r2, v2] = Kep2Car(ephemerides(t_dep(i) + tof_days(j), id2), mu_sun);
        [V1, V2, ok] = lambert_arc(r1, r2, tof_days(j)*86400, mu_sun);
        if ok
            dv_dep(j, i) = norm(V1 - v1);dv_arr(j, i) = norm(v2 - V2);
            vinf_m(:, j, i) = V2 - v2; vinf_p(:, j, i) = V1 - v1;
        end
    end
end
end