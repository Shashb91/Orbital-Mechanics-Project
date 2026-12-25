function [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ga_interplanetary (tdep, tga, mup, IDbodydep, IDbodyga, typendep, typenga, orbitType1, tarr, IDbodyarr, typenarr, orbitType2, Rp, h_atm)

% FUNCTION FOR DESIGN OF GRAVITY-ASSISTED INTERPLANETARY TRANSFERS
%
% PROTOTYPE
%   [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ...
%   ga_interplanetary (tdep, tga, mup, IDbodydep, IDbodyga, typendep, ...
%   typenga, orbitType1, tarr, IDbodyarr, typenarr, orbitType2, Rp, h_atm)
%
% INPUT
% 
% tdep          [1]         Departure date                                      [days MJD2000]
% tga           [1]         Gravity assist (flyby) date                         [days MJD2000]
% mup           [1]         Gravitational parameter of the flyby planet         [km^3/s^2]
% IDbodydep     [1]         ID number of the departure body (planet or asteroid)
% IDbodyga      [1]         ID number of the flyby planet
% typendep      [1]         Type of departure body: 1 = planet (uplanet), 
%                           0 = asteroid (ephAsteroids) 
% typenga       [1]         Type of flyby body: 1 = planet (uplanet) 
% orbitType1    [1]         Logical variable defining whether transfer is
%                           (leg 1: departure body -> flyby planet)
%                           0: direct transfer from R1 to R2 (counterclockwise)
%                           1: retrograde transfer from R1 to R2 (clockwise)
% tarr          [1]         Arrival date                                 [in days MJD2000]
% IDbodyarr     [1]         ID number of the arrival body (planet or asteroid)
% typenarr      [1]         Type of arrival body: 1 = planet (uplanet), 
%                           0 = asteroid (ephAsteroids)
% orbitType2    [1]         Logical variable defining whether transfer is
%                           (leg 2: flyby planet -> arrival body)
%                           0: direct transfer from R1 to R2 (counterclockwise)
%                           1: retrograde transfer from R1 to R2 (clockwise)
% Rp            [1]         Mean radius of planet of fly-by                     [km]
% h_atm         [1]         Minimum safety altitude (outside the atmosphere of
%                           the planet)                                         [km]
%
%
% OUTPUT
% 
% deltav_tot    [1]         Total cost of the transfer                          [km/s]
% deltavdep     [1]         Delta_v at departure (leg 1 of Lambert's arc)       [km/s]
% deltavga      [1]         Delta_v at the pericentre of the powered flyby      [km/s]
% deltavarr     [1]         Delta_v at arrival (leg 2 of Lambert's arc)         [km/s]
% rp            [1]         Flyby pericentre radius                             [km]
% flag          [1]         Outcome of the triplet of dates:
%                           0  Valid
%                           1  Not ordered dates
%                           2  Failure of Lambert on leg 1
%                           3  Failure of Lambert on leg 2
%                           4  Impossible PGA: Requested deflection > max 
%                              with rp = Rp + h_atm (physical constraint)
%
% NOTES: - if the triplet is not valid (flag ~= 0), all the costs and rp are
% set to NaN; 
%       - deltavlamb is called with scalar dates, so its outputs are 1x1
%       (v2T_end and v1T_beg are 1 x 1 x 3, so it's necessary the squeeze
%       below).
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


% Not valid triplet
deltav_tot = NaN; 
rp = NaN; 
deltavdep = NaN; 
deltavga = NaN; 
deltavarr = NaN;

flag = 1;

% Dates must be chronologically ordered: departure <= flyby <= arrival
if ~(tdep <= tga && tga <= tarr)
    return
end

% Leg 1 (departure -> flyby planet) of Lambert's arc. Among outputs of
% deltavlamb, the following are considered: deltavdep (deltav at the
% departure), car2 (heliocentric state [r;v] of the flyby planet at tga)
% and v2T_end (velocity of Lambert's arc at the final point of leg 1, 
% v2T_end = V_min, heliocentric velocity of the s/c before the flyby).
% deltav2 (deltav at the end of the leg) is not considered because it is
% replaced by the PGA.

[~, deltavdep, ~, ~, ~, car2, ~, ~, ~, v2T_end, ~] = deltavlamb(tdep, tga, IDbodydep, typendep, IDbodyga, typenga, orbitType1);

% Leg 2 (flyby planet -> arrival) of Lambert's arc. Here the outputs of
% interest are: deltavarr (deltav at the arrival) and v1T_beg (velocity of
% Lambert's arc at the initial point of leg 2, v1T_beg = V_plus,
% heliocentric velocity of the s/c after the flyby). 
% deltav1 (deltav at the beginning of the leg) is not considered because it is
% replaced by the PGA.

[~, ~, deltavarr, ~, ~, ~, ~, ~, v1T_beg, ~, ~] = deltavlamb(tga, tarr, IDbodyga,  typenga, IDbodyarr, typenarr, orbitType2);

% Lambert failure on the 1st leg
if isnan(deltavdep) 
    flag = 2; 
    return
end

% Lambert failure on the 2nd leg
if isnan(deltavarr)
    flag = 3;
    return
end


% Heliocentric velocities at the flyby (column vectors)
V_p = car2(4:6);      V_p = V_p(:);                     % Planet
V_min = squeeze(v2T_end);     V_min = V_min(:);         % S/c before the flyby
V_plus = squeeze(v1T_beg);    V_plus = V_plus(:);       % S/c after the flyby


% Velocities of the s/c wrt the planet on the incoming and outcoming arcs
v_mnorm = norm(V_min - V_p);    v_pnorm = norm(V_plus - V_p);
v_mv = V_min - V_p;    v_pv = V_plus - V_p;

% Requested turning angle between v_mv and v_pv
delta = atan2(norm(cross(v_mv, v_pv)), dot(v_mv, v_pv));

% Max turning angle achievable is at the lowest admissible pericentre
rp_min = Rp + h_atm;
delta_max = asin(1/(1 + rp_min*v_mnorm^2/mup)) + asin(1/(1 + rp_min*v_pnorm^2/mup));  % [rad]

% If the requested turning angle is too large, the powered flyby is not
% possible (the s/c would have to fly below rp_min)
if delta > delta_max
    flag = 4;
    return
end

% If powered gravity assist is possible, pericentre radius and the deltav
% at the pericentre are calculated. Here other outputs are not considered.
[~, ~, rp, ~, deltavga, ~, ~] = powered_gravity_assist(V_min, V_plus, mup, V_p, Rp, h_atm);

% If the triplet of dates is valid, deltav_tot is computed
% deltav_tot = deltav_departure + deltav_flyby + deltav_arrival
if ~isnan(deltavga) && ~isnan(rp)
    flag = 0;
    deltav_tot = deltavdep + deltavga + deltavarr;
    
end


end