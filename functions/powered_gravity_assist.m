function [v_inf_min, v_inf_plus, rp, delta, deltavp, vp_min_vec, vp_plus_vec] = powered_gravity_assist(V_min, V_plus, mu, V_p, R_p, h_atm)

% FUNCTION FOR POWERED GRAVITY ASSIST 
%
% PROTOTYPE
%   [v_inf_min, v_inf_plus, rp, delta, deltavp, vp_min_vec, vp_plus_vec] = ...
%   powered_gravity_assist(V_min, V_plus, mu, V_p, R_p, h_atm)
% 
% INPUT
%
% V_min         [3x1]   Heliocentric s/c velocity before the flyby          [km/s]
% V_plus        [3x1]   Heliocentric s/c velocity after the flyby           [km/s]
% mu            [1]     Gravitational parameter of the flyby planet         [km^3/s^2]
% V_p           [3x1]   Heliocentric velocity of the planet at the flyby    [km/s]
% R_p           [1]     Mean radius of the planet                           [km]
% h_atm         [1]     Minimum safety altitude (outside the atmosphere of
%                       the planet)                                         [km]
%
% OUTPUT
%
% v_inf_min     [3x1]   S/c velocity wrt the planet on incoming arc         [km/s]
% v_inf_plus    [3x1]   S/c velocity wrt the planet on outcoming arc        [km/s]
% rp            [1]     Flyby pericentre radius                             [km]
% delta         [1]     Turning angle between v_inf_min and v_inf_plus      [rad]
% deltavp       [1]     Impulsive delta_v at the pericentre                 [km/s]
% vp_min_vec    [3x1]   Pericentre velocity on the incoming arc of
%                       hyperbola, in the perifocal reference frame         [km/s]
% vp_plus_vec   [3x1]   Pericentre velocity on the outcoming arc of
%                       hyperbola, in the perifocal reference frame         [km/s]
%
% NOTE: If the flyby is not possible (rp < R_p + h_atm), all outputs are set to
% NaN.
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


% Velocities of s/c wrt the planet: moving from heliocentric reference frame 
% (V_min and V_plus) to the planetocentric one (v_inf_min and v_inf_plus)
v_inf_min = V_min - V_p;         
v_inf_plus = V_plus - V_p;      

% Required turning angle (defined through cos and sin, so dot and cross products)
delta = atan2(norm(cross(v_inf_min, v_inf_plus)), dot(v_inf_min, v_inf_plus));

% delta = fun(rp, v_inf_min, v_inf_plus) = delta_min / 2 + delta_plus /2
% -> fun(rp, v_inf_min, v_inf_plus) = delta_min / 2 + delta_plus /2 - delta = 0

delta_min = @(rp) 2 * asin(1 / (1 + rp * norm(v_inf_min)^2 / mu));
delta_plus = @(rp) 2 * asin(1 / (1 + rp* norm(v_inf_plus)^2 / mu));

fun_delta = @(rp) (0.5 * (delta_min(rp) + delta_plus(rp))) - delta;

rp_star = R_p + h_atm;

% Feasibility check via sign change of fun_delta over [rp_star, 1e10].
% fun_delta is decreasing when rp increases, so it is necessary to have:
%   fun_delta(rp_star) > 0: at the minimum altitude the achievable turning
%   angle is at least the required one;
%   fun_delta(1e10) < 0: for a very large rp (~Inf) the turning angle -> 0, 
%   so below the required one.
% Otherwise no root exists and NaN is returned.


if ~(isfinite(fun_delta(rp_star)) && isfinite(fun_delta(1e10)) && fun_delta(rp_star) > 0 && fun_delta(1e10) < 0)
    v_inf_min = NaN(3,1); 
    v_inf_plus= NaN(3,1); 
    rp= NaN; 
    delta= NaN; 
    deltavp= NaN; 
    vp_min_vec= NaN(3,1); 
    vp_plus_vec= NaN(3,1);
    return    % flyby not feasible
end


% Root search
rp_min = fzero(fun_delta, [rp_star, 1e10]);
rp = rp_min;


% From conservation of mechanical energy 
vp_min = sqrt(2*(norm(v_inf_min)^2 /2 + mu/rp));
vp_plus = sqrt(2*(norm(v_inf_plus)^2 /2 + mu/rp));


% At the pericentre the velocity is along theta direction, so along the 2nd 
% direction in the perifocal frame
vp_min_vec = vp_min * [0; 1; 0];   
vp_plus_vec = vp_plus * [0; 1; 0];

% The two pericentre velocities are parallel, so the impulsive delta_v to
% apply at pericentre is only the difference of their magnitudes
deltavp = norm(vp_min - vp_plus);

end