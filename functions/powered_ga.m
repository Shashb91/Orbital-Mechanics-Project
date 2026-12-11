function [dv_ga, rp, delta] = powered_ga(vinf_m, vinf_p, mu, rp_max)
%Returns the cost of a gravity assisted manoeuvre
%
% PROTOTYPE:
%   [dv_ga, rp, delta] = powered_ga(vinf_m, vinf_p, mu, rp_max)
%
% INPUT:
%   vinf_m [3] velocity at the start of the fly-by [km/s]
%   vinf_p [3] velocity at the end of the fly-by   [km/s]
%   mu [1] gravitational parameter of the central body [km^3/s^2]
%   rp_max [1] maximum fly-by radius [km]
%
% OUTPUT:
%   dv_ga [3] cost of the manoeuvre [km/s]
%   rp [1] fly-by radius [km]
%   delta [1] angle between vinf_m and vinf_p [rad]
%
% CONTRIBUTORS:
%   Group 2603
%
% VERSIONS:
%   2026-11-27: First version
delta = acos(dot(vinf_m,vinf_p)/(norm(vinf_m)*norm(vinf_p)));

func = @(rp, v) 2*asin(1./(1 + rp*norm(v)^2/mu)); 
func2 = @(rp) 0.5*(func(rp, vinf_m) + func(rp,vinf_p)) - delta;

if func2(rp_max) < 0
rp = fzero(func2, [0 rp_max]);
vp = @(v) sqrt(norm(v)^2 + 2*mu/rp);
dv_ga = abs(vp(vinf_m) - vp(vinf_p));
else
rp = NaN; dv_ga= NaN;
end
end