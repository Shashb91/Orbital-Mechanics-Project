function ORBIT = resOrbit(r0, v0, t_inter, mu, nPoints)
% orbit_res - Propagates the unperturbed two-body problem
%   ORBIT = orbit_res(r0, v0, t_inter)            (Earth)
%   ORBIT = orbit_res(r0, v0, t_inter, mu)        (any primary)
%   ORBIT = orbit_res(r0, v0, t_inter, mu, nPoints)
%
%   r0 [km], v0 [km/s], t_inter = [t_start, t_end] in seconds.
%   t_end < t_start is allowed -> backward propagation.
%   ORBIT.r (N x 3), ORBIT.v (N x 3), ORBIT.t (N x 1)

if nargin < 4 || isempty(mu)
    mu = astroConstants(13);
end
if nargin < 5
    nPoints = 5000;
end

y0 = [r0(:); v0(:)];

% Two-body equations of motion: r_ddot = -mu r / |r|^3
f = @(~, y) [y(4:6); -mu * y(1:3) / norm(y(1:3))^3];

options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
tSample = linspace(t_inter(1), t_inter(2), nPoints);
[t, y] = ode113(f, tSample, y0, options);

ORBIT = struct('r', y(:,1:3), 'v', y(:,4:6), 't', t);
end
