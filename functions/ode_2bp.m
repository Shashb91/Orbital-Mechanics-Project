function dy = ode_2bp( ~, y, mu )

% ode_2bp ODE system for the two-body problem (Keplerian motion)
%
% PROTOTYPE
%   dy = ode_2bp( t, y, mu )
%
% INPUT:
%   t   [1]       Time (can be omitted, as the system is autonomous) [s]
%   y   [6x1]     State of the body (rx, ry, rz, vx, vy, vz) [km, km/s]
%   mu  [1]      Gravitational parameter of the primary [km^3/s^2]
%
% OUTPUT:
%   dy  [6x1]    Derivative of the state [km/s^2, km/s^3]
%
% ------------------------------------------------------------------------
% 
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version

% Position and velocity
r = y(1:3);
v = y(4:6);

% Distance from the primary
rnorm = norm(r);

% Set the derivatives of the state
dy = [  v
    (-mu/rnorm^3)*r ];
end