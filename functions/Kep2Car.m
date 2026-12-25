function [s] = kep2car (a, e, i, OM, om, theta, mu)

% Function to convert Keplerian elements into Cartesian state vector
% 
% PROTOTYPE
%   [s] = kep2car (a, e, i, OM, om, theta, mu)
%
% INPUT:
%   a       [1]           Semi-major axis [km]
%   e       [1]           Eccentricity [-]
%   i       [1]           Inclination angle [rad]
%   OM      [1]           Right ascension of the ascending node angle [rad]
%   om      [1]           Argument of pericentre angle [rad]
%   theta   [1]           True anomaly angle [rad]
%   mu      [1]           Gravitational parameter of the primary [km^3/s^2]
%
% OUTPUT:
%   s       [6x1]         State of the body (rx, ry, rz, vx, vy, vz) [km, km/s]
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


% Rotations matrix  (from ECIEq reference frame to perifocal frame) 
R_OM = [cos(OM),sin(OM),0;...
    -sin(OM),cos(OM),0;...
    0, 0, 1];

R_j = [1,0,0;...
    0,cos(i),sin(i);...
    0, -sin(i),cos(i)];

R_w = [cos(om),sin(om),0;...
    -sin(om),cos(om),0;...
    0, 0, 1];

% Total matrix
R_trasf = R_w * R_j * R_OM;

% Position and velocity in the perifocal reference frame
P = a*(1 - e^2);                                               % Semilatus rectum
R = P/(1 + e*cos(theta));                                      % Modulus of position vector 
r_p = [R * cos(theta); R * sin(theta); 0];                     % Position vector in the perifocal reference frame
v_p = [-sqrt(mu/P)*sin(theta); sqrt(mu/P)*(e+cos(theta)); 0];  % Velocity vector in the perifocal reference frame


% Position and velocity in the celestial reference frame
rr = R_trasf' * r_p;   % I transpose the matrix because I pass from perifocal 
% frame to ECIEq reference frame)
vv = R_trasf' * v_p;

s = [rr;vv];

end