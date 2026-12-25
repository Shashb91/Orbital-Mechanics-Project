function [r,v, kep] = state_pl(t, ID, mu)

% Heliocentric state of a planet [km, km/s] at epoch t [MJD2000]
%
% PROTOTYPE
%   [r,v, kep] = state_pl(t, ID, mu)
% 
% INPUT
%
% t     [1]     Epoch in MJD2000 
% ID    [1]     Identifier number of the planet (as defined by uplanet)
% mu    [1]     Sun planetary constant [km^3/s^2]
%
% OUTPUT
% 
% r     [3x1]   Heliocentric position vector [km]
% v     [3x1]   Heliocentric velocity vector [km/s]
% kep   [1x6]   Keplerian elements at epoch t (a, e, i, OM, om, theta)
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


[kep, ~] = uplanet(t, ID);
[s] = kep2car(kep(1), kep(2), kep(3), kep(4), kep(5), kep(6), mu);

r = s(1:3);
v = s(4:6);

end