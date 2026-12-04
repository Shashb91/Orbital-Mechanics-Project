function [V1, V2, ok] = lambert_arc(r1, r2, tof, mu)
%LAMBERT_ARC Single-revolution prograde Lambert arc (wrapper of lambertMR)
%
% PROTOTYPE:
%   [V1, V2, ok] = lambert_arc(r1, r2, tof, mu)
%
% INPUT:
%   r1   [3x1] Initial position                        [km]
%   r2   [3x1] Final position                          [km]
%   tof  [1]   Time of flight                          [s]
%   mu   [1]   Gravitational parameter of the primary  [km^3/s^2]
%
% OUTPUT:
%   V1   [3x1] Velocity on the arc at r1               [km/s]
%   V2   [3x1] Velocity on the arc at r2               [km/s]
%   ok   [1]   true if lambertMR converged (error flag = 0)
%
% CONTRIBUTORS:
%   Group 2603
%
% VERSIONS:
%   2026-11-27: First version

% orbitType = 0 (prograde), Nrev = 0, Ncase = 0, optionsLMR = 0 (no display)
[~, ~, ~, err, V1, V2] = lambertMR(r1(:)', r2(:)', tof, mu, 0, 0, 0, 0);
V1 = V1(:);
V2 = V2(:);
ok = (err == 0) && all(isfinite([V1; V2]));
end
