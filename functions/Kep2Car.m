function [r, v] = Kep2Car(varargin)
%KEP2CAR Keplerian elements -> Cartesian state
%
% PROTOTYPE:
%   [r, v] = kep2car(kep, mu)                    % kep [6xN] (or 6x1 / 1x6)
%   [r, v] = kep2car(a, e, i, OM, om, th, mu)    % scalar form (still supported)
%
% INPUT:
%   kep [6xN] Keplerian elements, one column per epoch:
%             [a; e; i; OM; om; th]               [km, -, rad, rad, rad, rad]
%             A single 1x6 row vector is also accepted.
%   mu  [1]   Gravitational parameter of the primary  [km^3/s^2]
%
% OUTPUT:
%   r   [3xN] Position vectors (one column per epoch) [km]
%   v   [3xN] Velocity vectors                        [km/s]
%
% CONTRIBUTORS:
%   Shashankan BALASSOUPRAMANIANE
%

% ---- Parse inputs --------------------------------------------------------
if nargin == 7
    kep = [varargin{1:6}];
    kep = kep(:);
    mu  = varargin{7};
elseif nargin == 2
    kep = varargin{1};
    mu  = varargin{2};
    if size(kep, 1) ~= 6
        if size(kep, 2) == 6 && size(kep, 1) == 1
            kep = kep(:);              % single 1x6 row -> 6x1
        else
            error('kep2car: kep must be 6xN (one column per epoch).');
        end
    end
else
    error('kep2car: use kep2car(kep, mu) or kep2car(a, e, i, OM, om, th, mu).');
end

a  = kep(1, :);  e  = kep(2, :);  i  = kep(3, :);
OM = kep(4, :);  om = kep(5, :);  th = kep(6, :);

% ---- Perifocal state -----------------------------------------------------
p = a .* (1 - e.^2);
rmag = p ./ (1 + e .* cos(th));
rP = rmag .* cos(th);   rQ = rmag .* sin(th);
k  = sqrt(mu ./ p);
vP = -k .* sin(th);     vQ = k .* (e + cos(th));

cO = cos(OM); sO = sin(OM); ci = cos(i); si = sin(i); cw = cos(om); sw = sin(om);
P = [ cO.*cw - sO.*sw.*ci;
    sO.*cw + cO.*sw.*ci;
    sw.*si ];
Q = [-cO.*sw - sO.*cw.*ci;
    -sO.*sw + cO.*cw.*ci;
    cw.*si ];

r = P .* rP + Q .* rQ;
v = P .* vP + Q .* vQ;
end
