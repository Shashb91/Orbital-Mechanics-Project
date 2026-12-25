function [a, e, i, OM, om, theta] = car2kep (s, mu, tol)


% Function to convert Cartesian state vector into Keplerian elements 
% 
% PROTOTYPE
%   [a, e, i, OM, om, theta] = car2kep (s, mu)
%   [a, e, i, OM, om, theta] = car2kep (s, mu, tol)
%
% INPUT:
%   s       [6x1]         State of the body (rx, ry, rz, vx, vy, vz) [L, L/T]
%   mu      [1]           Gravitational parameter of the primary [L^3/T^2]
%   tol     [1]           Tolerance to verify singularities (AN OPTION, 
%                         OTHERWISE IT'S SET AUTOMATICALLY)
%
%
% OUTPUT:
%   a       [1]           Semi-major axis [L]
%   e       [1]           Eccentricity [-]
%   i       [1]           Inclination angle [rad]
%   OM      [1]           Right ascension of the ascending node angle [rad]
%   om      [1]           Argument of pericentre angle [rad]
%   theta   [1]           True anomaly angle [rad]
%
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


    if (nargin < 3 || isempty(tol))     
        tol = 1e-8; 
    end
    
    % I create an anonymous function to be sure that the argument of
    % trigonometric functions is between -1 and 1 (otherwise I obtain NaN)

    clip = @(x) max(-1, min(1, x));

    % Position and velocity vectors
    r = s(1:3);
    v = s(4:6);

    % Computation of their modulus
    r_norm = norm(r);
    r_unitvector = r/r_norm;
    v_norm = norm(v);

    % Radial component of velocity
    vr = dot(v,r) / r_norm;

    % Angular momentum and its modulus
    h = cross(r, v);
    h_norm = norm(h);
    hunitvector = h/h_norm;

    % Inclination angle i
    i = acos(clip(hunitvector(3)));

    % Node vector and its modulus
    z = [0; 0; 1];
    nodeVector = cross(z, h);
    nodeNorm = norm(nodeVector);

    % Right ascension of ascending node, OM, and verify singularity

    if (i<tol || abs(i-pi)< tol)    % I have singularity if i = 0 or i = pi
        OM = 0;
        Nunitvector = [1, 0, 0]';
    else
        Nunitvector = nodeVector/nodeNorm;
        OM = acos(clip(Nunitvector(1)));
        if Nunitvector(2)< 0
            OM = 2*pi - acos(clip(Nunitvector(1)));
        end
    end


    % Eccentricity vector and modulus
    eccentricityVector = ((v_norm^2 - mu / r_norm) .* r - r_norm*vr .* v) ./ mu;
    e = norm(eccentricityVector);

    % Argument of pericentre, om, and verify singularity
    if (e<tol)    
        om = 0;
        eunitvector = Nunitvector;
    else
        eunitvector = eccentricityVector/e;
        om = acos(clip(dot(Nunitvector,eunitvector)));
        if eccentricityVector(3)< 0
            om = 2*pi - om;
        end
    end

    % True anomaly
    theta = acos(clip(dot(eunitvector, r_unitvector)));

    if e< tol    % Circular orbits
        if dot(cross(eunitvector,r_unitvector), hunitvector) <0   % to verify 
            % in which part of orbit I am:
            % I have theta between e_unitvector and r_unitvector,
            % h_unitvector is perpendicular at both e and r, so e cross r =
            % sin(theta) scalar h, so sin(theta) = (e cross r) scalar h. If
            % sin > 0, theta is between 0 and pi and I obtain it with acos, 
            % otherwise I have theta between pi and 2*pi, so I use 2*pi -
            % acos().
            theta = 2*pi - theta;
        end
    else
    if vr < 0 
        theta = 2*pi - theta;
    end
    end

    % Semi-major axis
    a = 1 / (2 / r_norm - v_norm^2 / mu);

end