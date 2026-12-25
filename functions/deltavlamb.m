function [deltavtot, deltav1, deltav2, A, car1, car2, kep1, kep2, v1T_all, v2T_all, TPAR_tpar] = deltavlamb(t1, t2, IDbody1, typen1, IDbody2, typen2, orbitType)

% FUNCTION FOR CALCULATION OF DELTAV OF LAMBERT'S ARC BETWEEN 2 GENERIC
% BODIES (PLANETS OR ASTEROIDS) OVER A GRID OF DATES OF DEPARTURE AND
% ARRIVAL
%
% PROTOTYPE
%   [deltavtot, deltav1, deltav2, A, car1, car2, kep1, kep2, v1T_all, v2T_all, ...
%   TPAR_tpar] = deltavlamb(t1, t2, IDbody1, typen1, IDbody2, typen2, orbitType)
% 
% CASE OF ZERO REVOLUTION (number of revolutions in lambertMR is set to 0)
% 
% INPUT
%
% t1            [1 x N1]        Row vector of departure dates                               [days MJD2000]
% t2            [1 x N2]        Row vector of arrival dates                                 [days MJD2000]
%                               In the function they are converted in seconds for LambertMR
% IDbody1       [1]             ID number of the departure body (planet or asteroid)
% typen1        [1]             Type of departure body: 1 = planet (uplanet), 
%                               0 = asteroid (ephAsteroids)
% IDbody2       [1]             ID number of the arrival body (planet or asteroid)
% typen2        [1]             Type of arrival body: 1 = planet (uplanet), 
%                               0 = asteroid (ephAsteroids)
% orbitType     [1]             Logical variable defining whether transfer is
%                               0: direct transfer from R1 to R2 (counterclockwise)
%                               1: retrograde transfer from R1 to R2 (clockwise)
%
%
% OUTPUT
%
% deltavtot      [N1 x N2]      Modulus of deltav tot = deltav1 + deltav2                   [km/s]  
% deltav1        [N1 x N2]      Modulus of deltav @ departure |VI - v1|                     [km/s]
% deltav2        [N1 x N2]      Modulus of deltav @ arrival |VF - v2|                       [km/s]
% A              [N1 x N2]      Semi-major axis of each Lambert arc                         [km]
% car1           [6x1]          Cartesian state [r;v] of body 1 at the last t1              [km; km/s]
% car2           [6x1]          Cartesian state [r;v] of body 2 at the last t2              [km; km/s]
% kep1           [6x1]          Keplerian elements of body 1 at the last t1               
% kep2           [6x1]          Keplerian elements of body 2 at the last t2
% v1T_all        [N1 x N2 x 3]  Transfer velocity at departure (VI)                         [km/s]
% v2T_all        [N1 x N2 x 3]  Transfer velocity at arrival (VF)                           [km/s]
% TPAR_tpar      [N1 x N2]      Parabolic time of flight returned by lambertMR              [s]
%
%
% NOTE: Cells in which lambertMR returns ERROR ~= 0 are left in NaN in all the outputs.       
% 
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


N1 = size(t1,2);   N2 = size(t2,2);

% If Lambert fails (ERROR ~= 0), it's more convenient to initialize the 
% variables at NaN, not at zero, otherwise it's difficult to understand 
% where the errors are. In this way, eventual errors aren't considered for
% any plots or to find the minimum of deltavtot (for example)

deltavtot = nan(N1, N2);   deltav1 = nan(N1, N2);   deltav2 = nan(N1, N2);
A = nan(N1, N2);   TPAR_tpar = nan(N1, N2);
v1T_all = nan(N1, N2, 3);    v2T_all = nan(N1, N2, 3);

% Gravitational parameter of the Sun [km^3/s^2]. It is fixed because
% uplanet and ephAsteroids are Sun-centred and use muSun
mu = astroConstants(4);

for i=1:size(t1,2)

    if  typen1 == 1
        kep1 = uplanet(t1(i), IDbody1);
    elseif typen1 == 0   % I consider the case of asteroids (apart from the first 10 asteroids that have the same number of planets)
        kep1 = ephAsteroids(t1(i), IDbody1);
    end

    car1 = kep2car(kep1(1), kep1(2), kep1(3), kep1(4), kep1(5), kep1(6), mu);
    
    % Velocity of body 1 at t1(i) wrt Sun
    v1 = car1(4:6);    


    for j=1:size(t2,2)
            if typen2 == 1 
                kep2 = uplanet(t2(j), IDbody2);
            elseif typen2 == 0
                kep2 = ephAsteroids(t2(j), IDbody2);
            end

            car2 = kep2car(kep2(1), kep2(2), kep2(3), kep2(4), kep2(5), kep2(6), mu);
           
            % Velocity of body 2 at t2(j) wrt Sun
            v2 = car2(4:6);

            deltat = (t2(j) - t1(i)) * 86400;
            [a,~,~,ERROR,VI,VF,TPAR,~] = lambertMR(car1(1:3),car2(1:3),deltat,mu,orbitType,0,0,0);
            
            if ERROR ~= 0 
                continue
            end

        A(i,j) = a;
        TPAR_tpar(i,j) = TPAR;

        % Velocities of s/c on the Lambert arc wrt Sun
        VI = VI(:);
        VF = VF(:);

        v1T_all(i,j,:) = VI;
        v2T_all(i,j,:) = VF;

        deltav1(i,j) = norm(VI - v1);
        deltav2(i,j) = norm(VF - v2);
        deltavtot(i,j) = deltav1(i,j) + deltav2(i,j);

    end
end

end