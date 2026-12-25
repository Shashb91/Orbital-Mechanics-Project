%% InterplanetaryMission_group_2603
% 
% Assignment 1 - Interplanetary Explorer Mission
%
% Main script: preliminary mission analysis of the transfer from asteroid
% 21116 to Mercury with a powered gravity assist @ Mars, using the method
% of patched conics
%
% USAGE: 
% Run the script section by section or all at once. 
% It requires the auxiliary functions provided in WeBeep (astroConstants,
% uplanet, ephAsteroids, lambertMR, date2mjd2000, mjd20002date) and the functions in
% Code\Assignment1\functions\ (deltavlamb, car2kep, kep2car, state_pl,
% state_ast, ode_2bp, buildTable, ga_interplanetary, powered_gravity_assist,
% report_figures).
%
% INPUT:
% None: mission data are defined inside the script.
% 
% OUTPUT: 
% (printed)
% Synodic periods: asteroid-Mars (Tsyndep) and Mars-Mercury (Tsyndep2) [years];
% Minimum deltav_tot [km/s] of the four direct (0) / retrograde (1) 
%   combinations of the two legs;
% Best combination of orbitType1 and orbitType2 found;
% Tab1, Tab2, Tab3, Tab4: tables of the best solutions found for the coarse
%   grid and the three refined grids (tdep, tga, tarr [y m d h min s], 
%   dv_dep, dv_ga, dv_arr, dv_tot [km/s], rp [km], TOF1, TOF2 [days]), time 
%   step used [days] and flyby altitude for each grid [km];
% Keplerian elements of the two heliocentric Lambert arcs (a [km], e [-], i,
%   OM, om, theta [deg]) and TOF1, TOF2 [days];
% Flyby: required turning angle delta_req and obtained one [deg]; altitude of
%   the closest approach [km]; flyby duration within the SOI [h min s] and 
%   ratio with the total TOF [%]; deltav_fb and deltav_ga [km/s] with their 
%   ratio and percentage; distance s/c - Mars @ tga and s/c - Mercury 
%   @ tarr from the propagated nominal Lambert arcs [km];
% Failed PGA: nominal vs the new turning angle and their difference [deg];
%   Keplerian elements of the new leg 2 (a [km], e [-], angles [deg], TOF 
%   in [days]); 
%   distance s/c - Mercury @ nominal tarr [km]; s/c position error wrt Mercury 
%   @ nominal tarr, in the radial, transverse, out-of-plane reference frame 
%   of Mercury [km]; 
% v_inf+ nominal and modified (vector and magnitude) [km/s], |deltaV_helio|
%   between modified and nominal leg 2 [km/s].
% 
% (plotted)
% Minimum deltav_tot over tdep as a function of TOF1 and TOF2 [km/s, days]:
%   preliminary search (contourf) and coarse grid (contourf and surface);
% Heliocentric trajectory (3D): orbits of asteroid, Mars and Mercury, Sun,
%   Lambert legs 1 and 2, positions @ tdep, tga, tarr [km];
% Flyby hyperbolas (incoming and outcoming arcs, asymptotes, pericentre) in
%   the perifocal reference frame, in Mars radii, with annotation of delta,
%   e, a;
% Heliocentric trajectory with failed PGA (nominal vs new leg 2, end points
%   of the arcs);
% Zoom near Mercury at nominal tarr: nominal vs modified leg 2;
% Flyby hyperbolas nominal vs modified (new pericentre altitude), with
%   annotation of delta, e, a, Delta_delta and deltahp
% Figures of the report, saved as PDF (see report_figures): porkchop plots of
%   the two legs, heliocentric trajectory, flyby hyperbola
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version

%% Comparison direct / retrograde combinations

clc
clear variables

% PATHS (work both for the whole script and for a single section):
% Code\functions contains the functions of the group, ..\functions contains
% the functions provided in WeBeep
mainName = 'InterplanetaryMission_group_2603.m';
mainDir = pwd;
if ~isfile(fullfile(mainDir, mainName))
    mainDir = fileparts(which(mainName));
end
addpath(genpath(fullfile(mainDir, '..', 'functions')))
addpath(fullfile(mainDir, 'functions'))          % added last, so it has priority

muSun = astroConstants(4);

IDbodydep = 21116;          % Asteroid
typendep = 0;
IDbodyga = 4;               % Mars
typenga = 1;
IDbodyarr = 1;              % Mercury
typenarr = 1;


% CHOICE OF TIME WINDOWS:
% tdep over the first 2 synodic periods asteroid-Mars ( ~ 8 years);
% TOF1, TOF2 bounds from preliminary cost plots. 

% Computations of synodic periods
t1_min = date2mjd2000([2030 1 1 0 0 0]);
t3_max = date2mjd2000([2060 1 1 0 0 0]);

kep1 = ephAsteroids(t1_min, IDbodydep);
kep2 = uplanet(t1_min, IDbodyga);
kep3 = uplanet(t1_min, IDbodyarr);

T1 = 2*pi * sqrt(kep1(1)^3 / muSun);                  % orbital period of asteroid [s]
T2 = 2*pi * sqrt(kep2(1)^3 / muSun);                  % orbital period of Mars [s]
T3 = 2*pi * sqrt(kep3(1)^3 / muSun);                  % orbital period of Mercury [s]

Tsyndep = T1 * T2 / abs(T1-T2) / (86400*365.25)       % years ~ 4.0213 
Tsyndep_days = Tsyndep * 365.25;      % in days 
Tsyndep2 = T2 * T3 / abs(T2-T3) / (86400*365.25)      % years ~ 0.2762

% Gravitational parameter and mean radius of Mars (fly-by planet)
mup = astroConstants(14);
Rp = astroConstants(24);

% Altitude of fly-by
h_atm = 160;   % km 

% Loop to estimate the order of magnitude of the four combinations of
% direct / retrograde transfers (0 = direct, 1 = retrograde) and to identify 
% properly TOF ranges. 
% A coarse grid is used.
combos = [0 0; 0 1; 1 0; 1 1];
ncycles = 2;                          % only the first 2 cycles  
dtCmp = 40;
tof1Cmp = 20 : dtCmp : 1.5e3;
tof2Cmp = 40 : dtCmp/2 : 1e3;
dvCmp = inf(size(combos,1),1);
tdepCmp = t1_min : dtCmp : t1_min + ncycles * Tsyndep_days;

for m=1:size(combos,1)
    ot1 = combos(m,1);
    ot2 = combos(m,2);
    DVw = inf(numel(tof1Cmp), numel(tof2Cmp));
    for i = 1 : numel(tdepCmp)
        for j = 1:numel(tof1Cmp)
            tgaCmp = tdepCmp(i) + tof1Cmp(j);
            for k = 1:numel(tof2Cmp)
                tarrCmp = tgaCmp + tof2Cmp(k);
                if tarrCmp > t3_max
                   continue 
                end
                [deltav_totCmp, ~, ~, ~, ~, flagCmp] = ga_interplanetary (tdepCmp(i), tgaCmp, mup, IDbodydep, IDbodyga, typendep, typenga, ot1, tarrCmp, IDbodyarr, typenarr, ot2, Rp, h_atm);
                if flagCmp == 0 && deltav_totCmp < DVw(j, k)
                   DVw(j, k) = deltav_totCmp;
                end
            end
        end
    end
    dvCmp(m) = min(DVw(:));
    if dvCmp(m) == min(dvCmp)
        DVbest = DVw;
    end
end

[dvBest, mbest] = min(dvCmp);

if isinf(dvBest)
    error ('No valid solution!\n');
end

orbitType1 = combos(mbest,1);
orbitType2 = combos(mbest,2);
disp(table(combos(:,1), combos(:,2), dvCmp, 'VariableNames',{'OrbitType1' , ...
    'OrbitType2', 'deltav_tot'}))

DVbest(isinf(DVbest)) = NaN;
figure
contourf(tof2Cmp, tof1Cmp, DVbest, 30, 'LineStyle', 'none')
cb = colorbar; cb.Label.String = '\Deltav_{tot} [km/s]';
xlabel('TOF_2 [days]'), ylabel('TOF_1 [days]')
title('Preliminary search: wide TOF ranges')

%% Coarse grid (best combination)

% The best transfer combination found above
fprintf('Best combination: orbitType1 = %d, orbitType2 = %d.\n', orbitType1, orbitType2);

dtC1 = 17;   % as first grid, a coarse grid

tof1 = 100 : dtC1 : 1100;        % Bounds chosen from preliminary cost plot
tof2 = 80 : dtC1/4 : 900;      

res = NaN(ncycles, 9);
DVmap = inf(numel(tof1), numel(tof2));

for c=1:ncycles
    tdep = t1_min + (c-1) * Tsyndep_days : dtC1 : t1_min + c*Tsyndep_days;
    best = Inf;
    for i = 1 : numel(tdep)
        for j = 1:numel(tof1)
            tga = tdep(i) + tof1(j);
            for k = 1:numel(tof2)
                tarr = tga + tof2(k);

                if tarr > t3_max
                    continue 
                end

                [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ga_interplanetary (tdep(i), tga, mup, IDbodydep, IDbodyga, typendep, typenga, orbitType1, tarr, IDbodyarr, typenarr, orbitType2, Rp, h_atm);
                if flag ~= 0, continue, end  
                
                if deltav_tot < best
                    best = deltav_tot;
                    res(c,:) = [c deltav_tot deltavdep deltavga deltavarr rp tdep(i) tof1(j) tof2(k)];
                end
                if deltav_tot < DVmap(j,k)
                    DVmap(j,k) = deltav_tot;
                end
            end
        end
     end
end

% Minimum over tdep: Δv_tot(TOF1, TOF2), considering, for each (TOF1, TOF2), 
% the lowest value among all departure dates of the first two synodic
% periods 
D = DVmap;  D(isinf(D)) = NaN;
figure
contourf(tof2, tof1, D, 30); cb = colorbar; cb.Label.String = '\Deltav_{tot} [km/s]';
xlabel('TOF_2 [days]'), ylabel('TOF_1 [days]')
title('Minimum \Deltav_{tot} over t_{dep}')

Tab1 = buildTable(res, Rp, dtC1);
fprintf('Altitude of flyby: %.2f km\n',Tab1.altitude_km)

figure
surf(tof2, tof1, D, 'EdgeColor', 'none')   
xlabel('TOF_2 [days]')
ylabel('TOF_1 [days]')
zlabel('\Deltav_{tot} [km/s]')
title('Minimum \Deltav_{tot} over t_{dep}')
cb = colorbar; cb.Label.String = '\Deltav_{tot} [km/s]';
view(45, 30) 

%% Finest grid search

% From coarse grid (time intervals of 2 months and half around found dates)
dtC2 = 5;
ddays = 37;

[~, cbest] = min(Tab1.dv_tot);
tdep = Tab1.tdep_mjd2000(cbest) - ddays : dtC2 : Tab1.tdep_mjd2000(cbest) + ddays;
tdep = tdep(tdep >= t1_min);
tga = Tab1.tga_mjd2000(cbest) - ddays : dtC2 : Tab1.tga_mjd2000(cbest) + ddays;
tarr = Tab1.tarr_mjd2000(cbest) - ddays : dtC2/2 : Tab1.tarr_mjd2000(cbest) + ddays;
tarr = tarr(tarr <= t3_max);

res = NaN(1,8);
best = Inf;

for i = 1 : numel(tdep)
    for j = 1:numel(tga)
       for k = 1:numel(tarr)
            
            [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ga_interplanetary (tdep(i), tga(j), mup, IDbodydep, IDbodyga, typendep, typenga, orbitType1, tarr(k), IDbodyarr, typenarr, orbitType2, Rp, h_atm);

            if flag ~=0
                continue
            end

            if deltav_tot < best
                best = deltav_tot;
                res(:) = [deltav_tot deltavdep deltavga deltavarr rp tdep(i) tga(j) - tdep(i) tarr(k) - tga(j)];
            end

        end
    end
end

Tab2 = buildTable(res, Rp, dtC2);
fprintf('Altitude of flyby: %.2f km\n',Tab2.altitude_km)

%% Finest grid #2

% From finest grid #1 (time intervals of 2 months around found dates):
dtC3 = 1;
ddays = 30;

tdep = Tab2.tdep_mjd2000 - ddays : dtC3 : Tab2.tdep_mjd2000 + ddays;
tdep = tdep(tdep >= t1_min);
tga = Tab2.tga_mjd2000 - ddays : dtC3 : Tab2.tga_mjd2000 + ddays;
tarr = Tab2.tarr_mjd2000 - ddays : dtC3/2 : Tab2.tarr_mjd2000 + ddays;
tarr = tarr(tarr <= t3_max);
res = NaN(1, 8);
best = Inf;

for i = 1 : numel(tdep)
    for j = 1:numel(tga)
        for k = 1:numel(tarr)

            [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ga_interplanetary (tdep(i), tga(j), mup, IDbodydep, IDbodyga, typendep, typenga, orbitType1, tarr(k), IDbodyarr, typenarr, orbitType2, Rp, h_atm);

            if flag ~=0
                continue
            end

            if deltav_tot < best
                best = deltav_tot;
                res(:) = [deltav_tot deltavdep deltavga deltavarr rp tdep(i) tga(j) - tdep(i) tarr(k) - tga(j)];
            end

        end
    end
end

Tab3 = buildTable(res, Rp, dtC3);
fprintf('Altitude of flyby: %.2f km\n',Tab3.altitude_km)

%% Finest grid #3

% From finest grid #2 (time intervals of 10 days around found dates):
dtC4 = 0.5;
ddays = 5;

tdep = Tab3.tdep_mjd2000 - ddays : dtC4 : Tab3.tdep_mjd2000  + ddays;
tdep = tdep(tdep >= t1_min);
tga = Tab3.tga_mjd2000 - ddays : dtC4 : Tab3.tga_mjd2000 + ddays;
tarr = Tab3.tarr_mjd2000 - ddays : dtC4/2 : Tab3.tarr_mjd2000 + ddays;
tarr = tarr(tarr <= t3_max);
res = NaN(1, 8);
best = Inf;

for i = 1 : numel(tdep)
    for j = 1:numel(tga)
        for k = 1:numel(tarr)

            [deltav_tot, deltavdep, deltavga, deltavarr, rp, flag] = ga_interplanetary (tdep(i), tga(j), mup, IDbodydep, IDbodyga, typendep, typenga, orbitType1, tarr(k), IDbodyarr, typenarr, orbitType2, Rp, h_atm);

            if flag ~=0
                continue
            end

            if deltav_tot < best
                best = deltav_tot;
                res(:) = [deltav_tot deltavdep deltavga deltavarr rp tdep(i)  tga(j)-tdep(i)  tarr(k) - tga(j)];
            end

        end
    end
end

Tab4 = buildTable(res, Rp, dtC4);
fprintf('Altitude of flyby: %.2f km\n',Tab4.altitude_km)

%% Heliocentric arcs 

fprintf('\n - HELIOCENTRIC ARCS - \n\n')
% Times of departure, powered gravity assist and arrival
tdep = res(6);   tga = tdep + res(7);   tarr = tga + res(8);

% Tofs in seconds
tof1 = res(7) * 86400;    tof2 = res(8) * 86400;

% Characterization of the interplanetary transfer arcs
% States
[r1, v1, kep1] = state_ast(tdep, IDbodydep,muSun);
[r2, v2, kep2] = state_pl(tga,  IDbodyga,muSun);
[r3, v3, kep3] = state_pl(tarr, IDbodyarr,muSun);

% Lambert arcs 
[A1,~,E1,~,VI1,VF1,~,~] = lambertMR(r1',r2',tof1,muSun,orbitType1,0,0,0);
[A2,~,E2,~,VI2,VF2,~,~] = lambertMR(r2',r3',tof2,muSun,orbitType2,0,0,0);

VI1 = VI1(:); 
VF1 = VF1(:); 
VI2 = VI2(:); 
VF2 = VF2(:); 
s1 = [r1; VI1];
[~, ~, i1, OM1, om1, theta1] = car2kep (s1, muSun);
s2 = [r2; VI2];
[~, ~, i2, OM2, om2, theta2] = car2kep (s2, muSun);

fprintf('Leg 1: a = %.4e km, e = %.4f, i = %.2f deg, OM = %.2f deg, om = %.2f deg, theta = %.2f deg, TOF = %.2f days\n', A1, E1, rad2deg(i1), rad2deg(OM1), rad2deg(om1), rad2deg(theta1), res(7));
fprintf('Leg 2: a = %.4e km, e = %.4f, i = %.2f deg, OM = %.2f deg, om = %.2f deg, theta = %.2f deg, TOF = %.2f days\n', A2, E2, rad2deg(i2), rad2deg(OM2), rad2deg(om2), rad2deg(theta2), res(8));

% Plots
% Orbits of asteroid, Mars and Mercury: sampled from Keplerian elements
% given by ephAsteroids / uplanet
thv = linspace(0, 2 * pi, 1e3);
Y1 = zeros(numel(thv), 6);    Y2 = Y1;  Y3 = Y1;

for n=1:numel(thv)
    Y1(n,:) = kep2car(kep1(1), kep1(2), kep1(3), kep1(4), kep1(5), thv(n), muSun);
    Y2(n,:) = kep2car(kep2(1), kep2(2), kep2(3), kep2(4), kep2(5), thv(n), muSun);
    Y3(n,:) = kep2car(kep3(1), kep3(2), kep3(3), kep3(4), kep3(5), thv(n), muSun);
end

figure
plot3( Y1(:,1), Y1(:,2), Y1(:,3), '--r' )
hold on 
plot3( Y2(:,1), Y2(:,2), Y2(:,3), '--c' )
plot3( Y3(:,1), Y3(:,2), Y3(:,3), '--g' )
grid on

RSun = astroConstants(3);   
[Xs, Ys, Zs] = sphere(100);
kSun = 10;   % to better visualize the Sun 
surf(RSun * kSun *Xs, RSun * kSun*Ys, RSun * kSun*Zs, 'FaceColor','y', 'EdgeColor','none', ...
    'DisplayName','Sun');
axis equal

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);
tspanL1 = linspace(0, tof1, 1e3);
[~, YL] = ode113(@(t,y) ode_2bp(t,y,muSun), tspanL1, s1, options);

plot3( YL(:,1), YL(:,2), YL(:,3), 'b', 'LineWidth',2)

tspanL2 = linspace(0, tof2, 1e3);
[~, YL2] = ode113(@(t,y) ode_2bp(t,y,muSun), tspanL2, s2, options);

plot3(YL2(:,1), YL2(:,2), YL2(:,3), 'Color', [0 0.5 0.5], 'LineWidth', 2)

plot3(r1(1), r1(2), r1(3), '*k')
plot3(r2(1), r2(2), r2(3), '*m')
plot3(r3(1), r3(2), r3(3), '*r')

xlabel ('X [km]')
ylabel ('Y [km]')
zlabel ('Z [km]')
title ('Trajectory of the spacecraft (nominal one)')
legend ('Asteroid orbit', 'Mars orbit', 'Mercury orbit', 'Sun', 'Leg 1 Lambert', 'Leg 2 Lambert', 'Asteroid at tdep', 'Mars at tga', 'Mercury at tarr', Location='best')

%% Flyby (powered gravity assist)

fprintf('\n - FLYBY  - \n\n')
v_inf_min = VF1 - v2;    v_inf_plus = VI2 - v2;    
vm = norm(v_inf_min);    vp = norm(v_inf_plus);
rp_ga = res(5);

delta_req = atan2(norm(cross(v_inf_min, v_inf_plus)), dot(v_inf_min, v_inf_plus));

delta_min = 2 * asin(1 / (1 + rp_ga * norm(v_inf_min)^2 / mup));
delta_plus = 2 * asin(1 / (1 + rp_ga * norm(v_inf_plus)^2 / mup));
fprintf('delta_req = %.4f deg, delta_obtained = %.4f deg\n', rad2deg(delta_req), rad2deg(0.5*(delta_min + delta_plus)));

hp_ga = rp_ga - Rp;
fprintf('Altitude of the closest approach: %.2f km\n', hp_ga);

vpm = sqrt(vm^2 + 2 * mup / rp_ga);         % speed at pericentre, incoming arc
vpp = sqrt(vp^2 + 2 * mup / rp_ga);         % speed at pericentre, outcoming arc

dv_ga_grid = res(3);
dv_fb = norm(v_inf_plus - v_inf_min);      % deltav of flyby 

% In the perifocal reference frame
rp_vec = [rp_ga;0;0];    
vp_min_vec = [0; vpm; 0];
vp_plus_vec = [0; vpp; 0];

e_min = 1 + rp_ga*(norm(v_inf_min)^2) / mup;
a_min = rp_ga / (1-e_min);

e_plus = 1 + rp_ga*(norm(v_inf_plus)^2) / mup;
a_plus = rp_ga / (1-e_plus);

th_inf_min = acos(-1/e_min);
th_inf_plus = acos(-1/e_plus);

% Computation of time duration of the flyby
rSOI = norm(r2) * (mup / muSun)^(2/5);   % km (Radius of the SOI of Mars)

F_min = acosh((1 - rSOI /a_min )/e_min);
F_plus = acosh((1 - rSOI /a_plus )/e_plus);
t1  = sqrt(-a_min^3 / mup ) * ( e_min* sinh(F_min) - F_min);
t2  = sqrt( -a_plus^3 / mup ) * ( e_plus* sinh(F_plus) - F_plus);
t_flyby = t1 + t2;
[hh, mm, ss] = hms(seconds(t_flyby));
fprintf('Time duration of flyby: %d h %d min %.2f s\n', hh, mm, ss);
ratio_times = (t_flyby / 86400) / (Tab4.TOF_tot_d);    % times in days
fprintf('Duration flyby / entire time of flight: %.4f %%\n', ratio_times * 100);


% Comparison between deltav_ga and deltav_fb in terms of percentage
fprintf('dv_fb: %.4f km/s\n', dv_fb);
fprintf('dv_ga: %.4f km/s\n', dv_ga_grid);
fprintf('dv_fb / dv_ga = %.4f ( dv_ga = %.4f %% of dv_fb) \n', dv_fb / dv_ga_grid, 100 * dv_ga_grid / dv_fb);

fprintf('Distance s/c - Mars @ tga = %.4e km\n', norm(YL(end,1:3)' - r2));
fprintf('Distance s/c - Mercury @ tarr = %.4e km\n', norm(YL2(end,1:3)' - r3));

% Zoom near Mars to better visualize the arcs (small deflection, so arcs 
% look like straight lines otherwise)
figure
t = linspace (0, 2*pi, 1e3);
fill (cos(t), sin(t), [0.8 0.45 0.3],  'EdgeColor','none', 'DisplayName','Mars')
hold on
axis equal
grid on
view(2)
xlabel('X [R_{Mars}]'); ylabel('Y [R_{Mars}]'); zlabel('Z [R_{Mars}]'); 

% Time to reach r = rplot (only for the plot) 
rplot = 5*Rp;
Fm = acosh((1 - rplot/a_min)/e_min);   Fp = acosh((1 - rplot/a_plus)/e_plus);
tin  = sqrt(-a_min^3/mup)*(e_min*sinh(Fm) - Fm);
tout = sqrt(-a_plus^3/mup)*(e_plus*sinh(Fp) - Fp);
tin_span = linspace(0, -tin, 1e3);
tout_span = linspace(0, tout, 1e3);

y01 = [rp_vec; vp_min_vec];
[ ~, Yh_in ] = ode113( @(t,y) ode_2bp(t,y,mup), tin_span, y01, options );
plot(Yh_in(:,1)/Rp,Yh_in(:,2)/Rp, '-', 'Color', [0 0.5 0.5])

y02 = [rp_vec; vp_plus_vec];
[ ~, Yh_out ] = ode113( @(t,y) ode_2bp(t,y,mup), tout_span, y02, options );
plot(Yh_out(:,1)/Rp,Yh_out(:,2)/Rp, '-.', 'Color', [0.18 0.5 1])

xlim([0.6 1.15]); ylim([-0.5 0.5]);

plot(rp_ga/Rp, 0, 'ko')

s = linspace(0, 2*Rp, 100);
plot((rp_ga+abs(a_min)  + s*cos(th_inf_min))/Rp,  (-s*sin(th_inf_min))/Rp,  '--', 'Color', [0 0.5 0.5])
plot((rp_ga+abs(a_plus) + s*cos(th_inf_plus))/Rp, ( s*sin(th_inf_plus))/Rp, '--', 'Color', [0.18 0.5 1])

legend('Mars','Incoming arc', 'Outcoming arc', 'Original pericentre', 'Incoming asymptote (nom)', 'Outcoming asymptote (nom)', 'Location','eastoutside')
txt = sprintf(['\\delta^- = %.2f deg, \\delta^+ = %.2f deg\n', 'e^- = %.4f, e^+ = %.4f\n', ...
    'a^- = %.2f km, a^+ = %.2f km'], rad2deg(delta_min), rad2deg(delta_plus), e_min, e_plus, a_min, a_plus);

annotation('textbox', [0.54 0.12 0.30 0.22], 'String', txt, 'FitBoxToText', 'on', ...
    'FontSize', 9, 'BackgroundColor', 'w', 'VerticalAlignment', 'top');
title('Fly-by (perifocal, nominal)')

%% Failure PGA

% Characterization of the new leg 2
hp_ga_new = 1.3 * hp_ga;
rp_ga_new = Rp + hp_ga_new;
dv_ga_new = vpp - vpm;
v_inf_min_new = v_inf_min;

e_min_new = 1 + rp_ga_new * (vm)^2 / mup;
delta_min_new = 2 * asin(1 / e_min_new);
vpm_new = sqrt(vm^2  + 2 * mup / rp_ga_new);   % velocity at pericenter, incoming arc
a_min_new = rp_ga_new / (1-e_min_new);

vpp_new = vpm_new + dv_ga_new;                 % velocity at pericenter, outcoming arc

vp_new = sqrt(vpp_new^2 - 2 * mup / rp_ga_new);    % velocity at inf plus

e_plus_new = 1 + rp_ga_new * (vp_new)^2 / mup;
delta_plus_new = 2 * asin(1 / e_plus_new);
delta_new = 0.5 * (delta_min_new + delta_plus_new);
a_plus_new = rp_ga_new / (1-e_plus_new);

u = cross(v_inf_min, v_inf_plus) / norm(cross(v_inf_min, v_inf_plus));      % normal to the flyby plane

v_im_uv = v_inf_min_new ./ vm;      % unit vector of v_inf_min_new
v_ip_uv = v_im_uv * cos(delta_new) + cross(u, v_im_uv) * sin(delta_new) + ...
    u * (dot(u,v_im_uv)) * (1 - cos(delta_new));      % unit vector of v_inf_plus_new
v_inf_plus_new = vp_new * v_ip_uv;                % new outgoing hyperbolic excess velocity

fprintf('\n - FAILURE PGA - \n\n')
fprintf('delta nominal = %.4f deg, new delta  = %.4f deg (diff = %.4f deg)\n', rad2deg(0.5*(delta_min + delta_plus)), rad2deg(delta_new), rad2deg(delta_new - 0.5*(delta_min + delta_plus)));

r2_new = r2;
Vplus_new = v_inf_plus_new + v2;
y_new = [r2_new; Vplus_new];

s2_new = [r2_new; Vplus_new];
[a2_new, e2_new, i2_new, OM2_new, om2_new, theta2_new] = car2kep (s2_new, muSun);

fprintf('\n - New leg 2 (heliocentric) - \n');
fprintf('a = %.4e km, e = %.4f, i = %.2f deg, OM = %.2f deg, om = %.2f deg, theta = %.2f deg, TOF = %.2f days\n\n', a2_new, e2_new, rad2deg(i2_new), rad2deg(OM2_new), rad2deg(om2_new), rad2deg(theta2_new), res(8));

figure
plot3( Y1(:,1), Y1(:,2), Y1(:,3), '--r' )
hold on
plot3( Y2(:,1), Y2(:,2), Y2(:,3), '--c' )
plot3( Y3(:,1), Y3(:,2), Y3(:,3), '--g' )
surf(RSun * kSun *Xs, RSun * kSun*Ys, RSun * kSun*Zs, 'FaceColor','y', 'EdgeColor','none', ...
    'DisplayName','Sun');
axis equal
plot3( YL(:,1), YL(:,2), YL(:,3), 'b', 'LineWidth',2)

plot3(YL2(:,1), YL2(:,2), YL2(:,3), 'Color', [0 0.5 0.5], 'LineWidth', 1)
[~, Y_new] = ode113(@(t,y) ode_2bp(t,y,muSun), tspanL2, y_new, options);

plot3(Y_new(:,1), Y_new(:,2), Y_new(:,3), 'Color', [0.49 0.18 0.56], 'LineWidth', 1, 'LineStyle', '--')

plot3(r1(1), r1(2), r1(3), '*k')
plot3(r2(1), r2(2), r2(3), '*m')
plot3(r3(1), r3(2), r3(3), '*r')
plot3(YL2(end,1),YL2(end,2),YL2(end,3), '*b')
plot3(Y_new(end,1),Y_new(end,2),Y_new(end,3), '*g')

grid on
xlabel ('X [km]')
ylabel ('Y [km]')
zlabel ('Z [km]')
title ('Trajectory of the spacecraft (with failure)')
legend ('Asteroid orbit', 'Mars orbit', 'Mercury orbit', 'Sun', 'Leg 1 Lambert', 'Leg 2 Lambert', 'New leg 2', 'Asteroid at tdep', 'Mars at tga', 'Mercury at tarr', 'Original end of leg 2', 'Modified end of leg 2', Location='best')


% Distance s/c - Mercury at nominal arrival epoch
dist = norm(Y_new(end, 1:3)' - r3);
fprintf('Distance s/c - Mercury @ tarr: %.4e km\n', dist);


% Zoom near Mercury 
figure
plot3(Y3(:,1), Y3(:,2), Y3(:,3), '--g' )
hold on
plot3(YL2(:,1), YL2(:,2), YL2(:,3), 'Color', [0 0.5 0.5], 'LineWidth', 1.5)
plot3(Y_new(:,1), Y_new(:,2), Y_new(:,3), 'Color', [0.49 0.18 0.56], 'LineWidth', 1.5, 'LineStyle', '--')
plot3(r3(1), r3(2), r3(3), 'ro')
plot3(YL2(end,1),YL2(end,2),YL2(end,3), '*b')
plot3(Y_new(end,1),Y_new(end,2),Y_new(end,3), '*g')
d = 2 * dist;
axis equal
xlim(r3(1) + [-d d]); ylim(r3(2) + [-d d]); zlim(r3(3) + [-d d]); 
grid on
xlabel ('X [km]')
ylabel ('Y [km]')
zlabel ('Z [km]')
legend('Mercury orbit', 'Nominal leg 2', 'Modified leg 2', 'Mercury at tarr', 'End of nominal leg 2', 'End of modified leg 2', Location='best')
title('Comparison between nominal and modified legs 2')

dr = Y_new(end, 1:3)' - r3;
r_hat = r3 / norm(r3);                           % Radial direction                                   
n_hat = cross(r3, v3) / norm(cross(r3,v3));      % Out-of-plane direction
t_hat = cross(n_hat, r_hat);                     % Transverse direction
fprintf('Radial: %.3e km, transverse: %.3e km, out-of-plane: %.3e km\n', dot(dr, r_hat), dot(dr, t_hat), dot(dr, n_hat));

%% Arcs of hyperbolas around Mars (nominal vs modified)
% Zoom near Mars to better visualize the arcs (small deflection, so arcs 
% look like straight lines otherwise)
figure
fill (cos(t), sin(t), [0.8 0.45 0.3],  'EdgeColor','none', 'DisplayName','Mars')
hold on
axis equal
grid on
view(2)
xlabel('X [R_{Mars}]'); ylabel('Y [R_{Mars}]'); zlabel('Z [R_{Mars}]'); 

plot(Yh_in(:,1)/Rp,Yh_in(:,2)/Rp, '-', 'Color', [0 0.5 0.5])

plot(Yh_out(:,1)/Rp,Yh_out(:,2)/Rp, '-', 'Color', [0 0.5 0.5], 'HandleVisibility','off')
plot(rp_ga/Rp, 0, 'ko')

s = linspace(0, 2*Rp, 100);
plot((rp_ga+abs(a_min)  + s*cos(th_inf_min))/Rp,  (-s*sin(th_inf_min))/Rp,  '--', 'Color', [0 0.5 0.5])
plot((rp_ga+abs(a_plus) + s*cos(th_inf_plus))/Rp, ( s*sin(th_inf_plus))/Rp, ':', 'Color', [0 0.5 0.5])

rp_vec_new = [rp_ga_new;0;0];    % in the perifocal reference frame
vp_mv_new = [0; vpm_new; 0];
vp_pv_new = [0; vpp_new; 0];
th_im_new = acos(-1/e_min_new);
th_ip_new = acos(-1/e_plus_new);

Fm_new = acosh((1 - rplot/a_min_new)/e_min_new);   Fp_new = acosh((1 - rplot/a_plus_new)/e_plus_new);
tin_new  = sqrt(-a_min_new^3/mup)*(e_min_new*sinh(Fm_new) - Fm_new);
tout_new = sqrt(-a_plus_new^3/mup)*(e_plus_new*sinh(Fp_new) - Fp_new);
tin_span_new = linspace(0, -tin_new, 1e3);
tout_span_new = linspace(0, tout_new, 1e3);

y01_new = [rp_vec_new; vp_mv_new];
[ ~, Y1new ] = ode113( @(t,y) ode_2bp(t,y,mup), tin_span_new, y01_new, options);
plot(Y1new(:,1)/Rp,Y1new(:,2)/Rp, '-', 'Color', [0.49 0.18 0.56])

y02_new = [rp_vec_new; vp_pv_new];
[ ~, Y2new ] = ode113( @(t,y) ode_2bp(t,y,mup), tout_span_new, y02_new, options);
plot(Y2new(:,1)/Rp,Y2new(:,2)/Rp, '-', 'Color', [0.49 0.18 0.56], 'HandleVisibility','off')
plot(rp_ga_new/Rp, 0, 'ro')
plot((rp_ga_new+abs(a_min_new)  + s*cos(th_im_new))/Rp,  (-s*sin(th_im_new))/Rp,  '-.', 'Color', [0.49 0.18 0.56])
plot((rp_ga_new+abs(a_plus_new) + s*cos(th_ip_new))/Rp, ( s*sin(th_ip_new))/Rp, ':', 'Color', [0.49 0.18 0.56])
axis equal
xlim([0.6 1.15]); ylim([-0.5 0.5]);
legend('Mars','Nominal', sprintf('Original pericentre (h_p = %.2f km)', hp_ga), 'Incoming asymptote (nom)', 'Outcoming asymptote (nom)', 'Modified', sprintf('Modified pericentre (h_p = %.2f km)', hp_ga_new),'Incoming asymptote (mod)', 'Outcoming asymptote (mod)', 'Location','eastoutside')
title('Fly-by: nominal vs modified')

fprintf('v_inf+ nominal = [%.4f %.4f %.4f] km/s, |v_inf+| = %.6f km/s\n', v_inf_plus, vp);
fprintf('v_inf+ modified = [%.4f %.4f %.4f] km/s, |v_inf+| = %.6f km/s\n', v_inf_plus_new, vp_new);
fprintf('|dV_helio| = %.4e km/s\n', norm(Vplus_new - VI2));

txt = sprintf(['Original: \\delta = %.2f deg\n', 'e^- = %.4f, e^+ = %.4f\n', ...
    'a^- = %.3f km, a^+ = %.3f km\n', 'Modified: \\delta = %.2f deg\n', 'e^- = %.4f, e^+ = %.4f\n', ...
    'a^- = %.3f km, a^+ = %.3f km\n', '\\Delta_\\delta = %.3f deg, \\Delta h_p = %.2f km'], rad2deg(0.5 * (delta_min + delta_plus)), e_min, e_plus, a_min, a_plus, ...
    rad2deg(0.5 * (delta_min_new + delta_plus_new)), e_min_new, e_plus_new, a_min_new, a_plus_new, ...
    rad2deg(0.5 * (delta_min_new + delta_plus_new) - 0.5 * (delta_min + delta_plus)), hp_ga_new - hp_ga);

annotation('textbox', [0.52 0.15 0.35 0.22], 'String', txt, 'FitBoxToText', 'on', ...
    'FontSize', 9, 'BackgroundColor', 'w', 'VerticalAlignment', 'top');

%% Figures of the report

% Saved in ..\Report\figures if the folder of the report exists, otherwise in
% Code\figures
figDir = fullfile(mainDir, '..', 'Report', 'figures');
if ~isfolder(figDir)
    figDir = fullfile(mainDir, 'figures');
end
report_figures(tdep, tga, tarr, h_atm, figDir)
