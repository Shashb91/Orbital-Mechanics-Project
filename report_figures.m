function report_figures(tdep, tga, tarr, h_atm, figDir)

% FUNCTION TO PLOT AND EXPORT THE FIGURES OF THE REPORT (ASSIGNMENT 1)
%
% PROTOTYPE
%   report_figures(tdep, tga, tarr, h_atm, figDir)
%
% INPUT
%
% tdep      [1]     Departure date (asteroid 21116)                 [days MJD2000]
% tga       [1]     Powered gravity assist date (Mars)              [days MJD2000]
% tarr      [1]     Arrival date (Mercury)                          [days MJD2000]
% h_atm     [1]     Minimum safety altitude of the flyby            [km]
% figDir    [char]  Folder where the figures are saved
%
% OUTPUT
%
% None. Three figures are plotted and saved in figDir as vector PDF:
%   cost_plots.pdf      Porkchop plots of the two legs (direct arcs)
%   heliocentric.pdf    Nominal trajectory, projected on the ecliptic plane
%   flyby.pdf           Nominal flyby hyperbola in the perifocal frame
%
% USAGE
% It only needs the three dates, so it can be used without repeating the
% grid search:
%   report_figures(12482.7682465753, 12802.2682465753, 13237.7682465753, 160, 'figures')
%
% CALLED FUNCTIONS
%   deltavlamb, ga_interplanetary, state_ast, state_pl, kep2car, ode_2bp,
%   astroConstants, uplanet, ephAsteroids, lambertMR
%
% CONTRIBUTORS:
% Group 2603
%
% Version
% 23 - 12 - 2026: First version

if ~exist(figDir, 'dir'), mkdir(figDir); end

IDast = 21116;   IDmars = 4;   IDmerc = 1;
muSun = astroConstants(4);
AU    = astroConstants(2);
mup   = astroConstants(14);
Rp    = astroConstants(24);
year  = @(t) 2000 + (t + 0.5) / 365.25;       % MJD2000 -> decimal year

cBlue = [0.12 0.47 0.71];   cOrange = [1 0.50 0.05];
cRed  = [0.84 0.15 0.16];   cGreen  = [0.17 0.63 0.17];
FS = 12;                                      % font size

%% 1) Porkchop plots of the two legs
% Leg 1: only the departure cost is paid, because the arrival at Mars is a
% flyby. Leg 2: only the arrival cost is paid, for the same reason.
% The time of flight is used on the y axis, so all the points are valid.

% Synodic period asteroid - Mars [days]
kA = ephAsteroids(tdep, IDast);
kM = uplanet(tga, IDmars);
TA = 2*pi * sqrt(kA(1)^3 / muSun) / 86400;
TM = 2*pi * sqrt(kM(1)^3 / muSun) / 86400;
Tsyn = TA * TM / abs(TA - TM);

t1   = 10957.5 : 15 : 10957.5 + 2*Tsyn;       % departure window (from 2030 Jan 01)
tof1 = 100 : 10 : 1100;
DV1  = NaN(numel(tof1), numel(t1));
for i = 1:numel(t1)
    [~, dv] = deltavlamb(t1(i), t1(i) + tof1, IDast, 0, IDmars, 1, 0);
    DV1(:,i) = dv(:);
end

% Zoom on 3 synodic periods Mars - Mercury (about 100 days each). The step is
% small, because Mercury is fast and the low-cost bands are narrow
t2   = tga - 150 : 2 : tga + 150;
tof2 = 300 : 2 : 600;
DV2  = NaN(numel(tof2), numel(t2));
for i = 1:numel(t2)
    [~, ~, dv] = deltavlamb(t2(i), t2(i) + tof2, IDmars, 1, IDmerc, 1, 0);
    DV2(:,i) = dv(:);
end

f1 = figure('Color', 'w', 'Position', [100 100 1100 420]);

ax1 = subplot(1,2,1);
porkchop(ax1, year(t1), tof1, DV1, 2:1:30, FS)
plot(ax1, year(tdep), tga - tdep, 'p', 'MarkerSize', 15, 'MarkerFaceColor', cRed, 'MarkerEdgeColor', 'w')
xlabel(ax1, 'Departure date [year]')
ylabel(ax1, 'ToF_1 [days]')
title(ax1, 'Asteroid 21116 - Mars, \Deltav_{dep} [km/s]')

ax2 = subplot(1,2,2);
porkchop(ax2, year(t2), tof2, DV2, 10:2:60, FS)
plot(ax2, year(tga), tarr - tga, 'p', 'MarkerSize', 15, 'MarkerFaceColor', cRed, 'MarkerEdgeColor', 'w')
xlabel(ax2, 'Flyby date [year]')
ylabel(ax2, 'ToF_2 [days]')
title(ax2, 'Mars - Mercury, \Deltav_{arr} [km/s]')

exportgraphics(f1, fullfile(figDir, 'cost_plots.pdf'), 'ContentType', 'vector')

%% 2) Heliocentric trajectory (ecliptic plane)

[r1, ~,  kep1] = state_ast(tdep, IDast, muSun);
[r2, v2, kep2] = state_pl(tga,  IDmars, muSun);
[r3, ~,  kep3] = state_pl(tarr, IDmerc, muSun);

% Velocities on the two direct Lambert arcs
[~, ~, ~, ~, VI1, VF1] = lambertMR(r1', r2', (tga - tdep)*86400,  muSun, 0, 0, 0, 0);
[~, ~, ~, ~, VI2]      = lambertMR(r2', r3', (tarr - tga)*86400, muSun, 0, 0, 0, 0);

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14);
[~, L1] = ode113(@(t,y) ode_2bp(t,y,muSun), linspace(0, (tga - tdep)*86400, 1e3),  [r1; VI1(:)], options);
[~, L2] = ode113(@(t,y) ode_2bp(t,y,muSun), linspace(0, (tarr - tga)*86400, 1e3), [r2; VI2(:)], options);

f2 = figure('Color', 'w', 'Position', [100 100 620 720]);
ax = axes(f2);
hold(ax, 'on'), box(ax, 'on'), grid(ax, 'on')
O = orbit(kep1, muSun) / AU;   plot(ax, O(:,1), O(:,2), '--', 'Color', [0.35 0.35 0.35])
O = orbit(kep2, muSun) / AU;   plot(ax, O(:,1), O(:,2), '--', 'Color', cRed)
O = orbit(kep3, muSun) / AU;   plot(ax, O(:,1), O(:,2), '--', 'Color', cGreen)
plot(ax, L1(:,1)/AU, L1(:,2)/AU, 'Color', cBlue,   'LineWidth', 2)
plot(ax, L2(:,1)/AU, L2(:,2)/AU, 'Color', cOrange, 'LineWidth', 2)
plot(ax, 0, 0, 'o', 'MarkerSize', 11, 'MarkerFaceColor', [1 0.84 0], 'MarkerEdgeColor', cOrange)
plot(ax, r1(1)/AU, r1(2)/AU, 'ks', 'MarkerSize', 8, 'MarkerFaceColor', [0.2 0.2 0.2])
plot(ax, r2(1)/AU, r2(2)/AU, 'kd', 'MarkerSize', 8, 'MarkerFaceColor', cRed)
plot(ax, r3(1)/AU, r3(2)/AU, 'k^', 'MarkerSize', 8, 'MarkerFaceColor', cGreen)
axis(ax, 'equal')
xlim(ax, [-3 3]), ylim(ax, [-2.6 3])
set(ax, 'FontSize', FS)
xlabel(ax, 'x [AU]')
ylabel(ax, 'y [AU]')
legend(ax, {'Asteroid 21116 orbit', 'Mars orbit', 'Mercury orbit', 'Leg 1', 'Leg 2', 'Sun', ...
    'Asteroid at t_{dep}', 'Mars at t_{ga}', 'Mercury at t_{arr}'}, ...
    'Location', 'southoutside', 'NumColumns', 2)

exportgraphics(f2, fullfile(figDir, 'heliocentric.pdf'), 'ContentType', 'vector')

%% 3) Flyby hyperbola (perifocal frame)

[~, ~, ~, ~, rp, flag] = ga_interplanetary(tdep, tga, mup, IDast, IDmars, 0, 1, 0, tarr, IDmerc, 1, 0, Rp, h_atm);
if flag ~= 0
    error('report_figures: the flyby is not feasible for these dates (flag = %d)', flag)
end

vm = norm(VF1(:) - v2);                       % incoming excess velocity [km/s]
vp = norm(VI2(:) - v2);                       % outgoing excess velocity [km/s]

f3 = figure('Color', 'w', 'Position', [100 100 1000 480]);
ax1 = subplot(1,2,1);
flyby(ax1, rp, vm, vp, mup, Rp, cBlue, cOrange, FS)
xlim(ax1, [-2.5 2.5]), ylim(ax1, [-3 3])
title(ax1, 'Full view')
legend(ax1, {'Mars', 'Incoming hyperbola', 'Outgoing hyperbola', 'Incoming asymptote', ...
    'Outgoing asymptote', 'Pericentre'}, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', FS - 2)
ax2 = subplot(1,2,2);
flyby(ax2, rp, vm, vp, mup, Rp, cBlue, cOrange, FS)
axis(ax2, 'normal')                           % x axis stretched, to see the deflection
xlim(ax2, [0.95 1.10]), ylim(ax2, [-0.6 0.6])
title(ax2, 'Zoom at the pericentre (axes not to scale)')

exportgraphics(f3, fullfile(figDir, 'flyby.pdf'), 'ContentType', 'vector')

end

%% ------------------------------------------------------------------------
function porkchop(ax, x, y, DV, levels, FS)
% Filled contour of DV [km/s]; the last colour also covers the higher values
contourf(ax, x, y, DV, levels, 'LineStyle', 'none')
hold(ax, 'on')
colormap(ax, parula(numel(levels) - 1))
caxis(ax, [levels(1) levels(end)])
colorbar(ax)
axis(ax, 'tight')
set(ax, 'FontSize', FS, 'Layer', 'top')
box(ax, 'on')
end

function R = orbit(kep, mu)
% Positions along a full Keplerian orbit [km]
th = linspace(0, 2*pi, 500);
R = zeros(numel(th), 3);
for n = 1:numel(th)
    s = kep2car(kep(1), kep(2), kep(3), kep(4), kep(5), th(n), mu);
    R(n,:) = s(1:3)';
end
end

function flyby(ax, rp, vm, vp, mu, Rp, c1, c2, FS)
% Incoming and outgoing hyperbolas with their asymptotes, in planet radii
hold(ax, 'on'), box(ax, 'on'), grid(ax, 'on')
a = linspace(0, 2*pi, 500);
fill(ax, cos(a), sin(a), [0.8 0.45 0.3], 'EdgeColor', 'none')
v = [vm vp];   sgn = [-1 1];   col = {c1, c2};
for n = 1:2                                   % hyperbola arcs (polar equation)
    e  = 1 + rp * v(n)^2 / mu;
    th = linspace(0, 0.97*acos(-1/e), 1e3);
    r  = rp * (1 + e) ./ (1 + e*cos(th)) / Rp;
    plot(ax, r.*cos(th), sgn(n)*r.*sin(th), 'Color', col{n}, 'LineWidth', 1.8)
end
for n = 1:2                                   % asymptotes
    e  = 1 + rp * v(n)^2 / mu;
    xc = rp * e / (e - 1) / Rp;               % centre of the hyperbola
    s  = linspace(0, 8, 50);
    thinf = acos(-1/e);
    plot(ax, xc + s*cos(thinf), sgn(n)*s*sin(thinf), '--', 'Color', col{n})
end
plot(ax, rp/Rp, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5)
axis(ax, 'equal')
set(ax, 'FontSize', FS)
xlabel(ax, 'x [R_{Mars}]')
ylabel(ax, 'y [R_{Mars}]')
end
