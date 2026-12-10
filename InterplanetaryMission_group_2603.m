clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(thisDir, 'functions')));

%% Initialization
Ast = struct(); Mar = struct(); Mer = struct();
Ast.id = 21116; Mar.id = 4; Mer.id = 1;
t0 = date2mjd2000([2030 1 1 0 0 0]);
muSun = astroConstants(4); Mar.mu = astroConstants(14);

Ast.kep = ephemerides(t0, Ast.id);  Ast.T = 2*pi*sqrt(Ast.kep(1)^3/muSun)/86400;% in days
Mar.kep = ephemerides(t0, Mar.id);  Mar.T = 2*pi*sqrt(Mar.kep(1)^3/muSun)/86400;% in days
Mer.kep = ephemerides(t0, Mer.id);  Mer.T = 2*pi*sqrt(Mer.kep(1)^3/muSun)/86400;% in days

nPoints = 1000; 
t_inter = t0 + linspace(0, Ast.T, nPoints);     % [MJD2000 days], Ast.T in days

% Orbit from Ephemeris and plot
[Ast.r, Ast.v] = Kep2Car(ephemerides(t_inter,Ast.id), muSun);
[Mar.r, Mar.v] = Kep2Car(ephemerides(t_inter,Mar.id), muSun);
[Mer.r, Mer.v] = Kep2Car(ephemerides(t_inter,Mer.id), muSun);

date = [2030 5 1 0 0 0];
idx = date2idx(date, t_inter);
plotorbit(Ast, Mar, Mer, idx);

% Synodic Periods
synodic = @(T1,T2) (T1*T2)/abs(T1-T2);
T_syn1 = synodic(Ast.T, Mar.T); % Asteroid - Mars

% Time of Flight
n_syn = 2; % synodic periods to scan
step_dep = 10; % [days]

Hohmann_T = @(r1,r2) pi*sqrt(((r1+r2)/2)^3/muSun);

T1 = Hohmann_T(Ast.kep(1)*(1-Ast.kep(2)), Mar.kep(1)*(1+Mar.kep(2))); T2 = Hohmann_T(Mer.kep(1)*(1-Mer.kep(2)), Mar.kep(1)*(1+Mar.kep(2))) %TODO
tof1_vec  = round(0.3*T1) : step_dep : round(1.5*T1);
tof2_vec  = round(0.3*T2) : step_dep : round(3*T2);

tdep1_vec = t0 : step_dep : t0 + n_syn*T_syn1; % leg 1: asteroid -> Mars
tdep2_vec = tdep1_vec(1) + min(tof1_vec) : step_dep : tdep1_vec(end) + max(tof1_vec); % leg 2: Mars -> Mercury

%% Pork chop in the reduced window
[dv_dep1, dv_arr1, vinf_m1, ~] = leg_porkchop(Ast.id, Mar.id, tdep1_vec, tof1_vec, muSun);
[dv_dep2, dv_arr2, ~, vinf_p2] = leg_porkchop(Mar.id, Mer.id, tdep2_vec, tof2_vec, muSun);

%+20 in clim for readability of the minimum
%Leg 1
v_range = 1.25;
x1 = datenum(2000,1,1) + tdep1_vec;

figure('Name','Leg 1');
subplot(2,1,1);
contourf(x1, tof1_vec, dv_dep1, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(dv_dep1(:)), min(dv_dep1(:)) + 20]);colorbar;
title('Leg 1: \Delta v_{dep} at asteroid [km/s]'); ylabel('ToF [days]');
subplot(2,1,2);
contourf(x1, tof1_vec, dv_arr1, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(dv_arr1(:)), max(dv_arr1(:)) + 20]);colorbar;
title('Leg 1: v_\infty^- at Mars [km/s]'); ylabel('ToF [days]');
xlabel('Departure date');

%Leg 2
x2 = datenum(2000,1,1) + tdep2_vec;

figure('Name','Leg 2');
subplot(2,1,1);
contourf(x2, tof2_vec, dv_dep2, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(dv_dep2(:)), min(dv_dep2(:)) + 20]);colorbar;
title('Leg 2: v_\infty^+ at Mars [km/s]'); ylabel('ToF [days]');
subplot(2,1,2);
contourf(x2, tof2_vec, dv_arr2, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(dv_arr2(:)), min(dv_arr2(:)) + 20]);colorbar;
title('Leg 2: \Delta v_{arr} at Mercury'); ylabel('ToF [days]');
xlabel('Fly-by date');

%% Gravity Assist
R_Mars = astroConstants(24);
rp_min = R_Mars + 200;
r_SOI = Mar.kep(1) * (Mar.mu/muSun)^(2/5);
best = Inf;

for i = 1:numel(tdep1_vec)
    for j = 1:numel(tof1_vec)
        m = i + j - 1;
        for k = 1:numel(tof2_vec)
            base = dv_dep1(j,i) + dv_arr2(k,m); 
            if base >= best
                continue 
            end
            
            [dv_ga, rp] = powered_ga(vinf_m1(:,j,i),vinf_p2(:,k,m),Mar.mu,r_SOI);
            if ~(rp >= rp_min)
                continue
            end

            dv_tot = base + dv_ga;
            if dv_tot < best
                best = dv_tot;
                idx_best = [i j k];
            end
        end
    end
end

i = idx_best(1); j = idx_best(2); k = idx_best(3); m = i + j - 1;
t_dep = tdep1_vec(i);
t_fb = t_dep + tof1_vec(j);
t_arr = t_fb  + tof2_vec(k);

mjd20002date(t_dep)
mjd20002date(t_fb)
mjd20002date(t_arr)

