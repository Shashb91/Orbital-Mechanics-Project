clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(thisDir, 'functions')));

%% Initialization
Ast = struct(); Mar = struct(); Mer = struct(); Time1 = struct();Velocity1 = struct();
Ast.id = 21116; Mar.id = 4; Mer.id = 1;
t0 = date2mjd2000([2030 1 1 0 0 0]);
muSun = astroConstants(4); Mar.mu = astroConstants(14);

Ast.kep = ephemerides(t0, Ast.id);  Ast.T = 2*pi*sqrt(Ast.kep(1)^3/muSun)/86400;% in days
Mar.kep = ephemerides(t0, Mar.id);  Mar.T = 2*pi*sqrt(Mar.kep(1)^3/muSun)/86400;% in days
Mer.kep = ephemerides(t0, Mer.id);  Mer.T = 2*pi*sqrt(Mer.kep(1)^3/muSun)/86400;% in days

nPoints = 1000; 
t_inter = t0 + linspace(0, Ast.T, nPoints);     % [MJD2000 days], Ast.T in days

%% Orbit from Ephemeris and plot
[Ast.r, Ast.v] = Kep2Car(ephemerides(t_inter,Ast.id), muSun);
[Mar.r, Mar.v] = Kep2Car(ephemerides(t_inter,Mar.id), muSun);
[Mer.r, Mer.v] = Kep2Car(ephemerides(t_inter,Mer.id), muSun);

date = [2030 5 1 0 0 0];
idx = date2idx(date, t_inter);
plot_orbit(Ast, Mar, Mer, idx);

%% Resolution
% Synodic Periods
synodic = @(T1,T2) (T1*T2)/abs(T1-T2);
Time1.T_syn = synodic(Ast.T, Mar.T); % Asteroid - Mars

% Time meshes
n_syn = 2; % synodic periods to scan
step_dep = 10; % [days]
Time1.step = step_dep;

%first iteration
Hohmann_T = @(r1,r2) pi*sqrt(((r1+r2)/2)^3/muSun)/86400;

Time1.Tof1 = Hohmann_T(Ast.kep(1), Mar.kep(1)); Time1.Tof2 = Hohmann_T(Mer.kep(1), Mar.kep(1));
Time1.tof1_vec = round(0.3*Time1.Tof1) : step_dep : round(1.5*Time1.Tof1);
Time1.tof2_vec  = round(0.3*Time1.Tof2) : step_dep : round(3*Time1.Tof2);

Time1.tdep1_vec = t0 : step_dep : t0 + n_syn*Time1.T_syn; % leg 1: asteroid -> Mars
Time1.tdep2_vec = Time1.tdep1_vec(1) + min(Time1.tof1_vec) : step_dep : Time1.tdep1_vec(end) + max(Time1.tof1_vec); % leg 2: Mars -> Mercury

% Pork chop in the reduced window
[Velocity1.dep1, Velocity1.arr1, Velocity1.vinf_m, ~] = leg_porkchop(Ast.id, Mar.id, Time1.tdep1_vec, Time1.tof1_vec, muSun);
[Velocity1.dep2, Velocity1.arr2, ~, Velocity1.vinf_p] = leg_porkchop(Mar.id, Mer.id, Time1.tdep2_vec, Time1.tof2_vec, muSun);

plot_porkchop(Time1, Velocity1)

[Time1, Velocity1, idx_best1] = mission_date(Time1, Velocity1, Mar); %coarse mission date

%second iteration
Time2 = refine_time(Time1, 1); %refinement

[Velocity2.dep1, Velocity2.arr1, Velocity2.vinf_m, ~] = leg_porkchop(Ast.id, Mar.id, Time2.tdep1_vec, Time2.tof1_vec, muSun);
[Velocity2.dep2, Velocity2.arr2, ~, Velocity2.vinf_p] = leg_porkchop(Mar.id, Mer.id, Time2.tdep2_vec, Time2.tof2_vec, muSun);

[Time2, Velocity2, idx_best2] = mission_date(Time2, Velocity2, Mar); %more precise

%third iteration
Time3 = refine_time(Time2, 0.1); %refinement

[Velocity3.dep1, Velocity3.arr1, Velocity3.vinf_m, ~] = leg_porkchop(Ast.id, Mar.id, Time3.tdep1_vec, Time3.tof1_vec, muSun);
[Velocity3.dep2, Velocity3.arr2, ~, Velocity3.vinf_p] = leg_porkchop(Mar.id, Mer.id, Time3.tdep2_vec, Time3.tof2_vec, muSun);

[Time3, Velocity3, idx_best3, rp] = mission_date(Time3, Velocity3, Mar); %more more precise

fmt = 'dd/MM/yyyy hh:mm';
fprintf('Departure : %s\n', datetime(mjd20002date(Time3.dep),'Format', fmt));
fprintf('Flyby     : %s\n', datetime(mjd20002date(Time3.fb),'Format', fmt));
fprintf('Arrival   : %s\n', datetime(mjd20002date(Time3.arr),'Format', fmt));

plot_porkchop(Time3, Velocity3)

