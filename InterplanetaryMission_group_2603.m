clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(thisDir, 'functions')));

%% Initialization
Ast = struct(); Mar = struct(); Mer = struct(); Time = struct();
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
Time.T_syn = synodic(Ast.T, Mar.T); % Asteroid - Mars

% Time meshes
n_syn = 2; % synodic periods to scan
step_dep = 10; % [days]

Hohmann_T = @(r1,r2) pi*sqrt(((r1+r2)/2)^3/muSun)/86400;

Time.Tof1 = Hohmann_T(Ast.kep(1), Mar.kep(1)); Time.Tof2 = Hohmann_T(Mer.kep(1), Mar.kep(1));
Time.tof1_vec = round(0.3*Time.Tof1) : step_dep : round(1.5*Time.Tof1);
Time.tof2_vec  = round(0.3*Time.Tof2) : step_dep : round(3*Time.Tof2);

Time.tdep1_vec = t0 : step_dep : t0 + n_syn*Time.T_syn; % leg 1: asteroid -> Mars
Time.tdep2_vec = Time.tdep1_vec(1) + min(Time.tof1_vec) : step_dep : Time.tdep1_vec(end) + max(Time.tof1_vec); % leg 2: Mars -> Mercury

%% Pork chop in the reduced window
Velocity = struct();
[Velocity.dep1, Velocity.arr1, Velocity.vinf_m, ~] = leg_porkchop(Ast.id, Mar.id, Time.tdep1_vec, Time.tof1_vec, muSun);
[Velocity.dep2, Velocity.arr2, ~, Velocity.vinf_p] = leg_porkchop(Mar.id, Mer.id, Time.tdep2_vec, Time.tof2_vec, muSun);

plotporkchop(Time, Velocity)

%% Gravity Assist
[Time, Velocity, idx_best] = missiondate(Time, Velocity)


%% Fly by plot

