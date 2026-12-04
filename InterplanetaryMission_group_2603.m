clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(thisDir, 'functions')));
addpath(genpath(fullfile(thisDir, '..', 'lib'))); 

% Initialization
Ast = struct(); Mar = struct(); Mer = struct();
bodies = {Ast, Mar, Mer};
Ast.id = 21116; Mar.id = 4; Mer.id = 1;
t0 = date2mjd2000([2030 1 1 0 0 0]);
muSun = astroConstants(4);
Ast.id = 21116; Mar.id = 4; Mer.id = 1;

Ast.kep = ephemerides(t0, Ast.id);  Ast.T = 2*pi*sqrt(Ast.kep(1)^3/muSun);
Mar.kep = ephemerides(t0, Mar.id);  Mar.T = 2*pi*sqrt(Mar.kep(1)^3/muSun);
Mer.kep = ephemerides(t0, Mer.id);  Mer.T = 2*pi*sqrt(Mer.kep(1)^3/muSun);

nPoints = 1000; 
t_inter = linspace(0, Ast.T, nPoints); 

% Orbit from Ephemeris and plot
[Ast.r, Ast.v] = Kep2Car(ephemerides(t_inter,Ast.id), muSun);
[Mar.r, Mar.v] = Kep2Car(ephemerides(t_inter,Mar.id), muSun);
[Mer.r, Mer.v] = Kep2Car(ephemerides(t_inter,Mer.id), muSun);

date = [2030 5 1 0 0 0];
idx = date2idx(date, t_inter);
plotOrbit(Ast, Mar, Mer, idx);

% Synodic Periods
synodic = @(T1,T2) (T1*T2)/abs(T1-T2);
T_syn1 = synodic(Ast.T, Mar.T)/86400; % Asteroid - Mars
T_syn2 = synodic(Mer.T, Mar.T)/86400; % Mars - Mercury

