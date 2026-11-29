clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(thisDir, 'functions')));
addpath(genpath(fullfile(thisDir, '..', 'lib'))); 

Ast = struct(); Mar = struct(); Mer = struct();
Ast.id = 21116; Mar.id = 4; Mer.id = 1;
t = date2mjd2000([2030 1 1 0 0 0]);
Ast.kep = ephAsteroids(t, Ast.id); 
muSun = astroConstants(4);
Ast.T = 2*pi*sqrt(Ast.kep(1)^3/muSun); nPoints = 1000; 
t_inter = linspace(0, Ast.T, nPoints); 

[Ast.r, Ast.v] = Kep2Car(ephAsteroids(t_inter, Ast.id), muSun);
[Mar.r, Mar.v] = Kep2Car(ephPlanets(t_inter,Mar.id), muSun);
[Mer.r, Mer.v] = Kep2Car(ephPlanets(t_inter,Mer.id), muSun);

plotOrbit(Ast, Mar, Mer)