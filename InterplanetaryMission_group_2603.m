idAst = 21116; idMar = 4; idMer = 1;
t = date2mjd2000([2030 1 1 0 0 0]);
kepAst = ephAsteroids(t, idAst); 
muSun = astroConstants(4);
t_inter = [0 2*pi*sqrt(kepAst(1)^3/muSun)]; nPoints = 1000; 
t = linspace(t_inter(1), t_inter(2), nPoints);

[r0Ast, v0Ast] = Kep2Car(kepAst, muSun);
[rMar, vMar] = Kep2Car(ephPlanets(t,idMar), muSun);
[rMer, vMer] = Kep2Car(ephPlanets(t,idMer), muSun);

orbitAsterorid = resOrbit(r0Ast, v0Ast, t_inter, muSun, nPoints);
plotOrbit(orbitAsterorid.r);
plotOrbit(rMar);
plotOrbit(rMer);