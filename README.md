# Interplanetary Explorer Mission: asteroid 21116 → Mars → Mercury

This repository contains the first assignment of the Orbital Mechanics course at Politecnico di Milano (academic year 2026/27, group 2603). The project is a preliminary mission analysis written in MATLAB. A spacecraft leaves asteroid 21116, performs a powered gravity assist at Mars and reaches Mercury. The mission window runs from 2030 to 2060.

![Animation of the transfer](docs/img/mission.gif)

## Method

The analysis uses the method of patched conics. Planetary departure and insertion are not considered. The figure of merit is the total velocity change:

$$\Delta v_{tot} = \Delta v_{dep} + \Delta v_{ga} + \Delta v_{arr}$$

A Lambert solver computes each heliocentric leg. A flyby is accepted only if its altitude is at least $160\ \text{km}$. The pericentre radius $r_p$ is the solution of the following equation for the turning angle $\delta$:

$$\delta = \arcsin\left(\frac{1}{1 + r_p {v_\infty^-}^2/\mu}\right) + \arcsin\left(\frac{1}{1 + r_p {v_\infty^+}^2/\mu}\right)$$

The script explores the departure date and the two times of flight with a grid search. It only scans departures in the first two synodic periods between the asteroid and Mars. It then refines the grid around the best point.

## Results

| Quantity | Value |
|---|---|
| Departure | 2 March 2034 |
| Mars flyby | 20 January 2035 |
| Mercury arrival | 30 March 2036 |
| $\Delta v_{dep}$ | $\approx 11.06\ \text{km/s}$ |
| $\Delta v_{ga}$ | $\approx 0.01\ \text{km/s}$ |
| $\Delta v_{arr}$ | $\approx 12.77\ \text{km/s}$ |
| $\Delta v_{tot}$ | $\approx 23.8\ \text{km/s}$ |
| Flyby altitude | $\approx 170\ \text{km}$ |

These values were reproduced in GNU Octave with approximate planetary ephemerides. The MATLAB run with the official course functions can differ slightly. The flyby altitude is especially sensitive to these differences.

### Heliocentric trajectory

![Heliocentric trajectory](docs/img/heliocentric.png)

### Porkchop plots

Dark regions indicate a low $\Delta v$. The star marks the selected solution. Each plot shows the cost of one leg only.

![Porkchop plots](docs/img/porkchops.png)

### Total cost over the two times of flight

This map shows the coarse grid search. Each cell keeps the cheapest departure date. The refinement lowers the coarse optimum from $25.18$ to about $23.8\ \text{km/s}$.

![Total delta-v map](docs/img/dv_map.png)

### Mars flyby

Mars turns the relative velocity by about $3.5^\circ$. The powered manoeuvre costs about $0.01\ \text{km/s}$. The total velocity change of the flyby is about $1.19\ \text{km/s}$.

![Flyby hyperbolas](docs/img/flyby.png)

## Repository structure

| Path | Content |
|---|---|
| `InterplanetaryMission_group_2603.m` | Main script |
| `functions/` | Functions written by the group |
| `report_figures.m` | Figures of the report |
| `docs/img/` | Images of this README |

## How to run

1. Get the course functions `astroConstants`, `uplanet`, `ephAsteroids`, `lambertMR`, `date2mjd2000` and `mjd20002date` from WeBeep.
2. Put them in a folder named `functions` next to the repository folder (`../functions`). The asteroid data file `AsteroidsElements_num.mat` must be there too.
3. Open MATLAB in the repository folder.
4. Run `InterplanetaryMission_group_2603`.

The full grid search can take a long time.

## My contribution

I worked on the first two parts of the mission analysis.

**Design process**
- I chose the time windows and the flyby constraint.
- I compared the direct and retrograde transfers.
- I built the grid search and its successive refinements.

**Final solution**
- I characterised the two heliocentric arcs and plotted the trajectory.
- I analysed the powered gravity assist at Mars.
- I computed the cost of the mission.

The third part studies a failed gravity assist with a pericentre altitude 30% higher than planned. A teammate worked on that part.
