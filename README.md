# From ground tracking to Galileo: orbit determination with a Kalman filter

An Earth satellite on an eccentric orbit, 300 by 6000 km high, is first tracked from the ground. Then it navigates on its own with the signal of a single Galileo satellite.

1. Ground tracking: a batch least-squares fit of position, velocity and air density from 869 pairs of range and range-rate.
2. Onboard navigation: an extended Kalman filter on 616 pairs of pseudo-range and pseudo-range-rate from Galileo E11, which also estimates the bias and drift of the receiver clock.

Written in MATLAB. The problem is two-dimensional and the measurements are simulated.

![The orbit, the measurements and the position uncertainty over 7.6 hours](figures/mission.gif)

*7.6 hours in 15 seconds. Before the first contact the position uncertainty grows to 6 km. The first pass brings it down to 13 cm.*

## Results

| At the end, t = 27 220 s | ground tracking only | with Galileo |
|---|---:|---:|
| position uncertainty, 1 sigma | 23 cm | 5 cm |
| clock bias at t = 16 100 s | | 1.0006 µs |
| clock drift | | 1.0000 x 10⁻⁸ s/s |

The first stage gives this state, with the uncertainty scaled to the size of the residuals:

| State at t = 0 | a priori | estimate | 1 sigma |
|---|---:|---:|---:|
| x [km] | 4723.0591 | 4722.05904 | 0.00015 |
| y [km] | 4721.0591 | 4722.05912 | 0.00015 |
| vx [km/s] | -6.2288709 | -6.22877096 | 0.00000014 |
| vy [km/s] | 6.2283709 | 6.22877089 | 0.00000014 |
| air density at 300 km [kg/km³] | 0.01808 | 0.0170827 | 0.0000036 |

All five values are within 1 sigma of an orbit with round numbers: perigee at 300 km, eccentricity 0.3, density 0.01708 kg/km³. If the data were made from that orbit, ground tracking alone is 13 cm off at the end and the filter 1 cm.

![Innovations, clock bias and position uncertainty](figures/filter.png)

## One wrong epoch

![The same filter with the right and the wrong epoch](figures/epoch.gif)

The orbit of a navigation satellite comes with an epoch. If the angle of E11 is referred to t = 16 100 s, the epoch of the clock, and not to t = 0, the filter looks for the satellite 114 degrees away from where it is. It then uses the parameters it has to explain the difference. After 14 minutes the estimated air density is negative, which turns drag into thrust, and at the end the position is 60 000 km off. The filter still reports an uncertainty of 4 cm.

The error shows long before that. The second pseudo-range, after 10 s, misses its prediction by 5.6 km when 0.5 m is the 3-sigma limit. At that moment the position is off by only 1.4 m. The innovations give the alarm and the covariance never does. Geometry finds the error too: with the wrong epoch the Earth would block the signal at 153 of the 616 measurements.

## What the data showed

**Range beats Doppler here.** Range alone gives the full accuracy of the ground solution, range-rate alone is about 50 times worse. The accuracies of 1 cm and 1 mm/s have a ratio of 10 s, very short compared with the 1480 s in which the orbit turns by one radian. For the [Mercury orbiter](https://github.com/petermetry/mercury-orbit-determination) it is the other way round.

**The stated accuracy of the ground data is ten times too good.** The residuals are white noise of 10 cm and 1 cm/s, not 1 cm and 1 mm/s. The covariance is scaled by this factor before it goes to the filter. Without the scaling the filter trusts the ground solution too much and ends 9 cm from the round-number orbit, not 1 cm.

**The range-rate has its own convention.** In the Galileo file it is divided by the pseudo-range, clock error included. The clock error is worth 15 to 34 km, so this changes the range-rate by up to 8.7 m/s. With the textbook formula, which divides by the geometric range, the innovations have an rms of 4.4 m/s and the position is up to 4.7 m off.

**The Galileo noise is not centred on zero.** It is uniform between 0 and 10 cm, and between 0 and 1 cm/s. In the pseudo-range the mean cannot be told from a clock bias of 0.17 ns. In the range-rate it stays visible as a constant 5 mm/s.

**Air density and drag coefficient cannot be separated.** With the drag coefficient as a sixth unknown, known beforehand to 0.01, the two estimates have a correlation of -0.999. Their product is known to two parts in 10 000, each of them only to 0.5 %.

## Method

The forces are point-mass gravity and drag in an exponential atmosphere. The orbit and its transition matrix are integrated with `ode113` at a tolerance of 1e-13, in both stages. The filter has seven states: position, velocity, density, clock bias and clock drift. There is no process noise.

Two choices keep the filter stable. The clock is carried as a distance (km, km/s), so that all states have similar units. The covariance is updated in Joseph form, because the first pseudo-range shrinks the variance of the clock bias by twenty orders of magnitude. The short form (I - KH)P loses its positive definiteness at that step, and a test in this repository shows it.

## Run it

```matlab
main                         % tables, plots and results/
run('tests/run_tests.m')
```

Both take less than 20 seconds, in MATLAB or GNU Octave. GitHub runs them in MATLAB at every push. The figures and animations are drawn from `results/` in Python:

```bash
pip install -r graphics/requirements.txt
python graphics/figures.py
python graphics/animate.py          # needs ffmpeg
```

The tests check the transition matrix and the measurement partials against finite differences. They also fly eight synthetic missions with known orbits and clocks: the errors and innovations are as large as the covariance says.

| file | purpose |
|---|---|
| `src/batch_least_squares.m` | stage 1, the fit to the ground data |
| `src/navigation_filter.m` | stage 2, the extended Kalman filter |
| `src/pseudorange_model.m` | pseudo-range, pseudo-range-rate and their partials |
| `src/orbit_rates.m` | equations of motion and transition matrix |
| `src/uncertainty_timeline.m` | position uncertainty from the tracking received so far |
| `src/earth_case.m` | constants, geometry, a priori values |
| `data/ground.txt`, `data/galileo.txt` | time [s], range [km], range-rate [km/s] |

## Limits

One Galileo satellite on a known circular orbit in the same plane as the spacecraft, and an Earth and atmosphere that do not rotate. A real receiver tracks several satellites, corrects for the ionosphere, light time and relativity, and needs process noise for forces it does not model. The coastlines in the animation are from Natural Earth (public domain).
