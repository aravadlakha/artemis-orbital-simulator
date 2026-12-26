# artemis-orbital-simulator
Python Earth–Moon 3-body orbital trajectory simulator (DOP853) modeling an Artemis II-inspired free-return mission.
# Earth–Moon Orbital Trajectory Simulator (Artemis II–Inspired)

A Python astrodynamics simulator that numerically integrates the planar Earth–Moon three-body equations of motion (`DOP853`) to model a Trans-Lunar Injection (TLI), far-side lunar gravity-assist flyby, and atmospheric free-return trajectory.

![Mission Trajectory](artemis_lunar_trajectory.png)

## Key Outputs
- **TLI Δv (3-Body Numerical):** 3.150 km/s (Hohmann baseline: 3.135 km/s)
- **Closest Lunar Flyby (Pericynthion):** 7,395 km altitude at Day 3.40
- **Optional Lunar Orbit Insertion (LOI) Δv:** 0.675 km/s
- **Total Free-Return Duration:** 7.76 days (Earth reentry at 11.02 km/s)

## Run Locally
```bash
pip install numpy scipy matplotlib
python orbital_trajectory_simulator.py
