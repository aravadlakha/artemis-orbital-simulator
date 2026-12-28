# Earth–Moon Orbital Trajectory Simulator (Artemis II–Inspired)

**[🚀 Launch Live 3D Interactive Simulator](https://aravadlakha.github.io/artemis-orbital-simulator/)**

A cislunar restricted 3-body orbital mechanics simulator modeling Artemis II–inspired free-return trajectories, direct lunar impacts, and gravity-assist escape maneuvers. Includes both a **real-time 3D WebGL mission control app** (`index.html`) and a **high-precision Python CLI solver** (`orbital_trajectory_simulator.py`).

---

## Interactive 3D Web Simulator

Hosted directly via GitHub Pages with zero build dependencies—open the live link above or serve `index.html` locally.

### Key Capabilities
* **3D Adaptive RK45 Physics Engine:** Client-side Dormand-Prince RK45 integrator (`rtol = 1e-8`, `atol = 1e-8`) with cubic Hermite resampling and bisection event detection for **80 km Earth Reentry**, **0 km Lunar Impact**, and **Hyperbolic Escape**.
* **Photorealistic WebGL Rendering (Three.js + Custom GLSL):**
  * **Earth:** Custom day/night shader with continental biomes, ocean specular sunlight glint, twilight terminator scattering, night-side city lights, drifting clouds, and a volumetric Rayleigh Fresnel atmosphere halo.
  * **Moon:** Procedurally bump-mapped lunar regolith, dark basaltic maria, multi-scale craters with bright ejecta rays, tidal locking, and Earthshine bounce lighting.
  * **Spacecraft & Environment:** Detailed Orion + European Service Module (ESM) with X-wing solar arrays and flickering TLI plasma plume, Milky Way skybox, 6,500 spectral stars, and toggleable ACES Filmic + `UnrealBloomPass` post-processing.
* **Reference Frames & Orbital Overlays:** Switch live between **Inertial (ECI)** and **Rotating (Synodic / Figure-8)** frames; toggle the **66,100 km Lunar Sphere of Influence (SOI)**, **Earth–Moon Lagrange Points (`L1`–`L5`)**, live 3D **Velocity & Gravity Vector Arrows**, 3D labels, and **Visual 2.2x / True 1:1** scaling.
* **Live Telemetry HUD:** Mission Elapsed Time (`D HH:MM`), ECI & Moon-relative velocities, Earth/Moon altitudes, specific orbital energy ($\varepsilon$), Hohmann baseline vs. 3-body TLI $\Delta v$, optional LOI capture $\Delta v$, and a synced velocity/distance chart.

### Built-In Mission Presets

| Preset | TLI $\Delta v$ (km/s) | Phase (°) | Inc (°) | Outcome |
| :--- | :---: | :---: | :---: | :--- |
| **Artemis II** | `3.1500` | `37.29` | `0.0` | Free-return reentry (`7.76 d`, `7,395 km` pericynthion) |
| **Lunar Impact (Bullseye)** | `3.1500` | `41.00` | `0.0` | Direct lunar impact (`3.10 d`, `2.57 km/s`) |
| **Fast Impact** | `3.2000` | `46.50` | `0.0` | High-speed direct impact (`2.28 d`, `2.78 km/s`) |
| **Under-Burn Impact** | `3.1400` | `37.29` | `0.0` | Low-$\Delta v$ lunar impact (`3.54 d`, `2.53 km/s`) |
| **Close Flyby** | `3.1500` | `39.60` | `0.0` | Razor-thin `~319 km` lunar flyby |
| **3D Inclined** | `3.1500` | `37.29` | `4.0` | Out-of-plane 3D free-return (`7.91 d`) |
| **Lunar Gravity-Assist Escape** | `3.1500` | `42.30` | `0.0` | `634 km` flyby → deep-space hyperbolic slingshot |

### Keyboard Shortcuts
`Space` Play / Pause · `R` Restart · `F` Inertial / Rotating Frame · `H` Toggle HUD · `1`–`5` Camera Focus (Overview, Earth, Moon, Orion, Top)

---

## Python Numerical Solver & Mission Plot

![Artemis Lunar Trajectory](artemis_lunar_trajectory.png)

### Baseline Free-Return Metrics (`185 km` Circular LEO)

| Metric | Value |
| :--- | :--- |
| **Analytical Hohmann TLI $\Delta v$** | `3.135 km/s` |
| **3-Body Numerical TLI $\Delta v$** | `3.150 km/s` |
| **Closest Lunar Flyby (Pericynthion)** | `7,395 km` at `Day 3.40` |
| **Optional Lunar Orbit Insertion (LOI $\Delta v$)** | `0.675 km/s` (circular at pericynthion) |
| **Total Free-Return Duration** | `7.76 days` |
| **Earth Atmospheric Entry (`80 km`)** | `11.02 km/s` |

---

## Physics & Numerical Model

Both the 3D WebGL engine and Python solver propagate the spacecraft state in an **Earth-Centered Inertial (ECI)** frame under Earth gravity, Moon gravity, and the indirect acceleration term correcting for Earth's motion around the Earth–Moon barycenter:

$$\ddot{\mathbf{r}} = -\frac{\mu_E}{\Vert{}\mathbf{r}\Vert{}^3}\mathbf{r} - \frac{\mu_M}{\Vert{}\mathbf{r} - \mathbf{r}_M(t)\Vert{}^3}\big(\mathbf{r} - \mathbf{r}_M(t)\big) - \frac{\mu_M}{\Vert{}\mathbf{r}_M(t)\Vert{}^3}\mathbf{r}_M(t)$$

* **Python Backend:** `scipy.integrate.solve_ivp` using the 8th-order Dormand–Prince method (`DOP853`, `rtol = 1e-9`, `atol = 1e-9`) with terminal event triggers for atmospheric reentry and lunar impact.
* **3D Web Engine:** Custom JavaScript 3D adaptive `RK45` solver (`rtol = 1e-8`, `atol = 1e-8`) with identical physical constants ($\mu_E = 398,600.4418\text{ km}^3/\text{s}^2$, $\mu_M = 4,902.800066\text{ km}^3/\text{s}^2$, $D_{EM} = 384,400\text{ km}$).

---

## Run Locally

### 1. Python CLI Simulator
```bash
pip install numpy scipy matplotlib
python orbital_trajectory_simulator.py
```

Override mission parameters directly from the terminal:

```bash
# Direct lunar impact (bullseye)
python orbital_trajectory_simulator.py --phase 41.0 --output lunar_impact.png

# Fast high-energy lunar impact
python orbital_trajectory_simulator.py --dv 3.20 --phase 46.5 --output lunar_impact_fast.png

# Custom flyby from ISS altitude
python orbital_trajectory_simulator.py --alt 400 --dv 3.10 --phase 36.8 --output iss_flyby.png
```

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--alt` | Starting circular LEO altitude (km) | `185.0` |
| `--dv` | Trans-Lunar Injection $\Delta v$ (km/s) | `3.1500` |
| `--phase` | Initial Moon phase angle (deg) | `37.29` |
| `--days` | Max simulation duration (days) | `9.5` |
| `--output` | Output plot filename | `artemis_lunar_trajectory.png` |

### 2. 3D Web Simulator (Local Server)
```bash
python -m http.server 8000
```
Open `http://localhost:8000` in any modern WebGL-enabled browser.

---

## Repository Structure

```text
├── index.html                        # Self-contained 3D WebGL simulator (GitHub Pages entry)
├── orbital_trajectory_simulator.py   # Python DOP853 3-body solver & Matplotlib plotter
├── artemis_lunar_trajectory.png      # Generated baseline free-return mission plot
└── README.md                         # Project documentation
```
