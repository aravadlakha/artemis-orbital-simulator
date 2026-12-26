"""
Earth-Moon Orbital Trajectory Simulator (Artemis II-Inspired Free-Return Mission)
Author: Arav Adlakha

Numerically integrates the planar Earth-Moon three-body equations of motion in an
Earth-Centered Inertial (ECI) frame to model a Trans-Lunar Injection (TLI),
lunar gravity-assist flyby, and atmospheric free-return trajectory.

Computes:
  - Analytical Hohmann transfer delta-v baseline vs. 3-body numerical TLI delta-v
  - Pericynthion (closest lunar approach) altitude, velocity, and elapsed time
  - Hypothetical Lunar Orbit Insertion (LOI) delta-v for circular capture at flyby
  - Earth reentry interface velocity and total mission duration
"""

import argparse
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


# =============================================================================
# Physical Constants (km, s)
# =============================================================================
MU_EARTH = 398600.4418      # Earth gravitational parameter (km^3 / s^2)
MU_MOON = 4902.800066       # Moon gravitational parameter (km^3 / s^2)
R_EARTH = 6378.137          # Mean equatorial radius of Earth (km)
R_MOON = 1737.4             # Mean radius of the Moon (km)
D_EARTH_MOON = 384400.0     # Mean Earth-Moon distance (km)
OMEGA_MOON = np.sqrt((MU_EARTH + MU_MOON) / D_EARTH_MOON**3)  # rad/s


def moon_position(t: float, theta0_rad: float) -> np.ndarray:
    """Return the Moon's (x, y) position in the ECI frame at time t (seconds)."""
    theta = theta0_rad + OMEGA_MOON * t
    return np.array([D_EARTH_MOON * np.cos(theta), D_EARTH_MOON * np.sin(theta)])


def moon_velocity(t: float, theta0_rad: float) -> np.ndarray:
    """Return the Moon's (vx, vy) velocity in the ECI frame at time t (seconds)."""
    theta = theta0_rad + OMEGA_MOON * t
    v_mag = OMEGA_MOON * D_EARTH_MOON
    return np.array([-v_mag * np.sin(theta), v_mag * np.cos(theta)])


def equations_of_motion(t: float, state: np.ndarray, theta0_rad: float) -> list:
    """
    2D Earth-Moon three-body equations of motion in an Earth-centered frame:
        a = -mu_E * r / |r|^3  -  mu_M * (r - r_M) / |r - r_M|^3  -  mu_M * r_M / |r_M|^3
    The third term accounts for the non-inertial acceleration of Earth caused by the Moon.
    """
    rx, ry, vx, vy = state
    r_vec = np.array([rx, ry])
    r_moon = moon_position(t, theta0_rad)
    r_rel = r_vec - r_moon

    r_norm = np.linalg.norm(r_vec)
    r_rel_norm = np.linalg.norm(r_rel)
    r_moon_norm = np.linalg.norm(r_moon)

    acc_earth = -MU_EARTH * r_vec / (r_norm**3)
    acc_moon = -MU_MOON * r_rel / (r_rel_norm**3)
    acc_indirect = -MU_MOON * r_moon / (r_moon_norm**3)

    acc = acc_earth + acc_moon + acc_indirect
    return [vx, vy, acc[0], acc[1]]


def hohmann_baseline_dv(leo_alt_km: float) -> float:
    """Compute analytical two-body Hohmann transfer TLI delta-v from LEO to lunar distance."""
    r1 = R_EARTH + leo_alt_km
    r2 = D_EARTH_MOON
    v_circ = np.sqrt(MU_EARTH / r1)
    v_transfer = np.sqrt(MU_EARTH * (2.0 / r1 - 2.0 / (r1 + r2)))
    return v_transfer - v_circ


def run_simulation(
    leo_alt_km: float = 185.0,
    dv_tli_kms: float = 3.1500,
    moon_phase_deg: float = 37.29,
    max_days: float = 9.5,
):
    """Integrate the lunar free-return trajectory and compute mission metrics."""
    r0 = R_EARTH + leo_alt_km
    v_leo = np.sqrt(MU_EARTH / r0)
    v0 = v_leo + dv_tli_kms
    theta0_rad = np.deg2rad(moon_phase_deg)

    # Initial state: perigee at (0, -r0) moving prograde (+x) immediately post-TLI
    y0 = [0.0, -r0, v0, 0.0]

    # Terminal event: Earth atmospheric entry interface (80 km altitude)
    def reentry_event(t, y, _theta0):
        return np.hypot(y[0], y[1]) - (R_EARTH + 80.0)
    reentry_event.terminal = True
    reentry_event.direction = -1

    # Terminal event: Lunar surface safety check
    def lunar_impact_event(t, y, th0):
        rm = moon_position(t, th0)
        return np.hypot(y[0] - rm[0], y[1] - rm[1]) - R_MOON
    lunar_impact_event.terminal = True
    lunar_impact_event.direction = -1

    sol = solve_ivp(
        equations_of_motion,
        t_span=(0.0, max_days * 86400.0),
        y0=y0,
        args=(theta0_rad,),
        method="DOP853",
        rtol=1e-9,
        atol=1e-9,
        events=[reentry_event, lunar_impact_event],
        dense_output=True,
    )

    # Sample densely up to the actual mission end time
    t_dense = np.linspace(0.0, sol.t[-1], 4000)
    y_dense = sol.sol(t_dense)
    rx, ry, vx, vy = y_dense

    # Compute Moon trajectory and relative distances
    moon_coords = np.array([moon_position(ti, theta0_rad) for ti in t_dense])
    d_earth_alt = np.hypot(rx, ry) - R_EARTH
    d_moon_alt = np.hypot(rx - moon_coords[:, 0], ry - moon_coords[:, 1]) - R_MOON
    speed = np.hypot(vx, vy)

    # Identify pericynthion (closest approach to Moon)
    idx_peri = int(np.argmin(d_moon_alt))
    t_peri_days = t_dense[idx_peri] / 86400.0
    peri_alt_km = d_moon_alt[idx_peri]

    # Compute Moon-relative speed at pericynthion and hypothetical LOI delta-v
    v_moon_peri = moon_velocity(t_dense[idx_peri], theta0_rad)
    v_rel_peri = np.hypot(vx[idx_peri] - v_moon_peri[0], vy[idx_peri] - v_moon_peri[1])
    v_circ_lunar = np.sqrt(MU_MOON / (R_MOON + peri_alt_km))
    dv_loi_at_peri = v_rel_peri - v_circ_lunar

    metrics = {
        "leo_alt_km": leo_alt_km,
        "v_leo_kms": v_leo,
        "dv_hohmann_kms": hohmann_baseline_dv(leo_alt_km),
        "dv_tli_kms": dv_tli_kms,
        "v_post_tli_kms": v0,
        "t_peri_days": t_peri_days,
        "peri_alt_km": peri_alt_km,
        "v_rel_peri_kms": v_rel_peri,
        "dv_loi_at_peri_kms": dv_loi_at_peri,
        "mission_days": t_dense[-1] / 86400.0,
        "reentry_speed_kms": speed[-1],
        "reentry_achieved": len(sol.t_events[0]) > 0,
        "idx_peri": idx_peri,
        "theta0_rad": theta0_rad,
    }
    return t_dense, y_dense, moon_coords, d_earth_alt, d_moon_alt, speed, metrics


def plot_mission(t_dense, y_dense, moon_coords, d_earth_alt, d_moon_alt, speed, metrics, output_path="artemis_lunar_trajectory.png"):
    """Create a 2-panel mission visualization of the trajectory and flight telemetry."""
    rx, ry = y_dense[0], y_dense[1]
    t_days = t_dense / 86400.0
    idx_p = metrics["idx_peri"]

    plt.style.use("dark_background")
    fig = plt.figure(figsize=(13.5, 6.8), dpi=180)
    fig.patch.set_facecolor("#0B1020")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1.0], wspace=0.26, hspace=0.34)

    # --- Left Panel: Earth-Moon Inertial Trajectory ---
    ax_traj = fig.add_subplot(gs[:, 0])
    ax_traj.set_facecolor("#0F172A")

    # Moon's circular orbit reference
    orbit_ang = np.linspace(0, 2 * np.pi, 400)
    ax_traj.plot(
        D_EARTH_MOON * np.cos(orbit_ang) / 1e3,
        D_EARTH_MOON * np.sin(orbit_ang) / 1e3,
        color="#334155", linestyle="--", linewidth=1.0, label="Moon Orbit"
    )

    # Outbound vs Return trajectory legs
    ax_traj.plot(rx[:idx_p+1] / 1e3, ry[:idx_p+1] / 1e3, color="#38BDF8", linewidth=2.2, label="Outbound (TLI to Flyby)")
    ax_traj.plot(rx[idx_p:] / 1e3, ry[idx_p:] / 1e3, color="#F59E0B", linewidth=2.2, label="Free-Return (Flyby to Reentry)")

    # Earth & Moon markers (scaled for visibility)
    ax_traj.scatter([0], [0], s=260, color="#2563EB", edgecolors="#93C5FD", linewidths=1.5, zorder=6, label="Earth")
    ax_traj.scatter(
        [moon_coords[0, 0] / 1e3], [moon_coords[0, 1] / 1e3],
        s=75, color="#64748B", edgecolors="#CBD5E1", linewidths=1.0, zorder=5, label="Moon at TLI"
    )
    ax_traj.scatter(
        [moon_coords[idx_p, 0] / 1e3], [moon_coords[idx_p, 1] / 1e3],
        s=110, color="#E2E8F0", edgecolors="#FFFFFF", linewidths=1.2, zorder=6, label="Moon at Pericynthion"
    )
    ax_traj.scatter(
        [rx[idx_p] / 1e3], [ry[idx_p] / 1e3],
        s=55, color="#EF4444", marker="x", linewidths=2.0, zorder=7,
        label=f"Flyby ({metrics['peri_alt_km']:,.0f} km alt)"
    )

    ax_traj.set_aspect("equal", adjustable="box")
    ax_traj.set_xlim(-220, 440)
    ax_traj.set_ylim(-140, 460)
    ax_traj.set_xlabel("X Position — ECI (x1,000 km)", color="#CBD5E1", fontsize=10)
    ax_traj.set_ylabel("Y Position — ECI (x1,000 km)", color="#CBD5E1", fontsize=10)
    ax_traj.set_title("Earth-Moon Free-Return Trajectory (ECI Frame)", color="#F8FAFC", fontsize=12, fontweight="bold", pad=10)
    ax_traj.grid(color="#1E293B", linestyle=":", linewidth=0.8)
    ax_traj.legend(loc="lower right", frameon=True, facecolor="#0B1020", edgecolor="#334155", fontsize=8.2)

    # --- Top Right: Distances vs Mission Elapsed Time ---
    ax_dist = fig.add_subplot(gs[0, 1])
    ax_dist.set_facecolor("#0F172A")
    ax_dist.plot(t_days, d_earth_alt / 1e3, color="#38BDF8", linewidth=2.0, label="Altitude above Earth")
    ax_dist.plot(t_days, d_moon_alt / 1e3, color="#E2E8F0", linewidth=1.8, linestyle="--", label="Altitude above Moon")
    ax_dist.axvline(metrics["t_peri_days"], color="#EF4444", linestyle=":", linewidth=1.2, label=f"Pericynthion (Day {metrics['t_peri_days']:.2f})")
    ax_dist.set_ylabel("Altitude (x1,000 km)", color="#CBD5E1", fontsize=9.5)
    ax_dist.set_title("Spacecraft Distance Telemetry", color="#F8FAFC", fontsize=11, fontweight="bold")
    ax_dist.grid(color="#1E293B", linestyle=":", linewidth=0.8)
    ax_dist.legend(loc="upper right", frameon=True, facecolor="#0B1020", edgecolor="#334155", fontsize=8.0)

    # --- Bottom Right: Velocity Profile vs Mission Elapsed Time ---
    ax_vel = fig.add_subplot(gs[1, 1])
    ax_vel.set_facecolor("#0F172A")
    ax_vel.plot(t_days, speed, color="#F59E0B", linewidth=2.0, label="ECI Speed (km/s)")
    ax_vel.axvline(metrics["t_peri_days"], color="#EF4444", linestyle=":", linewidth=1.2)
    ax_vel.annotate(
        f"TLI: {metrics['v_post_tli_kms']:.2f} km/s\n(dv = {metrics['dv_tli_kms']:.3f} km/s)",
        xy=(0.05, metrics["v_post_tli_kms"]), xytext=(1.1, 8.8),
        arrowprops=dict(arrowstyle="->", color="#94A3B8"), color="#F8FAFC", fontsize=8.3
    )
    ax_vel.annotate(
        f"Reentry: {metrics['reentry_speed_kms']:.2f} km/s",
        xy=(metrics["mission_days"], metrics["reentry_speed_kms"]),
        xytext=(metrics["mission_days"] - 3.2, 8.8),
        arrowprops=dict(arrowstyle="->", color="#94A3B8"), color="#F8FAFC", fontsize=8.3
    )
    ax_vel.set_xlabel("Mission Elapsed Time (Days)", color="#CBD5E1", fontsize=9.5)
    ax_vel.set_ylabel("Speed (km/s)", color="#CBD5E1", fontsize=9.5)
    ax_vel.set_title("Spacecraft Velocity Profile", color="#F8FAFC", fontsize=11, fontweight="bold")
    ax_vel.grid(color="#1E293B", linestyle=":", linewidth=0.8)

    fig.suptitle(
        "Artemis II-Inspired Lunar Free-Return Mission Simulator  |  3-Body Numerical Integration (DOP853)",
        color="#FFFFFF", fontsize=13.5, fontweight="bold", y=0.97
    )
    plt.savefig(output_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description="Earth-Moon 3-body orbital trajectory simulator"
    )
    parser.add_argument(
        "--alt", type=float, default=185.0,
        help="Starting circular LEO altitude in km (default: 185.0)"
    )
    parser.add_argument(
        "--dv", type=float, default=3.1500,
        help="Trans-Lunar Injection delta-v in km/s (default: 3.1500)"
    )
    parser.add_argument(
        "--phase", type=float, default=37.29,
        help="Initial Moon phase angle in degrees (default: 37.29)"
    )
    parser.add_argument(
        "--days", type=float, default=9.5,
        help="Max simulation duration in days (default: 9.5)"
    )
    parser.add_argument(
        "--output", type=str, default="artemis_lunar_trajectory.png",
        help="Output plot filename (default: artemis_lunar_trajectory.png)"
    )
    args = parser.parse_args()

    t_dense, y_dense, moon_coords, d_earth_alt, d_moon_alt, speed, m = run_simulation(
        leo_alt_km=args.alt,
        dv_tli_kms=args.dv,
        moon_phase_deg=args.phase,
        max_days=args.days,
    )

    print("=" * 64)
    print("  EARTH-MOON ORBITAL TRAJECTORY SIMULATOR — MISSION SUMMARY")
    print("=" * 64)
    print(f"  Initial Parking Orbit (LEO)    : {m['leo_alt_km']:.1f} km altitude")
    print(f"  Circular LEO Velocity          : {m['v_leo_kms']:.3f} km/s")
    print(f"  Analytical Hohmann TLI dv      : {m['dv_hohmann_kms']:.3f} km/s")
    print(f"  3-Body Numerical TLI dv        : {m['dv_tli_kms']:.3f} km/s")
    print(f"  Post-TLI Injection Velocity    : {m['v_post_tli_kms']:.3f} km/s")
    print("-" * 64)
    print(f"  Pericynthion Elapsed Time      : {m['t_peri_days']:.2f} days")
    print(f"  Closest Lunar Flyby Altitude   : {m['peri_alt_km']:,.1f} km")
    print(f"  Moon-Relative Flyby Velocity   : {m['v_rel_peri_kms']:.3f} km/s")
    print(f"  Optional Capture Burn (LOI dv) : {m['dv_loi_at_peri_kms']:.3f} km/s (circular @ flyby alt)")
    print("-" * 64)
    print(f"  Earth Reentry Achieved (80 km) : {m['reentry_achieved']}")
    print(f"  Total Free-Return Duration     : {m['mission_days']:.2f} days")
    print(f"  Atmospheric Entry Velocity     : {m['reentry_speed_kms']:.3f} km/s")
    print("=" * 64)

    plot_mission(
        t_dense, y_dense, moon_coords, d_earth_alt, d_moon_alt, speed, m,
        output_path=args.output,
    )
    print(f"Saved trajectory plot -> {args.output}")


if __name__ == "__main__":
    main()
