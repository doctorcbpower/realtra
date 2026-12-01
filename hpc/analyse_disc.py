#!/usr/bin/env python3
"""Measure how a disc galaxy evolves in a live N-body run, and compare runs.

    python hpc/analyse_disc.py RUN_DIR [RUN_DIR ...] [--out DIR] [--plot]

Each RUN_DIR is one written by setup_run.py (``galaxy.toml``, ``output/snap_*.hdf5``).  Particle types follow GalIC:
1 halo, 2 stellar disc, 3 bulge.  For every snapshot the centre is found from the stars and bulge, the frame is rotated
so that the angular momentum of the inner disc points along z, and the script measures

* the disc, in radial bins of R / Rd: surface density, sigma_R, sigma_phi, sigma_z, mean v_phi and thickness
  z0 = median |z| / 0.549 (a sech^2 layer);
* the bar: the m = 2 Fourier amplitude A2 / A0 of the stars in narrow annuli, its largest value and radius, and the
  amplitude and phase of all stars inside 1.5 Rd;
* the shapes c/a of halo and bulge in radial shells, assuming symmetry about the disc axis;
* the mass of each component inside a set of radii, and the tilt of the disc.

Output, per run: ``<name>.npz`` (every snapshot) and a printed summary of the change from the first snapshot to the
mean of the last quarter of the run; with several runs the summaries are side by side.  ``--plot`` also writes figures if
matplotlib is installed.  Needs numpy, h5py and the galaxy_components package.
"""
import argparse
import re
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
try:
    from galaxy_components.model import build_model
    from galaxy_components.params import read_params
except ImportError:                            # running from a checkout without installing the package
    sys.path.insert(0, str(HERE.parent))
    from galaxy_components.model import build_model
    from galaxy_components.params import read_params

CODE_TIME_GYR = 3.085678e21 / 1e5 / 3.15576e16           # kpc / (km/s) in Gyr
R_BINS = np.array([0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0])        # disc, R / Rd
BAR_BINS = np.linspace(0.1, 3.0, 16)                                    # annuli for A2, R / Rd
SHELLS = np.array([0.1, 0.5, 1.0, 2.0, 4.0, 8.0])                      # halo and bulge, r / Rd
RADII = np.array([0.5, 1.0, 2.0, 4.0, 8.0])                             # enclosed mass, r / Rd
HALF_MASS_SECH2 = np.arctanh(0.5)                                       # median |z| / z0 = 0.549


# ---------------------------------------------------------------- reading
def read_snapshot(path):
    """time [Gyr] and {type: (pos, vel, mass)}."""
    with h5py.File(path, "r") as f:
        time = float(f["Header"].attrs["Time"]) * CODE_TIME_GYR
        table = np.asarray(f["Header"].attrs["MassTable"], dtype=float)
        parts = {}
        for t in range(6):
            key = f"PartType{t}"
            if key not in f:
                continue
            g = f[key]
            pos = g["Coordinates"][:].astype(float)
            mass = g["Masses"][:].astype(float) if "Masses" in g else np.full(len(pos), table[t])
            parts[t] = (pos, g["Velocities"][:].astype(float), mass)
    return time, parts


def snapshot_files(run_dir):
    files = sorted((Path(run_dir) / "output").glob("snap_*.hdf5"),
                   key=lambda f: int(re.findall(r"\d+", f.stem)[-1]))
    if not files:
        raise SystemExit(f"no snapshots in {run_dir}/output")
    return files


# ---------------------------------------------------------------- the disc frame
def centre(parts, rd):
    """Centre and its velocity: shrinking spheres on the stars and bulge (the halo if there are neither)."""
    types = [t for t in (2, 3) if t in parts] or [1]
    pos, vel, mass = (np.concatenate([parts[t][k] for t in types]) for k in range(3))
    c = np.median(pos, axis=0)
    for radius in rd * np.array([8.0, 4.0, 2.0, 1.0, 0.6, 0.4]):
        for _ in range(3):
            s = np.linalg.norm(pos - c, axis=1) < radius
            if s.sum() < 100:
                break
            c = np.average(pos[s], axis=0, weights=mass[s])
    s = np.linalg.norm(pos - c, axis=1) < rd
    return c, np.average(vel[s], axis=0, weights=mass[s])


def rotation_to_z(axis):
    """Rotation matrix taking the unit vector ``axis`` to +z by the shortest arc."""
    a = axis / np.linalg.norm(axis)
    v = np.cross(a, [0.0, 0.0, 1.0])
    c = a[2]
    if c < -1 + 1e-12:
        return np.diag([1.0, -1.0, -1.0])
    k = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + k + k @ k / (1 + c)


def align(parts, rd):
    """Particles in the disc frame, and the disc's tilt [deg] against the z axis of the run."""
    c, vc = centre(parts, rd)
    moved = {t: (p - c, v - vc, m) for t, (p, v, m) in parts.items()}
    p, v, m = moved[2]
    s = np.linalg.norm(p, axis=1) < 3 * rd
    ang = np.sum(m[s, None] * np.cross(p[s], v[s]), axis=0)
    rot = rotation_to_z(ang)
    tilt = np.degrees(np.arccos(np.clip(ang[2] / np.linalg.norm(ang), -1, 1)))
    return {t: (p @ rot.T, v @ rot.T, m) for t, (p, v, m) in moved.items()}, tilt


# ---------------------------------------------------------------- measurements
def disc_profiles(pos, vel, mass, rd):
    R = np.hypot(pos[:, 0], pos[:, 1])
    Rs = np.maximum(R, 1e-12)
    vr = (pos[:, 0] * vel[:, 0] + pos[:, 1] * vel[:, 1]) / Rs
    vp = (pos[:, 0] * vel[:, 1] - pos[:, 1] * vel[:, 0]) / Rs
    keys = ("Sigma", "sigma_R", "sigma_phi", "sigma_z", "v_phi", "z0")
    out = {k: np.full(len(R_BINS) - 1, np.nan) for k in keys}
    for i, (a, b) in enumerate(zip(R_BINS[:-1] * rd, R_BINS[1:] * rd)):
        s = (R >= a) & (R < b)
        if s.sum() < 20:
            continue
        w = mass[s]
        mean = lambda q: np.average(q, weights=w)
        spread = lambda q: np.sqrt(mean((q - mean(q)) ** 2))
        out["Sigma"][i] = w.sum() / (np.pi * (b * b - a * a))
        out["sigma_R"][i], out["sigma_phi"][i], out["sigma_z"][i] = spread(vr[s]), spread(vp[s]), spread(vel[s, 2])
        out["v_phi"][i] = mean(vp[s])
        out["z0"][i] = np.median(np.abs(pos[s, 2])) / HALF_MASS_SECH2
    return out


def fourier2(phi, mass):
    c = np.sum(mass * np.exp(2j * phi)) / mass.sum()
    return abs(c), 0.5 * np.angle(c)


def bar(pos, mass, rd):
    R, phi = np.hypot(pos[:, 0], pos[:, 1]), np.arctan2(pos[:, 1], pos[:, 0])
    prof = np.full(len(BAR_BINS) - 1, np.nan)
    for i, (a, b) in enumerate(zip(BAR_BINS[:-1] * rd, BAR_BINS[1:] * rd)):
        s = (R >= a) & (R < b)
        if s.sum() >= 100:
            prof[i] = fourier2(phi[s], mass[s])[0]
    inner = R < 1.5 * rd
    amp, phase = fourier2(phi[inner], mass[inner])
    good = np.isfinite(prof)
    k = int(np.nanargmax(prof)) if good.any() else 0
    mid = 0.5 * (BAR_BINS[1:] + BAR_BINS[:-1])
    return dict(A2=prof, A2_max=prof[k] if good.any() else np.nan, A2_max_R=mid[k], A2_inner=amp,
                bar_phase=np.degrees(phase))


def axis_ratio(pos, mass, a, b):
    """c/a of the particles in the ellipsoidal shell a <= sqrt(R^2 + (z/q)^2) < b, iterated, about the z axis."""
    q = 1.0
    R2, z2 = pos[:, 0] ** 2 + pos[:, 1] ** 2, pos[:, 2] ** 2
    for _ in range(100):                      # converges slowly where the density is nearly uniform
        m2 = R2 + z2 / q ** 2
        s = (m2 >= a * a) & (m2 < b * b)
        if s.sum() < 100:
            return np.nan
        new = np.sqrt(2 * np.sum(mass[s] * z2[s]) / np.sum(mass[s] * R2[s]))
        if abs(new - q) < 2e-5:
            return new
        q = new
    return q


def measure(parts, rd):
    """Every measurement of one snapshot ({type: (pos, vel, mass)})."""
    if 2 not in parts:
        raise SystemExit("the snapshot has no stellar disc (PartType2)")
    moved, tilt = align(parts, rd)
    p, v, m = moved[2]
    out = dict(tilt=tilt, **disc_profiles(p, v, m, rd), **bar(p, m, rd))
    for t, name in ((1, "halo"), (3, "bulge")):
        if t in moved:
            pos, _, mass = moved[t]
            out[f"q_{name}"] = np.array([axis_ratio(pos, mass, a, b) for a, b in zip(SHELLS[:-1] * rd, SHELLS[1:] * rd)])
    for t, name in ((1, "halo"), (2, "disc"), (3, "bulge")):
        if t in moved:
            pos, _, mass = moved[t]
            r = np.linalg.norm(pos, axis=1)
            out[f"m_{name}"] = np.array([mass[r < x * rd].sum() for x in RADII])
    return out


def analyse(run_dir, rd=None):
    """Time series of ``measure`` over the snapshots of a run: dict of arrays, with 't' [Gyr], 'rd' and 'z0_model'."""
    run_dir = Path(run_dir)
    z0 = np.nan
    toml = run_dir / "galaxy.toml"
    if toml.exists():
        p = read_params(toml)
        m = build_model(p, verbose=False)
        rd = m.rdisc if rd is None else rd
        z0 = p.zdisc * m.rdisc
    if rd is None:
        raise SystemExit(f"{run_dir}: no galaxy.toml, so give the disc scale length with --rd")
    series = {"t": []}
    for f in snapshot_files(run_dir):
        t, parts = read_snapshot(f)
        series["t"].append(t)
        for k, v in measure(parts, rd).items():
            series.setdefault(k, []).append(v)
    return dict({k: np.array(v) for k, v in series.items()}, rd=rd, z0_model=z0)


# ---------------------------------------------------------------- summary
def late(series, key):
    """Mean over the snapshots of the last quarter of the run."""
    t = series["t"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # a bin with too few particles stays NaN
        return np.nanmean(series[key][t >= t[-1] - 0.25 * (t[-1] - t[0]) - 1e-9], axis=0)


def summary(results):
    """Text comparing runs: the change from the first snapshot to the last quarter."""
    names = list(results)
    width = max(14, max(len(n) for n in names) + 2)
    row = lambda label, values: f"{label:<34s}" + "".join(f"{v:>{width}s}" for v in values)
    out = [row("run", names), row("last time [Gyr]", [f"{r['t'][-1]:.2f}" for r in results.values()])]
    mid = np.sqrt(R_BINS[1:] * R_BINS[:-1])
    for key, label in (("Sigma", "Sigma"), ("sigma_R", "sigma_R"), ("sigma_z", "sigma_z"), ("z0", "thickness")):
        out.append(f"-- {label}: late / initial")
        for i, x in enumerate(mid):
            out.append(row(f"   R = {x:.2f} Rd", [f"{late(r, key)[i] / r[key][0][i]:.3f}" for r in results.values()]))
    out.append("-- bar (m = 2 amplitude of the stars)")
    out.append(row("   inside 1.5 Rd, initial", [f"{r['A2_inner'][0]:.3f}" for r in results.values()]))
    out.append(row("   inside 1.5 Rd, late", [f"{late(r, 'A2_inner'):.3f}" for r in results.values()]))
    out.append(row("   largest in any annulus, ever", [f"{np.nanmax(r['A2_max']):.3f}" for r in results.values()]))
    out.append(row("   first time A2 > 0.2 [Gyr]",
                   [f"{r['t'][r['A2_max'] > 0.2][0]:.2f}" if (r["A2_max"] > 0.2).any() else "never"
                    for r in results.values()]))
    out.append(row("disc tilt, late [deg]", [f"{late(r, 'tilt'):.2f}" for r in results.values()]))
    shell = np.sqrt(SHELLS[1:] * SHELLS[:-1])
    for name in ("halo", "bulge"):
        if all(f"q_{name}" in r for r in results.values()):
            out.append(f"-- {name} c/a: initial -> late")
            for i, x in enumerate(shell):
                out.append(row(f"   r = {x:.2f} Rd",
                               [f"{r[f'q_{name}'][0][i]:.3f}->{late(r, f'q_{name}')[i]:.3f}" for r in results.values()]))
    for name in ("halo", "disc", "bulge"):
        if all(f"m_{name}" in r for r in results.values()):
            out.append(f"-- {name} mass inside r: late / initial")
            for i, x in enumerate(RADII):
                out.append(row(f"   r = {x:g} Rd", [f"{late(r, f'm_{name}')[i] / r[f'm_{name}'][0][i]:.3f}"
                                                      for r in results.values()]))
    return "\n".join(out)


def plot(results, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no figures")
        return
    mid = np.sqrt(R_BINS[1:] * R_BINS[:-1])
    fig, axes = plt.subplots(len(results), 4, figsize=(16, 3.2 * len(results)), squeeze=False)
    for row, (name, r) in zip(axes, results.items()):
        for ax, key in zip(row[:3], ("Sigma", "sigma_R", "z0")):
            ax.plot(mid, r[key][0], "k--", label=f"t = {r['t'][0]:.1f}")
            ax.plot(mid, late(r, key), "C0", label="last quarter")
            ax.set(xlabel="R / Rd", ylabel=key, title=name)
            if key != "z0":
                ax.set_yscale("log")
        if np.isfinite(r["z0_model"]):
            row[2].axhline(r["z0_model"], color="0.6", lw=0.8)
        row[0].legend()
        row[3].plot(r["t"], r["A2_inner"], label="R < 1.5 Rd")
        row[3].plot(r["t"], r["A2_max"], label="largest annulus")
        row[3].set(xlabel="t [Gyr]", ylabel="A2 / A0", title=name, ylim=(0, None))
        row[3].legend()
    fig.tight_layout()
    fig.savefig(Path(outdir) / "disc_evolution.png", dpi=130)
    print(f"wrote {Path(outdir) / 'disc_evolution.png'}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="run directories")
    ap.add_argument("--rd", type=float, help="disc scale length [kpc] (default: from each run's galaxy.toml)")
    ap.add_argument("--out", default="disc_analysis")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args(argv)
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    results = {}
    for run in args.runs:
        name = Path(run).resolve().name
        if name in results:
            name = f"{name}_{len(results)}"
        results[name] = analyse(run, args.rd)
        np.savez(outdir / f"{name}.npz", R_bins=R_BINS, bar_bins=BAR_BINS, shells=SHELLS, radii=RADII, **results[name])
    text = summary(results)
    (outdir / "summary.txt").write_text(text + "\n")
    print(text)
    if args.plot:
        plot(results, outdir)


if __name__ == "__main__":
    main()
