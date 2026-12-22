"""Render real-time MP4 animations and frame-sequence contact sheets directly from REBOUND simulations."""

from __future__ import annotations

import math
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import rebound

from Code.physics.diagnostics import simo_figure_eight_ic


ROOT = Path(__file__).resolve().parent.parent
ANIM_DIR = ROOT / "Results" / "animations"
FIG_DIR = ROOT / "Results" / "figures"


def render_mp4_from_frames(frame_pattern: str, out_mp4: Path, fps: int = 30) -> None:
    cmd = [
        "ffmpeg", "-y", "-framerate", str(fps),
        "-i", frame_pattern,
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
        str(out_mp4),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def animate_figure_eight(tmp_dir: Path) -> Path:
    masses, pos, vel, T = simo_figure_eight_ic()
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    for m, r, v in zip(masses, pos, vel):
        sim.add(m=float(m), x=float(r[0]), y=float(r[1]), z=0.0, vx=float(v[0]), vy=float(v[1]), vz=0.0)

    n_frames = 120
    ts = np.linspace(0.0, 2.0 * T, n_frames)
    hist = np.zeros((n_frames, 3, 2))
    for i, t in enumerate(ts):
        if i > 0:
            sim.integrate(t)
        for j in range(3):
            hist[i, j] = [sim.particles[j].x, sim.particles[j].y]

    fdir = tmp_dir / "fig8_frames"
    fdir.mkdir(parents=True, exist_ok=True)
    cols = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    for i in range(n_frames):
        fig, ax = plt.subplots(figsize=(5.6, 3.2))
        tail = max(0, i - 35)
        for j in range(3):
            ax.plot(hist[tail : i + 1, j, 0], hist[tail : i + 1, j, 1], color=cols[j], lw=1.8, alpha=0.8)
            ax.scatter(hist[i, j, 0], hist[i, j, 1], color=cols[j], s=70, zorder=5, label=f"Body {j+1}")
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-0.5, 0.5)
        ax.set_aspect("equal")
        ax.grid(True, alpha=0.25)
        ax.set_title(f"REBOUND IAS15 Figure-Eight Choreography  |  t = {ts[i]/T:.2f} T")
        ax.legend(loc="upper right", fontsize=7.5, ncol=3)
        fig.tight_layout()
        fig.savefig(fdir / f"frame_{i:04d}.png", dpi=130)
        plt.close(fig)

    out_mp4 = ANIM_DIR / "figure_eight_ias15.mp4"
    render_mp4_from_frames(str(fdir / "frame_%04d.png"), out_mp4, fps=30)
    return out_mp4


def animate_pythagorean(tmp_dir: Path) -> tuple[Path, Path]:
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    sim.add(m=3.0, x=1.0, y=3.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
    sim.add(m=4.0, x=-2.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
    sim.add(m=5.0, x=1.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
    sim.move_to_com()

    n_frames = 150
    ts = np.linspace(0.0, 68.0, n_frames)
    hist = np.zeros((n_frames, 3, 2))
    for i, t in enumerate(ts):
        if i > 0:
            sim.integrate(t)
        for j in range(3):
            hist[i, j] = [sim.particles[j].x, sim.particles[j].y]

    fdir = tmp_dir / "pyth_frames"
    fdir.mkdir(parents=True, exist_ok=True)
    cols = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    names = ["m1=3", "m2=4", "m3=5"]
    for i in range(n_frames):
        fig, ax = plt.subplots(figsize=(4.8, 4.8))
        tail = max(0, i - 30)
        for j in range(3):
            ax.plot(hist[tail : i + 1, j, 0], hist[tail : i + 1, j, 1], color=cols[j], lw=1.4, alpha=0.8)
            ax.scatter(hist[i, j, 0], hist[i, j, 1], color=cols[j], s=30 + 15 * (j + 1), zorder=5, label=names[j])
        ax.set_xlim(-5.5, 5.5)
        ax.set_ylim(-5.5, 5.5)
        ax.set_aspect("equal")
        ax.grid(True, alpha=0.25)
        ax.set_title(f"Pythagorean 3-Body (IAS15)  |  t = {ts[i]:.1f}  dt={sim.dt:.2e}")
        ax.legend(loc="upper left", fontsize=8)
        fig.tight_layout()
        fig.savefig(fdir / f"frame_{i:04d}.png", dpi=130)
        plt.close(fig)

    out_mp4 = ANIM_DIR / "pythagorean_ias15.mp4"
    render_mp4_from_frames(str(fdir / "frame_%04d.png"), out_mp4, fps=24)

    # Save 6-panel contact sheet screenshot of key simulation frames
    snap_indices = [0, 34, 65, 95, 125, 149]
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.6))
    for ax, idx in zip(axes.ravel(), snap_indices):
        tail = max(0, idx - 25)
        for j in range(3):
            ax.plot(hist[tail : idx + 1, j, 0], hist[tail : idx + 1, j, 1], color=cols[j], lw=1.3, alpha=0.85)
            ax.scatter(hist[idx, j, 0], hist[idx, j, 1], color=cols[j], s=25 + 12 * (j + 1), zorder=5, label=names[j])
        ax.set_xlim(-5.5, 5.5)
        ax.set_ylim(-5.5, 5.5)
        ax.set_aspect("equal")
        ax.grid(True, alpha=0.25)
        ax.set_title(f"t = {ts[idx]:.1f}", fontsize=9.5)
    axes[0, 0].legend(fontsize=7.5, loc="upper left")
    fig.suptitle("Live REBOUND (IAS15) Pythagorean Three-Body Evolution & Ejection", fontsize=12)
    fig.tight_layout()
    contact_png = ANIM_DIR / "pythagorean_contact_sheet.png"
    fig.savefig(contact_png, dpi=180)
    plt.close(fig)
    return out_mp4, contact_png


def main() -> None:
    ANIM_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path("/private/var/folders/yh/zbb2bmx55710y8y9v60vsdgr0000gn/T/opencode/anim_tmp")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    m1 = animate_figure_eight(tmp_dir)
    m2, c2 = animate_pythagorean(tmp_dir)
    print("Generated animations:", m1, m2, c2)


if __name__ == "__main__":
    main()
