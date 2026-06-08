"""Run the crosstalk + GND guard experiment and save figures, GIFs and a
time-series plot.

Four configurations are compared on the same grid with the same excitation:

1. ``bare``         -- two parallel signal traces, no guard between them
2. ``solid``        -- a continuous GND guard stripe between the traces
3. ``fence_sparse`` -- a guard line stitched with widely spaced via dots
4. ``fence_dense``  -- a guard line stitched with tightly spaced via dots

Outputs are written under ``outputs/``:

- ``intensity_<name>.png`` -- thermography-style |Ez| map (peak over time)
- ``ez_<name>.gif``        -- time evolution movie
- ``compare.png``          -- 4-up panel for the article header
- ``victim_probe.png``     -- Ez on the victim trace over time, four lines
- ``coupling_summary.txt`` -- peak coupling in dB for each scenario
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fdtd import Fields, Grid, PEC, Simulation, make_absorbing_sigma
from src.geometry import (
    aggressor_probe_xy,
    default_layout,
    guard_mask,
    signal_traces_mask,
    victim_probe_xy,
)
from src.source import make_line_source

OUT_DIR = ROOT / "outputs"
OUT_DIR.mkdir(exist_ok=True)


SCENARIOS = [
    {"name": "bare", "label": "(1) no guard", "style": "none", "via_pitch": 0},
    {"name": "fence_sparse", "label": "(2) guard with sparse vias", "style": "fence", "via_pitch": 40},
    {"name": "fence_dense", "label": "(3) guard with dense vias", "style": "fence", "via_pitch": 12},
    {"name": "solid", "label": "(4) solid guard wall", "style": "solid", "via_pitch": 0},
]


def run_one(grid: Grid, scenario: dict, num_steps: int = 1600, snapshot_every: int = 18) -> dict:
    layout = default_layout(grid, separation_cells=32, trace_width=6, margin=25)
    pec = PEC(mask=guard_mask(grid, layout, scenario["style"], via_pitch=scenario["via_pitch"]))
    sigma = make_absorbing_sigma(grid, thickness=22, sigma_max=6.0)
    fields = Fields.zeros(grid)
    dt = grid.courant_dt()

    src = make_line_source(
        ix_start=layout.x_start,
        iy=layout.aggressor_y,
        centre_step=45,
        width_steps=14,
        amplitude=1.0,
        length=layout.trace_width,
    )

    sim = Simulation(
        grid=grid,
        fields=fields,
        pec=pec,
        sigma=sigma,
        dt=dt,
        source_fn=src,
        snapshot_every=snapshot_every,
    )

    victim_xy = victim_probe_xy(layout)
    aggressor_xy = aggressor_probe_xy(layout)

    victim_history: list[float] = []
    aggressor_history: list[float] = []
    for n in range(num_steps):
        sim.step(n)
        victim_history.append(float(fields.ez[victim_xy]))
        aggressor_history.append(float(fields.ez[aggressor_xy]))

    intensity = np.zeros_like(fields.ez)
    for frame in sim.snapshots:
        intensity = np.maximum(intensity, np.abs(frame))

    return {
        "scenario": scenario,
        "layout": layout,
        "guard_mask": pec.mask,
        "trace_mask": signal_traces_mask(grid, layout),
        "snapshots": sim.snapshots,
        "intensity": intensity,
        "victim_history": np.asarray(victim_history),
        "aggressor_history": np.asarray(aggressor_history),
        "dt": dt,
    }


def coupling_db(result: dict) -> float:
    a_peak = np.max(np.abs(result["aggressor_history"]))
    v_peak = np.max(np.abs(result["victim_history"]))
    if a_peak <= 0.0:
        return float("nan")
    return 20.0 * np.log10(max(v_peak, 1e-12) / a_peak)


def save_intensity_png(result: dict, path: Path) -> None:
    intensity_db = 20 * np.log10(result["intensity"].T + 1e-6)
    fig, ax = plt.subplots(figsize=(6, 3.4))
    im = ax.imshow(intensity_db, origin="lower", cmap="inferno", aspect="equal", vmin=-60, vmax=0)
    ax.contour(result["trace_mask"].T, levels=[0.5], colors="cyan", linewidths=0.5)
    if result["guard_mask"].any():
        ax.contour(result["guard_mask"].T, levels=[0.5], colors="white", linewidths=0.6)
    ax.set_title(result["scenario"]["label"])
    ax.set_xlabel("x [cells]")
    ax.set_ylabel("y [cells]")
    cbar = fig.colorbar(im, ax=ax, label="|Ez| [dB]")
    cbar.ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_compare_png(results: list[dict], path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.5))
    for ax, result in zip(axes.ravel(), results):
        intensity_db = 20 * np.log10(result["intensity"].T + 1e-6)
        im = ax.imshow(intensity_db, origin="lower", cmap="inferno", aspect="equal", vmin=-60, vmax=0)
        ax.contour(result["trace_mask"].T, levels=[0.5], colors="cyan", linewidths=0.4)
        if result["guard_mask"].any():
            ax.contour(result["guard_mask"].T, levels=[0.5], colors="white", linewidths=0.5)
        ax.set_title(result["scenario"]["label"])
        ax.set_xlabel("x [cells]")
        ax.set_ylabel("y [cells]")
    fig.colorbar(im, ax=axes.ravel().tolist(), label="|Ez| [dB]", shrink=0.85)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def save_gif(result: dict, path: Path) -> None:
    snapshots = result["snapshots"]
    vmin, vmax = -1.0, 1.0
    fig, ax = plt.subplots(figsize=(6, 3.4))
    frames: list[Image.Image] = []
    for k, ez in enumerate(snapshots):
        ax.clear()
        ax.imshow(ez.T, origin="lower", cmap="RdBu_r", aspect="equal", vmin=vmin, vmax=vmax)
        ax.contour(result["trace_mask"].T, levels=[0.5], colors="black", linewidths=0.4)
        if result["guard_mask"].any():
            ax.contour(result["guard_mask"].T, levels=[0.5], colors="black", linewidths=0.5)
        ax.set_title(f"{result['scenario']['label']} (frame {k + 1}/{len(snapshots)})")
        ax.set_axis_off()
        fig.tight_layout()
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        frames.append(Image.fromarray(buf).convert("RGB"))
    plt.close(fig)
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=80, loop=0)


def save_probe_plot(results: list[dict], path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4))
    dt_ps = results[0]["dt"] * 1e12
    for result in results:
        history = result["victim_history"]
        t_ps = np.arange(len(history)) * dt_ps
        ax.plot(t_ps, history, label=result["scenario"]["label"], linewidth=1.0)
    ax.set_xlabel("time [ps]")
    ax.set_ylabel("Ez on victim trace [a.u.]")
    ax.set_title("Crosstalk picked up at the victim probe")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> None:
    grid = Grid(nx=360, ny=180, dx=0.0001, dy=0.0001)
    print(f"Grid: {grid.nx} x {grid.ny}, dx = {grid.dx * 1e3:.3f} mm")
    print(f"dt   : {grid.courant_dt() * 1e12:.3f} ps")

    results = []
    summary_lines = ["scenario,victim_peak_db_vs_aggressor"]
    for scenario in SCENARIOS:
        print(f"\n-- running {scenario['name']} --")
        result = run_one(grid, scenario)
        results.append(result)

        png_path = OUT_DIR / f"intensity_{scenario['name']}.png"
        gif_path = OUT_DIR / f"ez_{scenario['name']}.gif"
        save_intensity_png(result, png_path)
        save_gif(result, gif_path)

        c_db = coupling_db(result)
        summary_lines.append(f"{scenario['name']},{c_db:.2f}")
        print(f"  wrote {png_path.name}, {gif_path.name}  (coupling {c_db:.2f} dB)")

    compare_path = OUT_DIR / "compare.png"
    save_compare_png(results, compare_path)
    print(f"\nwrote {compare_path.name}")

    probe_path = OUT_DIR / "victim_probe.png"
    save_probe_plot(results, probe_path)
    print(f"wrote {probe_path.name}")

    summary_path = OUT_DIR / "coupling_summary.txt"
    summary_path.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    print(f"wrote {summary_path.name}")


if __name__ == "__main__":
    main()
