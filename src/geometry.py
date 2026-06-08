"""Geometry for the crosstalk + GND guard experiment.

Two parallel signal traces (aggressor + victim) run horizontally across the
domain. Between them we can place:

- nothing (baseline crosstalk)
- a continuous guard trace (best case: a solid grounded wall)
- a guard trace stitched to ground through a sparse via fence
- a guard trace stitched through a dense via fence

The aim is to compare how much signal leaks from the aggressor to the victim
in each configuration.

In the top-down 2D FDTD picture, we approximate ``guard + via fence`` by an
array of PEC dots along the guard line. Dense spacing approximates a solid
ground wall; sparse spacing leaves visible gaps for energy to sneak through.
This is a deliberate simplification -- in real hardware the vias connect a
top-layer guard trace to a bottom-layer ground plane, which is a 3D effect we
cannot capture in a single 2D plane. The simplification still lets us see the
qualitative trend the article wants to discuss.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .fdtd import Grid


@dataclass
class TraceLayout:
    """Index positions of the three horizontal lines on the grid."""

    aggressor_y: int
    victim_y: int
    guard_y: int
    trace_width: int
    x_start: int
    x_end: int


def default_layout(
    grid: Grid,
    separation_cells: int = 30,
    trace_width: int = 6,
    margin: int = 25,
) -> TraceLayout:
    """A symmetric layout with the guard centred between aggressor and victim."""
    cy = grid.ny // 2
    return TraceLayout(
        aggressor_y=cy + separation_cells,
        victim_y=cy - separation_cells,
        guard_y=cy,
        trace_width=trace_width,
        x_start=margin + 5,
        x_end=grid.nx - margin - 5,
    )


def signal_traces_mask(grid: Grid, layout: TraceLayout) -> np.ndarray:
    """Mask covering both signal traces. Currently unused by the solver but
    handy for visualisation overlays."""
    mask = np.zeros(grid.shape, dtype=bool)
    half = max(1, layout.trace_width // 2)
    for y in (layout.aggressor_y, layout.victim_y):
        mask[layout.x_start : layout.x_end + 1, y - half : y + half + 1] = True
    return mask


def guard_mask(
    grid: Grid,
    layout: TraceLayout,
    style: str,
    via_pitch: int = 0,
    via_size: int = 3,
) -> np.ndarray:
    """Return a boolean PEC mask along the guard line.

    Parameters
    ----------
    style:
        ``"none"`` -- no guard at all.
        ``"solid"`` -- a continuous PEC stripe between the traces.
        ``"fence"`` -- discrete PEC dots at ``via_pitch`` cells apart.
    via_pitch:
        Spacing between via dots when ``style == "fence"``.
    via_size:
        Side length (cells) of each square via dot.
    """
    mask = np.zeros(grid.shape, dtype=bool)
    if style == "none":
        return mask

    half = max(1, layout.trace_width // 2)
    y = layout.guard_y

    if style == "solid":
        mask[layout.x_start : layout.x_end + 1, y - half : y + half + 1] = True
        return mask

    if style == "fence":
        if via_pitch <= 0:
            raise ValueError("fence style requires via_pitch > 0")
        h = max(1, via_size // 2)
        for x in range(layout.x_start, layout.x_end + 1, via_pitch):
            x0 = max(0, x - h)
            x1 = min(grid.nx, x + h + 1)
            y0 = max(0, y - h)
            y1 = min(grid.ny, y + h + 1)
            mask[x0:x1, y0:y1] = True
        return mask

    raise ValueError(f"unknown guard style: {style}")


def victim_probe_xy(layout: TraceLayout) -> tuple[int, int]:
    """A representative ``(x, y)`` point on the victim trace for time-history
    probing. We sample near the middle of the trace so that early reflections
    from the source end have time to settle."""
    x_mid = (layout.x_start + layout.x_end) // 2
    return x_mid, layout.victim_y


def aggressor_probe_xy(layout: TraceLayout) -> tuple[int, int]:
    """A probe point on the aggressor trace, same x as the victim probe."""
    x_mid = (layout.x_start + layout.x_end) // 2
    return x_mid, layout.aggressor_y
