"""Sanity checks for the crosstalk + GND guard geometry.

We do not validate the underlying FDTD physics here -- that is covered by
``tests/test_fdtd.py`` in the previous corner-style experiment. The checks
below only confirm that the geometry builders behave the way the article and
README describe them, so that a regression does not silently change the
picture before someone reruns ``scripts/run_crosstalk.py``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fdtd import Grid
from src.geometry import (
    aggressor_probe_xy,
    default_layout,
    guard_mask,
    signal_traces_mask,
    victim_probe_xy,
)


def make_grid() -> Grid:
    return Grid(nx=300, ny=160, dx=0.0001, dy=0.0001)


def test_layout_places_guard_between_traces():
    grid = make_grid()
    layout = default_layout(grid, separation_cells=30, trace_width=6)
    assert layout.victim_y < layout.guard_y < layout.aggressor_y
    assert layout.aggressor_y - layout.guard_y == 30
    assert layout.guard_y - layout.victim_y == 30


def test_signal_mask_covers_two_distinct_rows():
    grid = make_grid()
    layout = default_layout(grid)
    mask = signal_traces_mask(grid, layout)
    assert mask.dtype == np.bool_
    rows_with_metal = {y for y in range(grid.ny) if mask[:, y].any()}
    assert layout.aggressor_y in rows_with_metal
    assert layout.victim_y in rows_with_metal
    assert layout.guard_y not in rows_with_metal


def test_guard_none_returns_empty_mask():
    grid = make_grid()
    layout = default_layout(grid)
    mask = guard_mask(grid, layout, style="none")
    assert not mask.any()


def test_guard_solid_is_continuous_between_x_endpoints():
    grid = make_grid()
    layout = default_layout(grid)
    mask = guard_mask(grid, layout, style="solid")
    assert mask[layout.x_start : layout.x_end + 1, layout.guard_y].all()


@pytest.mark.parametrize("pitch", [12, 40])
def test_guard_fence_has_disconnected_dots(pitch):
    grid = make_grid()
    layout = default_layout(grid)
    mask = guard_mask(grid, layout, style="fence", via_pitch=pitch, via_size=3)
    along = mask[layout.x_start : layout.x_end + 1, layout.guard_y]
    # there must be at least one cell with metal and at least one without
    assert along.any()
    assert not along.all(), "fence with finite pitch must leave gaps"


def test_sparse_fence_has_fewer_vias_than_dense_fence():
    grid = make_grid()
    layout = default_layout(grid)
    sparse = guard_mask(grid, layout, style="fence", via_pitch=40, via_size=3)
    dense = guard_mask(grid, layout, style="fence", via_pitch=12, via_size=3)
    assert sparse.sum() < dense.sum()


def test_unknown_guard_style_raises():
    grid = make_grid()
    layout = default_layout(grid)
    with pytest.raises(ValueError):
        guard_mask(grid, layout, style="totally-made-up")


def test_probe_points_lie_on_their_traces():
    grid = make_grid()
    layout = default_layout(grid)
    vx, vy = victim_probe_xy(layout)
    ax, ay = aggressor_probe_xy(layout)
    assert vy == layout.victim_y
    assert ay == layout.aggressor_y
    assert layout.x_start <= vx <= layout.x_end
    assert layout.x_start <= ax <= layout.x_end
