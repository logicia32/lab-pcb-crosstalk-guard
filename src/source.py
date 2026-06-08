"""Excitation sources for the FDTD simulation."""

from __future__ import annotations

import math

import numpy as np


def gaussian_pulse(centre_step: int, width_steps: float, amplitude: float = 1.0):
    """Return a callable that adds a Gaussian pulse at a single grid cell."""

    def source(ez: np.ndarray, n: int, dt: float) -> None:
        t_norm = (n - centre_step) / width_steps
        ez[ix, iy] += amplitude * math.exp(-(t_norm**2))

    ix, iy = source.position = (0, 0)
    return source


def make_line_source(
    ix_start: int,
    iy: int,
    centre_step: int,
    width_steps: float,
    amplitude: float = 1.0,
    length: int = 8,
):
    """Excite a short vertical line of cells, mimicking a launched wave packet."""

    def source(ez: np.ndarray, n: int, dt: float) -> None:
        t_norm = (n - centre_step) / width_steps
        envelope = amplitude * math.exp(-(t_norm**2))
        ez[ix_start, iy - length // 2 : iy + length // 2 + 1] += envelope

    return source
