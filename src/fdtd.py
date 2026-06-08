"""2D FDTD (Finite-Difference Time-Domain) solver for TM-z mode.

The solver discretises Maxwell's equations on a Yee grid, with one electric
field component (Ez) and two magnetic field components (Hx, Hy) living on
half-shifted cells. A simple loss-based absorbing layer surrounds the domain
so that outgoing waves do not reflect back into the region we care about.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

C0 = 2.99792458e8  # speed of light in vacuum [m/s]
EPS0 = 8.8541878128e-12  # vacuum permittivity [F/m]
MU0 = 1.25663706212e-6  # vacuum permeability [H/m]


@dataclass
class Grid:
    """Yee grid geometry shared by all components."""

    nx: int
    ny: int
    dx: float
    dy: float

    @property
    def shape(self) -> tuple[int, int]:
        return self.nx, self.ny

    def courant_dt(self, safety: float = 0.99) -> float:
        """Largest stable time step (Courant-Friedrichs-Lewy condition)."""
        return safety / (C0 * np.sqrt(1.0 / self.dx**2 + 1.0 / self.dy**2))


@dataclass
class Fields:
    """The three field components on a Yee grid for TM-z mode."""

    ez: np.ndarray
    hx: np.ndarray
    hy: np.ndarray

    @classmethod
    def zeros(cls, grid: Grid) -> "Fields":
        return cls(
            ez=np.zeros((grid.nx, grid.ny), dtype=np.float64),
            hx=np.zeros((grid.nx, grid.ny - 1), dtype=np.float64),
            hy=np.zeros((grid.nx - 1, grid.ny), dtype=np.float64),
        )


@dataclass
class PEC:
    """Perfect Electric Conductor mask. Ez is forced to zero where mask is True."""

    mask: np.ndarray

    def apply(self, ez: np.ndarray) -> None:
        ez[self.mask] = 0.0


def make_absorbing_sigma(grid: Grid, thickness: int = 20, sigma_max: float = 4.0) -> np.ndarray:
    """Return a conductivity profile that ramps up smoothly near the borders.

    The profile is zero in the inner region and grows polynomially toward the
    edges, which is a poor man's PML: cheap, easy to follow, good enough for
    the qualitative comparisons in this lab.
    """

    sigma = np.zeros((grid.nx, grid.ny), dtype=np.float64)
    if thickness <= 0:
        return sigma
    ramp = ((thickness - np.arange(thickness)) / thickness) ** 3 * sigma_max

    for k, value in enumerate(ramp):
        sigma[k, :] = max(sigma[k, :].max(), value)
        sigma[-1 - k, :] = max(sigma[-1 - k, :].max(), value)
        sigma[:, k] = np.maximum(sigma[:, k], value)
        sigma[:, -1 - k] = np.maximum(sigma[:, -1 - k], value)
    return sigma


@dataclass
class Simulation:
    """Runs the time-stepping loop for one experiment."""

    grid: Grid
    fields: Fields
    pec: PEC
    sigma: np.ndarray
    dt: float
    source_fn: callable
    snapshots: list[np.ndarray] = field(default_factory=list)
    snapshot_every: int = 0

    def step(self, n: int) -> None:
        """Advance one full Yee step at time index n."""
        ez = self.fields.ez
        hx = self.fields.hx
        hy = self.fields.hy
        dx, dy = self.grid.dx, self.grid.dy

        hx -= (self.dt / (MU0 * dy)) * (ez[:, 1:] - ez[:, :-1])
        hy += (self.dt / (MU0 * dx)) * (ez[1:, :] - ez[:-1, :])

        loss = self.sigma * self.dt / (2.0 * EPS0)
        denom = 1.0 + loss
        damping = (1.0 - loss) / denom

        curl = np.zeros_like(ez)
        curl[1:-1, 1:-1] = (hy[1:, 1:-1] - hy[:-1, 1:-1]) / dx - (
            hx[1:-1, 1:] - hx[1:-1, :-1]
        ) / dy
        ez[:] = damping * ez + (self.dt / (EPS0 * denom)) * curl

        self.source_fn(ez, n, self.dt)
        self.pec.apply(ez)

        if self.snapshot_every and (n % self.snapshot_every == 0):
            self.snapshots.append(ez.copy())

    def run(self, num_steps: int) -> None:
        for n in range(num_steps):
            self.step(n)
