"""Measure central-halo mass functions from COLIBRE SOAP catalogues."""

from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
from numpy.typing import NDArray

from .gama_catalogue import MASS_EDGES

PHYSICAL_CGS = "Conversion factor to physical CGS (including cosmological corrections)"


def soap_box_cmpc(catalogue: h5py.File) -> NDArray[np.float64]:
    header = catalogue["Header"].attrs
    unit_length_cm = catalogue["Units"].attrs["Unit length in cgs (U_L)"].item()
    parsec_cm = catalogue["PhysicalConstants/CGS"].attrs["parsec"].item()
    box_cmpc = header["BoxSize"] * (unit_length_cm / (1e6 * parsec_cm))
    if box_cmpc.shape != (3,) or not np.all(np.isfinite(box_cmpc) & (box_cmpc > 0)):
        raise ValueError(f"Invalid comoving box size in {catalogue.filename}")
    return box_cmpc


@dataclass(frozen=True)
class SimulationHMF:
    run: str
    redshift: float
    volume_cmpc3: float
    counts: NDArray[np.int64]

    @property
    def density(self) -> NDArray[np.float64]:
        return self.counts / (self.volume_cmpc3 * np.diff(MASS_EDGES))


def measure_hmf(path: Path) -> SimulationHMF:
    counts = np.zeros(len(MASS_EDGES) - 1, dtype=np.int64)
    with h5py.File(path, "r") as catalogue:
        header = catalogue["Header"].attrs
        constants = catalogue["PhysicalConstants/CGS"].attrs
        box_cmpc = soap_box_cmpc(catalogue)

        masses = catalogue["SO/200_crit/TotalMass"]
        centrals = catalogue["InputHalos/IsCentral"]
        if masses.shape != centrals.shape or masses.ndim != 1:
            raise ValueError(f"Masses and central flags have incompatible shapes in {path}")
        grams_per_unit = masses.attrs[PHYSICAL_CGS].item()
        solar_masses_per_unit = grams_per_unit / constants["solar_mass"].item()
        for start in range(0, len(masses), 1_000_000):
            rows = slice(start, start + 1_000_000)
            mass = masses[rows]
            valid = (centrals[rows] == 1) & np.isfinite(mass) & (mass > 0)
            log_mass = np.log10(mass[valid].astype(float) * solar_masses_per_unit)
            counts += np.histogram(log_mass, bins=MASS_EDGES)[0]

        return SimulationHMF(
            run=path.parent.parent.name,
            redshift=header["Redshift"].item(),
            volume_cmpc3=float(np.prod(box_cmpc)),
            counts=counts,
        )


def measure_variants(root: Path, snapshot: int) -> list[SimulationHMF]:
    paths = sorted(root.glob(f"*/SOAP-HBT/halo_properties_{snapshot:04d}.hdf5"))
    if not paths:
        raise FileNotFoundError(f"No SOAP halo catalogues for snapshot {snapshot:04d} under {root}")
    return [measure_hmf(path) for path in paths]
