"""Estimate a halo mass function from the public GAMA DR4 FITS tables."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from numpy.typing import NDArray


REDSHIFT_MIN = 0.02
REDSHIFT_MAX = 0.25
MIN_MEMBERS = 5
AREA_DEG2 = 179.92
COSMOLOGY = FlatLambdaCDM(H0=67.37, Om0=0.3147)
MASS_EDGES = np.arange(127, 156, 2) / 10


@dataclass(frozen=True)
class CatalogueHMF:
    log_mass: NDArray
    counts: NDArray
    density: NDArray
    poisson_error: NDArray
    selected_groups: int

    def write_csv(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(
            path,
            np.column_stack((self.log_mass, self.counts, self.density, self.poisson_error)),
            fmt=["%.1f", "%d", "%.9e", "%.9e"],
            delimiter=",",
            header="log10_mass_msun,n_groups,phi_per_mpc3_per_dex,poisson_error_per_mpc3_per_dex",
            comments="",
        )


def derive_hmf(catalogue_dir: Path) -> CatalogueHMF:
    with fits.open(catalogue_dir / "G3CFoFGroupv10.fits") as hdus:
        group_table = hdus[1].data
        ra = group_table["IterCenRA"]
        equatorial = (
            ((129 <= ra) & (ra < 141))
            | ((174 <= ra) & (ra < 186))
            | ((211.5 <= ra) & (ra < 223.5))
        )
        redshift = group_table["Zfof"]
        mass = group_table["MassA"]
        selected = (
            equatorial
            & (redshift >= REDSHIFT_MIN)
            & (redshift < REDSHIFT_MAX)
            & (group_table["Nfof"] >= MIN_MEMBERS)
            & np.isfinite(mass)
            & (mass > 0)
        )
        group_ids = group_table["GroupID"][selected]
        group_redshift = redshift[selected].astype(float)
        # The catalogue uses A=10 and h^-1 solar masses.
        log_mass = np.log10(mass[selected].astype(float) * 1.39 / COSMOLOGY.h)

    if not len(group_ids) or len(np.unique(group_ids)) != len(group_ids):
        raise ValueError("Expected a nonempty sample with unique group IDs.")

    with fits.open(catalogue_dir / "G3CGalv10.fits") as hdus:
        member_table = hdus[1].data
        members = member_table[np.isin(member_table["GroupID"], group_ids)]
        magnitude = members["Rpetro"]
        if not np.all(np.isfinite(magnitude) & (magnitude > 0)):
            raise ValueError("A selected group has invalid member r-band magnitudes.")
        # Rank by ascending Petrosian magnitude within each group.
        order = np.lexsort((members["CATAID"], magnitude, members["GroupID"]))
        sorted_groups, first, counts = np.unique(
            members["GroupID"][order], return_index=True, return_counts=True,
        )
        if not np.array_equal(sorted_groups, np.sort(group_ids)) or np.any(counts < MIN_MEMBERS):
            raise ValueError("A selected group lacks the required catalogue members.")
        fifth_ids = members["CATAID"][order[first + MIN_MEMBERS - 1]]
        fifth_by_group = dict(zip(sorted_groups, fifth_ids, strict=True))

    with fits.open(catalogue_dir / "StellarMassesv19.fits") as hdus:
        stellar_table = hdus[1].data
        cataids = stellar_table["CATAID"]
        if len(np.unique(cataids)) != len(cataids):
            raise ValueError("StellarMassesv19 contains duplicate CATAIDs.")
        limits = dict(zip(cataids, stellar_table["zmax_19p8"], strict=True))
        fifth_limits = np.array(
            [limits.get(fifth_by_group[group], np.nan) for group in group_ids], dtype=float,
        )

    missing = ~np.isfinite(fifth_limits) | (fifth_limits <= 0)
    if np.any(missing):
        raise ValueError(f"{np.count_nonzero(missing)} groups lack a valid fifth-member redshift limit.")
    zmax = np.clip(fifth_limits, group_redshift, REDSHIFT_MAX)
    sky_fraction = AREA_DEG2 / (4 * np.pi * (180 / np.pi) ** 2)
    vmax = sky_fraction * (
        COSMOLOGY.comoving_volume(zmax).value - COSMOLOGY.comoving_volume(REDSHIFT_MIN).value
    )
    if np.any(vmax <= 0):
        raise ValueError("A selected group has zero accessible volume.")

    widths = np.diff(MASS_EDGES)
    counts = np.histogram(log_mass, bins=MASS_EDGES)[0]
    weighted_count = np.histogram(log_mass, bins=MASS_EDGES, weights=1 / vmax)[0]
    variance = np.histogram(log_mass, bins=MASS_EDGES, weights=1 / vmax**2)[0]
    return CatalogueHMF(
        log_mass=(MASS_EDGES[:-1] + MASS_EDGES[1:]) / 2,
        counts=counts,
        density=weighted_count / widths,
        poisson_error=np.sqrt(variance) / widths,
        selected_groups=len(group_ids),
    )
