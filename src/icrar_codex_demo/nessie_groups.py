"""Build a snapshot-based GAMA mock and measure its NESSIE group masses."""

import argparse
import json
from itertools import product
from pathlib import Path

import h5py
import numpy as np
from astropy import units as u
from astropy.constants import G, c
from astropy.cosmology import FlatLambdaCDM
from nessie.catalog import RedshiftCatalog
from nessie.cosmology import FlatCosmology

from .gama_catalogue import COSMOLOGY, MASS_EDGES


FIELDS = ((129, 141, -2, 3), (174, 186, -3, 2), (211.5, 223.5, -2, 3))
Z_MIN, Z_MAX = 0.02, 0.25
MOCK_Z_MIN, MOCK_Z_MAX = 0.015, 0.27
MAG_LIMIT = 19.8
ERR_KM_S = 50.0
MASS_A = 13.9
G_MPC = G.to_value(u.Mpc * (u.km / u.s) ** 2 / u.Msun)
C_KM_S = c.to_value(u.km / u.s)
GAMA_RADII = FlatLambdaCDM(H0=COSMOLOGY.H0, Om0=0.25)
GAMA_AREA_SR = sum(
    np.deg2rad(right - left) * (np.sin(np.deg2rad(top)) - np.sin(np.deg2rad(bottom)))
    for left, right, bottom, top in FIELDS
)
GROUP_DTYPE = [
    ("group_id", "i8"), ("field", "i2"), ("n_members", "i4"), ("central_mock_index", "i8"),
    ("ra_deg", "f8"), ("dec_deg", "f8"), ("redshift", "f8"), ("r50_cmpc", "f8"),
    ("sigma_raw_km_s", "f8"), ("sigma_km_s", "f8"), ("dynamical_mass_msun", "f8"),
    ("fifth_member_zmax", "f8"), ("vmax_cmpc3", "f8"),
]


def read_galaxies(path: Path, faint_limit: float) -> tuple:
    positions, velocities, magnitudes, rows = [], [], [], []
    with h5py.File(path) as soap:
        header = soap["Header"].attrs
        if abs(header["Redshift"].item()) > 1e-6:
            raise ValueError("The snapshot mock currently expects a z=0 SOAP catalogue.")
        constants = soap["PhysicalConstants/CGS"].attrs
        mpc_cm = 1e6 * constants["parsec"].item()
        box = header["BoxSize"] * soap["Units"].attrs["Unit length in cgs (U_L)"].item() / mpc_cm
        centre = soap["InputHalos/HaloCentre"]
        aperture = soap["ExclusiveSphere/30kpc"]
        velocity = aperture["StellarCentreOfMassVelocity"]
        light = aperture["StellarLuminosity"]
        centre_scale = centre.attrs["Conversion factor to CGS (not including cosmological corrections)"].item() / mpc_cm
        velocity_scale = velocity.attrs["Conversion factor to physical CGS (including cosmological corrections)"].item() / 1e5
        for start in range(0, len(light), 1_000_000):
            chunk = slice(start, start + 1_000_000)
            # SWIFT stores ugrizYJHK in rest-frame absolute AB maggies.
            r_light = light[chunk, 2]
            chosen = np.isfinite(r_light) & (r_light >= 10 ** (-0.4 * faint_limit))
            positions.append(centre[chunk][chosen] * centre_scale)
            velocities.append(velocity[chunk][chosen] * velocity_scale)
            magnitudes.append(-2.5 * np.log10(r_light[chosen].astype(float)))
            rows.append(start + np.flatnonzero(chosen))
    return box, *(np.concatenate(parts) for parts in (positions, velocities, magnitudes, rows))


def sky_vectors(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))


def k_plus_e(z: np.ndarray) -> np.ndarray:
    return np.polynomial.polynomial.polyval(
        z - 0.2, (0.2085, 1.0226, 0.5237, 3.5902, 2.3843),
    ) + 1.75 * z


def build_mock(path: Path, rng: np.random.Generator) -> tuple:
    z_grid = np.linspace(0.001, 0.32, 5001)
    distance_grid = COSMOLOGY.comoving_distance(z_grid).value
    apparent_offset = COSMOLOGY.distmod(z_grid).value + k_plus_e(z_grid)
    # Include a redshift-space buffer at both ends of the final HMF shell.
    r_min, r_max = np.interp([0.005, 0.29], z_grid, distance_grid)
    box, positions, velocities, magnitudes, rows = read_galaxies(
        path, MAG_LIMIT - np.interp(0.005, z_grid, apparent_offset),
    )
    observer = np.array([0.371, 0.237, 0.617]) * box
    positions -= observer
    axes = sky_vectors(
        np.array([(a + b) / 2 for a, b, _, _ in FIELDS]),
        np.array([(a + b) / 2 for _, _, a, b in FIELDS]),
    )
    half_diagonal = np.linalg.norm(box) / 2
    limits = np.ceil(r_max / box).astype(int) + 1
    columns = {key: [] for key in ("field", "soap_row", "tile", "ra_deg", "dec_deg", "z_cos", "redshift", "abs_r", "app_r")}
    for tile in product(*(range(-limit, limit + 1) for limit in limits)):
        shift = box * tile
        cube_centre = shift + box / 2 - observer
        centre_dist = np.linalg.norm(cube_centre)
        if centre_dist - half_diagonal > r_max:
            continue
        # Reject boxes outside bounding cones around the three rectangular fields.
        axial = axes @ cube_centre
        transverse = np.linalg.norm(cube_centre - axial[:, None] * axes, axis=1)
        if not np.any((axial + half_diagonal > 0) & (
            transverse <= half_diagonal + (axial + half_diagonal) * np.tan(np.deg2rad(7))
        )):
            continue
        xyz = positions + shift
        distance = np.linalg.norm(xyz, axis=1)
        shell_rows = np.flatnonzero((distance >= r_min) & (distance <= r_max))
        z_cos = np.interp(distance[shell_rows], distance_grid, z_grid)
        app_r = magnitudes[shell_rows] + np.interp(z_cos, z_grid, apparent_offset)
        visible = app_r <= MAG_LIMIT
        candidates, z_cos, app_r = shell_rows[visible], z_cos[visible], app_r[visible]
        direction = xyz[candidates] / distance[candidates, None]
        ra = np.mod(np.rad2deg(np.arctan2(direction[:, 1], direction[:, 0])), 360)
        dec = np.rad2deg(np.arcsin(direction[:, 2]))
        los = np.einsum("ij,ij->i", direction, velocities[candidates])
        observed = z_cos + (1 + z_cos) * (los + rng.normal(0, ERR_KM_S, len(los))) / C_KM_S
        for field, (left, right, bottom, top) in enumerate(FIELDS):
            keep = (
                (left <= ra) & (ra < right) & (bottom <= dec) & (dec < top)
                & (MOCK_Z_MIN <= observed) & (observed < MOCK_Z_MAX)
            )
            if not np.any(keep):
                continue
            n = np.count_nonzero(keep)
            values = (
                np.full(n, field, dtype=np.int16), rows[candidates[keep]],
                np.tile(np.array(tile, dtype=np.int16), (n, 1)), ra[keep], dec[keep],
                z_cos[keep], observed[keep], magnitudes[candidates[keep]], app_r[keep],
            )
            for column, value in zip(columns.values(), values, strict=True):
                column.append(value)
    mock = {key: np.concatenate(values) for key, values in columns.items()}
    # Expected rather than clustered n(z), in units of (h^-1 cMpc)^-3.
    sorted_mags = np.sort(magnitudes)
    density = np.searchsorted(sorted_mags, MAG_LIMIT - apparent_offset, side="right")
    density = density / (np.prod(box) * COSMOLOGY.h**3)
    return mock, z_grid, apparent_offset, density, box


def measure_group(directions: np.ndarray, redshift: np.ndarray, app_r: np.ndarray, radius_distance: float) -> tuple:
    flux = 10 ** (-0.4 * (app_r - np.min(app_r)))
    remaining = np.arange(len(redshift))
    while len(remaining) > 2:
        centre = np.sum(flux[remaining, None] * directions[remaining], axis=0)
        remaining = np.delete(remaining, np.argmin(directions[remaining] @ centre))
    central = remaining[np.argmax(flux[remaining])]
    angular_radius = 2 * np.arcsin(np.clip(np.linalg.norm(directions - directions[central], axis=1) / 2, 0, 1))
    r50 = np.median(angular_radius) * radius_distance

    n = len(redshift)
    i = np.arange(1, n)
    gaps = np.diff(np.sort(redshift)) * C_KM_S / (1 + np.median(redshift))
    raw = np.sqrt(np.pi) * np.dot(i * (n - i), gaps) / (n * (n - 1)) * np.sqrt(n / (n - 1))
    sigma = np.sqrt(max(raw**2 - ERR_KM_S**2, 0))
    return central, r50, raw, sigma, MASS_A * sigma**2 * r50 / G_MPC


def run(path: Path, output: Path) -> None:
    mock, z_grid, apparent_offset, density, box = build_mock(path, np.random.default_rng(1149))
    print(f"{path}: {len(mock['redshift'])} mock galaxies", flush=True)
    group_ids = np.full(len(mock["redshift"]), -1, dtype=np.int64)
    next_group = 0
    for field in range(len(FIELDS)):
        indices = np.flatnonzero(mock["field"] == field)
        catalogue = RedshiftCatalog(
            mock["ra_deg"][indices], mock["dec_deg"][indices], mock["redshift"][indices],
            lambda z: np.interp(z, z_grid, density),
            FlatCosmology(h=COSMOLOGY.h, omega_matter=COSMOLOGY.Om0),
        )
        catalogue.set_completeness()
        catalogue.run_fof(b0=0.06, r0=18.0)
        linked = catalogue.group_ids >= 0
        unique, inverse = np.unique(catalogue.group_ids[linked], return_inverse=True)
        group_ids[indices[linked]] = next_group + inverse
        next_group += len(unique)

    members = np.flatnonzero(group_ids >= 0)
    members = members[np.argsort(group_ids[members], kind="stable")]
    _, offsets = np.unique(group_ids[members], return_index=True)
    directions = sky_vectors(mock["ra_deg"], mock["dec_deg"])
    distance_curve = GAMA_RADII.comoving_distance(z_grid).value
    volume_curve = COSMOLOGY.comoving_distance(z_grid).value**3 * GAMA_AREA_SR / 3
    lower_volume = np.interp(Z_MIN, z_grid, volume_curve)
    groups = np.empty(next_group, dtype=GROUP_DTYPE)
    for group_id, indices in enumerate(np.split(members, offsets[1:])):
        redshift = mock["redshift"][indices]
        app_r = mock["app_r"][indices]
        z_group = np.median(redshift)
        central, r50, raw, sigma, mass = measure_group(
            directions[indices], redshift, app_r, np.interp(z_group, z_grid, distance_curve),
        )
        central = indices[central]
        z_limit, vmax = np.nan, np.nan
        if len(indices) >= 5:
            fifth = indices[np.argpartition(app_r, 4)[4]]
            z_limit = np.interp(MAG_LIMIT - mock["abs_r"][fifth], apparent_offset, z_grid)
            if Z_MIN <= z_group < Z_MAX:
                z_limit_used = np.clip(z_limit, z_group, Z_MAX)
                vmax = np.interp(z_limit_used, z_grid, volume_curve) - lower_volume
        groups[group_id] = (
            group_id, mock["field"][central], len(indices), central,
            mock["ra_deg"][central], mock["dec_deg"][central], z_group,
            r50, raw, sigma, mass, z_limit, vmax,
        )
    included = (groups["dynamical_mass_msun"] > 0) & (groups["vmax_cmpc3"] > 0)
    log_mass = np.log10(groups["dynamical_mass_msun"][included])
    weights = 1 / groups["vmax_cmpc3"][included]
    counts = np.histogram(log_mass, MASS_EDGES)[0]
    phi = np.histogram(log_mass, MASS_EDGES, weights=weights)[0] / np.diff(MASS_EDGES)
    error = np.sqrt(np.histogram(log_mass, MASS_EDGES, weights=weights**2)[0]) / np.diff(MASS_EDGES)
    output.mkdir(parents=True, exist_ok=True)
    target = output / "groups.hdf5"
    temporary = output / "groups.partial.hdf5"
    with h5py.File(temporary, "w") as handle:
        handle.attrs.update(
            soap_path=str(path), box_size_cmpc=box, b0=0.06, r0=18.0, magnitude_limit=MAG_LIMIT,
            mass_a=MASS_A, sigma_error_km_s=ERR_KM_S, h=COSMOLOGY.h, omega_m=COSMOLOGY.Om0,
            sky_area_deg2=GAMA_AREA_SR * (180 / np.pi)**2,
            snapshot_mock="Periodic tiling of a single z=0 snapshot with dust-free synthetic r-band photometry",
        )
        handle.create_dataset("groups", data=groups, compression="gzip")
        galaxies = handle.create_group("galaxies")
        for key, value in mock.items():
            galaxies.create_dataset(key, data=value, compression="gzip")
        galaxies.create_dataset("group_id", data=group_ids, compression="gzip")
    temporary.replace(target)
    np.savetxt(
        output / "hmf.csv",
        np.column_stack(((MASS_EDGES[:-1] + MASS_EDGES[1:]) / 2, counts, phi, error)),
        delimiter=",", fmt=("%.1f", "%d", "%.9e", "%.9e"), comments="",
        header="log10_mass_msun,n_groups,phi_per_cmpc3_per_dex,weighted_poisson_error_per_cmpc3_per_dex",
    )
    summary = {
        "mock_galaxies": len(group_ids), "linked_groups": len(groups),
        "positive_mass_groups": int(np.count_nonzero(groups["dynamical_mass_msun"] > 0)),
        "hmf_eligible_groups": int(included.sum()), "hmf_plotted_groups": int(counts.sum()),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("soap", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.soap, args.output)


if __name__ == "__main__":
    main()
