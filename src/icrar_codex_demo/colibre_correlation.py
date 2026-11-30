"""Measure and plot the real-space galaxy autocorrelation in periodic SOAP boxes."""

import argparse
import csv
import os
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

from .colibre import PHYSICAL_CGS, soap_box_cmpc

DEFAULT_STELLAR_MASS = 1e9
MIN_RADIUS_CMPC = 12.5 / 256
BINS_PER_OCTAVE = 4


@dataclass(frozen=True)
class Correlation:
    run: Path
    redshift: float
    box_cmpc: NDArray[np.float64]
    galaxies: int
    edges: NDArray[np.float64]
    dd: NDArray[np.int64]
    rr: NDArray[np.float64]

    @property
    def radius(self) -> NDArray[np.float64]:
        return np.sqrt(self.edges[:-1] * self.edges[1:])

    @property
    def xi(self) -> NDArray[np.float64]:
        return self.dd / self.rr - 1


def load_galaxies(
    path: Path, stellar_mass_min: float
) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
    with h5py.File(path, "r") as catalogue:
        header = catalogue["Header"].attrs
        constants = catalogue["PhysicalConstants/CGS"].attrs
        box_cmpc = soap_box_cmpc(catalogue)

        masses = catalogue["ExclusiveSphere/50kpc/StellarMass"]
        centres = catalogue["InputHalos/HaloCentre"]
        if masses.ndim != 1 or centres.shape != (len(masses), 3):
            raise ValueError(f"Incompatible SOAP mass and position arrays in {path}")
        solar_mass_per_unit = masses.attrs[PHYSICAL_CGS].item() / constants["solar_mass"].item()
        scale_factor = header["Scale-factor"].item()
        cmpc_per_unit = centres.attrs[PHYSICAL_CGS].item() / (
            scale_factor * 1e6 * constants["parsec"].item()
        )

        selected = []
        for start in range(0, len(masses), 1_000_000):
            rows = slice(start, start + 1_000_000)
            mass = masses[rows].astype(np.float64) * solar_mass_per_unit
            keep = np.isfinite(mass) & (mass >= stellar_mass_min)
            if keep.any():
                selected.append(centres[rows][keep])
        positions = np.concatenate(selected, dtype=np.float64) if selected else np.empty((0, 3))
        positions *= cmpc_per_unit
        if not np.isfinite(positions).all():
            raise ValueError(f"Nonfinite coordinates for selected galaxies in {path}")
        return np.mod(positions, box_cmpc), box_cmpc, header["Redshift"].item()


def periodic_pairs(
    positions: NDArray[np.float64],
    box_cmpc: NDArray[np.float64],
    edges: NDArray[np.float64],
) -> tuple[NDArray[np.int64], NDArray[np.float64]]:
    """Count unique pairs in (lower, upper] shells and compute periodic RR."""
    n = len(positions)
    if n < 2:
        raise ValueError("At least two galaxies are required to measure an autocorrelation")
    if edges[-1] > box_cmpc.min() / 2:
        raise ValueError("The spherical random-pair normalization requires r <= half the box")

    tree = cKDTree(positions, boxsize=box_cmpc)
    # The first bin contains the self-pairs and all distances <= the lower limit.
    dd = tree.count_neighbors(tree, edges, cumulative=False)[1:] // 2
    shell_volume = (4 * np.pi / 3) * np.diff(edges**3)
    rr = (n * (n - 1) // 2) * shell_volume / np.prod(box_cmpc)
    return dd, rr


def measure_correlation(path: Path, run: Path, stellar_mass_min: float) -> Correlation:
    positions, box_cmpc, redshift = load_galaxies(path, stellar_mass_min)
    limit = box_cmpc.min() / 2
    if limit <= MIN_RADIUS_CMPC:
        raise ValueError(f"Box too small for the minimum separation in {path}")
    steps = int(np.ceil(BINS_PER_OCTAVE * np.log2(limit / MIN_RADIUS_CMPC) - 1e-8))
    edges = MIN_RADIUS_CMPC * np.exp2(np.arange(steps + 1) / BINS_PER_OCTAVE)
    edges[-1] = limit
    print(f"{run}: {len(positions):,} galaxies, counting pairs to {limit:g} cMpc", flush=True)
    dd, rr = periodic_pairs(positions, box_cmpc, edges)
    return Correlation(run, redshift, box_cmpc, len(positions), edges, dd, rr)


def write_csv(
    path: Path, results: list[Correlation], snapshot: int, stellar_mass_min: float
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow([
            "run", "snapshot", "redshift", "stellar_mass_min_msun", "galaxy_count",
            "box_x_cmpc", "box_y_cmpc", "box_z_cmpc", "r_lower_cmpc", "r_upper_cmpc",
            "r_cmpc", "dd", "rr", "xi",
        ])
        for result in results:
            metadata = [
                result.run.as_posix(), snapshot, result.redshift, stellar_mass_min,
                result.galaxies, *result.box_cmpc,
            ]
            bins = zip(result.edges[:-1], result.edges[1:], result.radius,
                       result.dd, result.rr, result.xi, strict=True)
            writer.writerows([*metadata, *row] for row in bins)


def plot_correlation(path: Path, results: list[Correlation], stellar_mass_min: float) -> None:
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.4, 5.7), layout="constrained")
    colors = plt.get_cmap("tab10").colors
    box_colors = {
        box: colors[i % len(colors)] for i, box in enumerate(dict.fromkeys(
            result.run.parent.name for result in results
        ))
    }
    for result in results:
        run_name = result.run.name
        model = run_name.split("_AGN", 1)[0].title()
        ax.plot(
            result.radius, result.xi, color=box_colors[result.run.parent.name],
            linestyle="--" if model == "Hybrid" else "-", linewidth=1.5,
            marker="o" if model == "Hybrid" else "s", markersize=3,
            label=f"{result.run.parent.name} {model}  ({result.galaxies:,})",
        )
    redshifts = [result.redshift for result in results]
    redshift_label = f"z = {round(redshifts[0], 3):g}" if np.allclose(redshifts, redshifts[0]) else (
        f"{min(redshifts):.3f} ≤ z ≤ {max(redshifts):.3f}"
    )
    ax.axhline(0, color="0.5", linewidth=0.8)
    ax.set(
        xscale="log",
        xlabel=r"Comoving separation $r$ [cMpc]", ylabel=r"$\xi(r)$",
    )
    ax.set_yscale("symlog", linthresh=0.1)
    xi_min = min(result.xi.min() for result in results)
    xi_max = max(result.xi.max() for result in results)
    ax.set_ylim(min(-0.1, 1.5 * xi_min), max(0.1, 1.5 * xi_max))
    ax.set_title(
        "COLIBRE galaxy autocorrelation\n"
        fr"${redshift_label}$,  $M_{{\star,\,50\,\mathrm{{pkpc}}}}"
        fr" \geq 10^{{{np.log10(stellar_mass_min):g}}}\,M_\odot$",
        loc="left",
    )
    ax.grid(which="major", color="0.9", linewidth=0.7)
    ax.legend(title="Run (galaxy count)", frameon=True, loc="upper right", fontsize=9)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    scratch = os.environ.get("MYSCRATCH")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-root", type=Path, required=not scratch,
                        default=Path(scratch) / "colibre/Runs" if scratch else None)
    parser.add_argument("--snapshot", type=int, default=127)
    parser.add_argument("--stellar-mass-min", type=float, default=DEFAULT_STELLAR_MASS,
                        help="Minimum stellar mass in solar masses (default: 1e9)")
    parser.add_argument("--csv", type=Path, default=Path("data/colibre_correlation.csv"))
    parser.add_argument("--output", type=Path, default=Path("figures/colibre_correlation.png"))
    args = parser.parse_args()
    if not np.isfinite(args.stellar_mass_min) or args.stellar_mass_min <= 0:
        parser.error("--stellar-mass-min must be finite and positive")

    pattern = f"*/*/SOAP-HBT/halo_properties_{args.snapshot:04d}.hdf5"
    catalogues = sorted(args.runs_root.glob(pattern))
    if not catalogues:
        parser.error(f"No SOAP catalogues matching {pattern} under {args.runs_root}")
    results = [
        measure_correlation(path, path.parent.parent.relative_to(args.runs_root), args.stellar_mass_min)
        for path in catalogues
    ]
    write_csv(args.csv, results, args.snapshot, args.stellar_mass_min)
    plot_correlation(args.output, results, args.stellar_mass_min)
    print(f"Wrote {args.csv} and {args.output}", flush=True)


if __name__ == "__main__":
    main()
