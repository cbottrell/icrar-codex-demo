"""Plot the GAMA DR4 halo mass function with optional COLIBRE comparisons."""

import argparse
import csv
from itertools import cycle
from pathlib import Path
from typing import TYPE_CHECKING

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import LogLocator, MultipleLocator

if TYPE_CHECKING:
    from .colibre import SimulationHMF
    from .gama_catalogue import CatalogueHMF


DEFAULT_TABLE = Path("data/gama_dr4_hmf.csv")


def plot_hmf(
    output: Path,
    table: Path = DEFAULT_TABLE,
    catalogue: "CatalogueHMF | None" = None,
    simulations: "tuple[SimulationHMF, ...]" = (),
    nessie_tables: tuple[Path, ...] = (),
) -> None:
    with table.open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source))

    log_mass = [float(row["log10_mass_msun"]) for row in rows]
    density = [10 ** float(row["log10_phi_corrected"]) for row in rows]
    error = [
        value * float(row["fractional_error_combined"])
        for row, value in zip(rows, density, strict=True)
    ]

    figure = Figure(figsize=(7.8, 5.2))
    FigureCanvasAgg(figure)
    figure.subplots_adjust(left=0.16, right=0.96, top=0.78, bottom=0.21)
    compare_colibre = bool(simulations or nessie_tables)
    title = "Halo mass function" if compare_colibre else "GAMA DR4 halo mass function"
    figure.text(0.16, 0.92, title, fontsize=19, weight="bold")
    subtitle = r"G09, G12 and G15  |  $z < 0.25$  |  At least five galaxies per group"
    if compare_colibre:
        subtitle = r"GAMA DR4 ($z < 0.25$, groups with $N\geq5$) and COLIBRE L100 m6"
    figure.text(
        0.16, 0.855, subtitle, fontsize=11, color="#3d4956",
    )

    axes = figure.subplots()
    if compare_colibre:
        from .gama_catalogue import MASS_EDGES

        styles = cycle((("#634897", "-"), ("#3b8051", "--")))
        for simulation in simulations:
            color, linestyle = next(styles)
            variant = simulation.run.removesuffix("_m6").replace("_", " ").title().replace("Agn", "AGN")
            values = simulation.density
            values[simulation.counts == 0] = float("nan")
            axes.stairs(
                values, MASS_EDGES, baseline=None, color=color, linestyle=linestyle,
                linewidth=2, zorder=2,
                label=rf"{variant}, $M_{{200\mathrm{{c}}}}$, $z={simulation.redshift:.2f}$",
            )
        for path in nessie_tables:
            with path.open(encoding="utf-8", newline="") as source:
                mock_rows = list(csv.DictReader(source))
            values = [
                float(row["phi_per_cmpc3_per_dex"]) if int(row["n_groups"]) else float("nan")
                for row in mock_rows
            ]
            color, linestyle = next(styles)
            variant = path.parent.name.split("_", 1)[0].title()
            axes.stairs(
                values, MASS_EDGES, baseline=None, color=color, linestyle=linestyle,
                linewidth=2, zorder=2, label=f"{variant} AGN, NESSIE dynamical",
            )
    axes.errorbar(
        log_mass, density, yerr=error, fmt="o", color="#006981",
        markersize=5, capsize=3, elinewidth=1.1, zorder=3,
        label="GAMA published, Eddington-corrected" if compare_colibre else "Published, Eddington-corrected",
    )
    if catalogue is not None:
        populated = catalogue.counts > 0
        axes.errorbar(
            catalogue.log_mass[populated], catalogue.density[populated],
            yerr=catalogue.poisson_error[populated], fmt="D",
            color="#a64012", markerfacecolor="white", markersize=5,
            capsize=3, elinewidth=1.1, zorder=4,
            label=r"GAMA catalogues, raw $1/V_{\max}$" if compare_colibre else r"From DR4 catalogues, raw $1/V_{\max}$",
        )
    if catalogue is not None or compare_colibre:
        axes.legend(loc="lower left" if compare_colibre else "upper right", frameon=False, fontsize=10)
    axes.set(
        xlabel=r"$\log_{10}(M_{\mathrm{halo}}/M_\odot)$",
        ylabel=r"$\mathrm{d}n/\mathrm{d}\log_{10}M_{\mathrm{halo}}$ [Mpc$^{-3}$ dex$^{-1}$]",
        yscale="log",
        xlim=(12.65, 15.55),
        ylim=(1e-8, 2e-3),
    )
    axes.xaxis.set_major_locator(MultipleLocator(0.5))
    axes.yaxis.set_major_locator(LogLocator(base=10))
    axes.grid(axis="y", which="major", color="#dbe3ea")
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)

    if catalogue is None:
        uncertainty_note = "Eddington-corrected measurements with combined Poisson and Monte Carlo errors."
    else:
        uncertainty_note = "Error bars: weighted Poisson (catalogues), Poisson + Monte Carlo (published)."
    figure.text(0.16, 0.075, uncertainty_note, fontsize=9, color="#3d4956")
    source_note = "Driver et al. (2022), Table 1  |  doi:10.1093/mnras/stac581"
    if catalogue is not None:
        source_note = r"Catalogue cut $z\geq0.02$  |  Published points: Driver et al. (2022), Table 1"
    if simulations:
        source_note = "COLIBRE shows populated bins. Published GAMA points: Driver et al. (2022), Table 1."
    if nessie_tables:
        source_note = r"COLIBRE mock surveys tile the $z=0$ snapshot. Published GAMA points: Driver et al. (2022)."
    figure.text(
        0.16, 0.037, source_note,
        fontsize=9, color="#3d4956",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=200)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=DEFAULT_TABLE,
        help=f"Input CSV (default: {DEFAULT_TABLE})",
    )
    parser.add_argument(
        "--output", type=Path, default=Path("figures/gama_dr4_hmf.png"),
        help="Output filename (.png or .pdf)",
    )
    parser.add_argument(
        "--catalogue-dir", type=Path, help="Directory with the three original DR4 FITS tables.",
    )
    parser.add_argument(
        "--catalogue-output", type=Path, help="Save the catalogue-derived mass bins to a CSV.",
    )
    parser.add_argument(
        "--colibre-root", type=Path, help="L100_m6 directory containing the COLIBRE run variants.",
    )
    parser.add_argument(
        "--colibre-snapshot", type=int, default=127, help="SOAP snapshot number (default: 127).",
    )
    parser.add_argument(
        "--nessie-root", type=Path, help="NESSIE output root containing the L100_m6 HMF tables.",
    )
    args = parser.parse_args()
    if args.output.suffix.lower() not in {".png", ".pdf"}:
        parser.error("--output must end in .png or .pdf")
    if not args.input.is_file():
        parser.error(f"input CSV not found at {args.input}. Run from the project root or pass --input.")
    if args.catalogue_output is not None and args.catalogue_dir is None:
        parser.error("--catalogue-output requires --catalogue-dir")
    if args.catalogue_output is not None and (
        args.catalogue_output.resolve() in {args.input.resolve(), args.output.resolve()}
        or args.catalogue_output.suffix.lower() != ".csv"
    ):
        parser.error("--catalogue-output must be a separate .csv file")

    catalogue = None
    if args.catalogue_dir is not None:
        from .gama_catalogue import derive_hmf

        try:
            catalogue = derive_hmf(args.catalogue_dir)
        except (OSError, KeyError, ValueError) as error:
            parser.error(f"could not derive a mass function from the FITS tables: {error}")
        if args.catalogue_output is not None:
            catalogue.write_csv(args.catalogue_output)
        print(f"Selected {catalogue.selected_groups} groups, {catalogue.counts.sum()} in the plotted bins.")
    simulations = ()
    if args.colibre_root is not None:
        from .colibre import measure_variants

        try:
            simulations = tuple(measure_variants(args.colibre_root, args.colibre_snapshot))
        except (OSError, KeyError, ValueError) as error:
            parser.error(f"could not measure COLIBRE mass functions: {error}")
        for simulation in simulations:
            print(
                f"{simulation.run}: {simulation.counts.sum()} haloes in the plotted bins, "
                f"z={simulation.redshift:.3f}, volume={simulation.volume_cmpc3:.4g} cMpc^3."
            )
    nessie_tables = ()
    if args.nessie_root is not None:
        nessie_tables = tuple(sorted(args.nessie_root.glob("L100_m6/*/hmf.csv")))
        if not nessie_tables:
            parser.error(f"no L100_m6 NESSIE HMF tables under {args.nessie_root}")
    plot_hmf(args.output, args.input, catalogue, simulations, nessie_tables)


if __name__ == "__main__":
    main()
