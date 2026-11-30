# ICRAR Codex Demo

Set up an editable install with Python 3.11 or newer.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

Project code lives in `src/icrar_codex_demo/`. Git ignores local datasets
stored in the root `data/` directory.

## GAMA DR4 halo mass function

Run these commands from the project root. The plot reads
`data/gama_dr4_hmf.csv`, which is stored locally and ignored by Git.
Use `--input` to supply the CSV from another location.

```bash
python -m pip install -e '.[plot]'
python -m icrar_codex_demo.plot_hmf
python -m icrar_codex_demo.plot_hmf --output figures/gama_dr4_hmf.pdf
```

The plot uses the corrected log densities and combined fractional errors
from Table 1, columns 4 and 8, of Driver et al. (2022). It uses the 14 bin
centres from 12.8 to 15.4 in log solar masses, starting with the lowest
bin used in the paper's fit (§3.3.5). The sample uses the GAMA DR4
`GroupFinding` catalogue (`G3CFoFGroupv10`) in G09, G12 and G15,
with at least five galaxies per group and redshift below 0.25.
[GAMA DR4 release paper](https://doi.org/10.1093/mnras/stac472) ·
[Published halo mass function](https://doi.org/10.1093/mnras/stac581)

The published densities already incorporate the survey's volume weighting
and Eddington-bias correction. The plot converts each log density to a
linear density and multiplies that density by the published fractional
error to draw the error bar on a logarithmic axis.

### Derive the HMF from the DR4 catalogues

Place the official [group catalogue](https://www.gama-survey.org/dr4/data/cat/GroupFinding/v10/G3CFoFGroupv10.fits),
[member catalogue](https://www.gama-survey.org/dr4/data/cat/GroupFinding/v10/G3CGalv10.fits),
and [stellar-mass catalogue](https://www.gama-survey.org/dr4/data/cat/StellarMasses/v20/StellarMassesv19.fits)
in `data/`. Then run the overlay from the project root.

```bash
python -m pip install -e '.[plot,catalogue]'
python -m icrar_codex_demo.plot_hmf --catalogue-dir data \
  --catalogue-output data/gama_dr4_hmf_derived.csv \
  --output figures/gama_dr4_hmf_comparison.png
```

The catalogue calculation selects G09, G12 and G15 using `IterCenRA`,
requires `Nfof >= 5` and `0.02 <= Zfof < 0.25`, and uses positive finite
`MassA`. The lower redshift cut follows the nearby completeness check in
§3.3.5. The mass is `1.39 * MassA / h` in solar masses, using the paper's
fixed calibration A = 13.9 and h = 0.6737.

Join members by `GroupID`, rank them by increasing `Rpetro`, and look up
the fifth member by `CATAID` in `StellarMassesv19`. Bound its
`zmax_19p8` by the group's `Zfof` and the survey limit of 0.25. The
accessible comoving volume spans z = 0.02 to that upper bound over
179.92 square degrees, with a flat cosmology and Ωm = 0.3147. The mass
function sums `1/Vmax` in each 0.2-dex bin and divides by the bin width.
For weighted Poisson errors, it adds the squared weights and takes the
square root before dividing by the width. In the highest mass bin, one
catalogue group gives an error bar that reaches zero and is clipped by
the logarithmic axis.

The catalogue series uses the fixed mass calibration and the raw
`1/Vmax` estimator. The published series also includes the authors'
richness-dependent mass adjustments and Eddington-bias correction.
Both series draw on GAMA DR4, so their uncertainties are correlated.
[Driver et al. (2022), §§2.1–3.3](https://doi.org/10.1093/mnras/stac581)

### Overlay the COLIBRE L100 m6 variants

```bash
python -m pip install -e '.[plot,catalogue,colibre]'
python -m icrar_codex_demo.plot_hmf --catalogue-dir data \
  --colibre-root "$MYSCRATCH/colibre/Runs/L100_m6" \
  --output figures/gama_dr4_colibre_hmf.png
```

The local Hybrid and Thermal AGN runs both have SOAP snapshot 0127 at
redshift zero. The overlay counts central haloes using `InputHalos/IsCentral`
and `SO/200_crit/TotalMass`, converts masses to solar masses from the file
metadata, and divides the counts by each run's comoving box volume and
the 0.2-dex bin width. Empty simulation bins are omitted from the log plot.
[COLIBRE project paper](https://doi.org/10.1093/mnras/stag375)

`M200c` is the total mass within a sphere whose mean
enclosed density is 200 times the critical density at the snapshot
redshift. Driver et al. calibrated their group dynamical masses to this
definition. The GAMA measurement has an effective redshift of about 0.1
as adopted by the authors. A direct comparison of recovered dynamical
masses would use mock GAMA lightcones with the same magnitude limit,
group finder, multiplicity cut and dynamical mass estimator.
[Driver et al. (2022), §§2.3 and 3.1](https://doi.org/10.1093/mnras/stac581)

### Recover COLIBRE groups with NESSIE on Setonix

```bash
python3.11 -m pip install --target data/nessie-deps '.[nessie]'
sbatch scripts/nessie_setonix.slurm "$MYSCRATCH/colibre/Runs" "$PWD/data/colibre-nessie"
python -m icrar_codex_demo.plot_hmf --catalogue-dir data \
  --nessie-root data/colibre-nessie --output figures/gama_dr4_colibre_nessie_hmf.png
```

The batch array processes the two L100 m6 runs, L200 m6 Thermal, and both
L025 m5 runs. Each task constructs three periodic mock fields from its
local SOAP snapshot 0127 at redshift zero. It uses the GAMA equatorial
angular footprint, dust-free 30 kpc aperture r-band light, the median
GAMA k+e correction and an apparent magnitude limit of 19.8. Peculiar
velocities and a seeded 50 km/s measurement error enter the observed
redshift. The mock uses a smooth selection density from the box's
luminosity distribution. NESSIE 1.1.1 runs separately in each field with
b0 = 0.06 and R0 = 18, the settings Lambert et al. used in their DR4
comparison. [NESSIE paper](https://arxiv.org/abs/2509.13647) ·
[GAMA group-finding paper](https://doi.org/10.1111/j.1365-2966.2011.19209.x)

For each linked group, measure the median projected comoving radius
about the iterative r-band centre and the rest-frame gapper velocity
dispersion, including the finite-richness factor and 50 km/s error
subtraction in quadrature. The mass is 13.9 times the squared corrected
dispersion times the radius, divided by the gravitational constant.
Groups whose dispersion falls below the error floor have zero mass.
The HMF uses the groups with at least five members, median observed
redshift in [0.02, 0.25), and positive mass. It weights each by the
accessible volume inferred from the fifth-brightest member, as in the
observational analysis. The mock HMF is shown before the Eddington-bias
correction. [GAMA HMF paper](https://doi.org/10.1093/mnras/stac581)

Each run's `groups.hdf5` contains all linked groups in the buffered mock,
plus every mock galaxy and its group ID. A value of -1 indicates a
singleton. The catalogue records the SOAP row and periodic tile of
each galaxy, so repeated images of the same simulation object can be
identified. Each run also writes `hmf.csv` and `summary.json`. Periodic
repetitions share structure, especially for L025, and a single snapshot
omits evolution along the line of sight. The mock photometry uses
intrinsic light and the assumed smooth selection, so this is an
approximate GAMA comparison. The weighted Poisson errors in the tables
describe counting noise alone.

## COLIBRE galaxy two-point correlation

```bash
python -m pip install -e '.[plot,colibre,clustering]'
python -m icrar_codex_demo.colibre_correlation
```

The command measures the isotropic real-space galaxy autocorrelation
for every run with SOAP snapshot 0127 under `$MYSCRATCH/colibre/Runs`.
Use `--runs-root`, `--snapshot`, or `--stellar-mass-min` to change
the input selection. The default includes centrals and satellites with
at least $10^9$ solar masses in stars bound to their own subhalo within
50 proper kpc. This threshold is about 540 times the initial baryonic
particle mass of the m6 runs.
[COLIBRE simulation parameters](https://colibre.strw.leidenuniv.nl/simulations.html)

Galaxy positions are the SOAP halo-finder centres in comoving Mpc.
The estimator counts unique minimum-image pairs in spherical shells
and computes `xi = DD/RR - 1`. For a shell of volume `V_shell`,
`RR = N(N-1)/2 * V_shell/V_box` is the expected count for a uniform
periodic box with the same number of galaxies. Radial bins start at
0.0488 cMpc, have four bins per factor of two, and stop at half the
shortest box side so the spherical shell normalization applies.
The outer edge is included in each shell.

The outputs are `figures/colibre_correlation.png` and
`data/colibre_correlation.csv`. The table gives the run, snapshot,
redshift, mass cut, galaxy count, box dimensions, shell edges,
geometric bin centre, `DD`, `RR`, and signed `xi` for each bin.
The plot uses a symmetric log vertical axis with a linear interval
around zero and shows point estimates without uncertainty bands.
