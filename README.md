# shuck

`shuck` is a scriptable, non-interactive Python reduction pipeline for NASA IRTF/iSHELL spectra.
Its current focus is reproducing the scientifically relevant behavior of Spextool 5.0.3 for a narrow 
workflow with inspectable intermediate products.

Shuck is an independent project. It is not an official NASA IRTF or Spextool product.

## Installation

`shuck` is not yet available on PyPI. For now, install it directly from GitHub.

Because the bundled Spextool calibration/reference assets are managed with Git LFS, install and
initialize Git LFS first:

```bash
git lfs install
pip install "git+https://github.com/brackham/shuck.git"
```

For development from a source checkout:

```bash
git clone https://github.com/brackham/shuck.git
cd shuck
git lfs pull

python -m venv .venv
.venv/bin/pip install -e '.[dev]'
```

## Quick start

The standard night layout has an existing `raw/` directory. Setup creates sibling `cal/`, `proc/`,
and `qa/` directories as needed.

```bash
shuck setup /path/to/night --write-log
# Read night.setup.md, then edit night.overrides.toml in the night directory.
shuck setup /path/to/night
shuckit /path/to/night/night.shuck
```

Passing `/path/to/night/raw` to `shuck setup` is equivalent. Use `-o FILE.shuck` to override the
default control-file path.

### Review a proposed night

Open `night.setup.md` after setup. Start with **Decisions requiring review**. An unresolved
role defaults to `ignore` and can pass preflight. Check these files even if the terminal
reports zero blocking decisions. Then compare the observing sequence with the proposed
products. Several visits can feed one product. The plan uses only active A exposures.

For a [confirmed dark](docs/CONTROL_FILE_SPEC.md#darks-read--darks-end), missing or blank
`TCS_AM`, `TCS_RA`, `TCS_DEC` and `TCS_HA` need no header edits. Preflight checks the
dark's detector and exposure metadata. Science and telluric standards still require pointing.

For example, the reviewed April 27 night with `on_slit` in the override file gives this overview.

```text
Setup 260427
11 blocks · 5 science products (K2-3, K2-198, WASP-80)
5 standard groups (HD_106965, HD_121968, HIP190367) · 2 complete calibration sets · 9 dark groups
255 files · 75 active target/standard A · 76 ignored (75 routine B, 1 explicit, 0 unresolved roles, 0 invalid beams)
0 decisions to review (0 blocking) · 22 informational summaries
Requested background: on_slit (observer override)
```

The Markdown report shows how the observer's cut of K2-3 file 00014 affects the first visit.
This excerpt uses the report's columns.

| Visit/set | UTC | Span s | Target | Role | Mode | First–last | Files (A/B) | Active/cut | Recorded/planned s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B01 | 09:48:28–10:54:49 | 3980 | K2-3 | science | Kgas | 00001.a–00030.a | 30 (15/15) | 14/1 | 2988.6/1374.8 |

| Combination | Target | Mode | Visits | A | Planned s | Airmass | Cal | Dark | Telluric | Review |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K2_3_Kgas | K2-3 | Kgas | B01 | 14 | 1374.8 | 1.467 | C01 | D07, D08 | HD_106965_Kgas (group) | — |

Every successful setup refreshes the Markdown, the machine-readable `night.setup.json`
with all original notes, and the `.shuck` reduction plan. Edit only `night.overrides.toml`
to persist setup decisions. Setup uses each exposure's `DATATYPE` for science or standard intent.
The first-run TOML is a commented template. Existing rules remain active, including
suggestions saved by older releases. Review these before rerunning. A file role takes
precedence over an object rule. Rerun with `--write-log` to refresh the CSV's
`shuck_role`, `shuck_role_source` and final `shuck_frametype` alongside the original
FITS cards. [Reading the summary](docs/CONTROL_FILE_SPEC.md#observing-night-summary)
· [Classification and overrides](docs/CONTROL_FILE_SPEC.md#observing-role-and-object-identity)

For an external review, share the Markdown if appropriate for your data. It includes filenames,
pointings and adopted stellar values. Ask the reviewer to flag uncertain identities and draft
TOML using the exact file and group IDs, leaving unverified choices open. Check suggestions
against your observing notes before applying them. Shuck works offline throughout.

Individual stages are also available for development and inspection.

```bash
shuck calibrate night.shuck
shuck extract night.shuck
shuck combine night.shuck
shuck telluric night.shuck
shuck merge night.shuck
```

### Keep a background method across setup runs

For a new night, run `shuck setup night --write-log`. Review `night/night.setup.md`
and save your decisions in `night/night.overrides.toml`. To request detector-measured
background windows for all science and standard exposures, uncomment these two lines
in the template or add them to your existing TOML.

```toml
[extraction]
background_method = "on_slit"
```

Regenerate the plan and check for `Requested background: on_slit (observer override)`
in the summary. Resolve any outstanding decisions before reduction.

```bash
shuck setup night
shuckit night/night.shuck
```

**Migrating an existing night?** If only the `.shuck` file selects `on_slit`, add the
TOML setting **before** rerunning setup. Without it, setup warns and replaces the
selection with the fixed-window default, `spextool`. To choose that method explicitly,
use `background_method = "spextool"`. Setup leaves existing TOML files unchanged.

Check extraction QA for the measured slit edges and any exposures that fell back
to reference windows. [Background selection](docs/CONTROL_FILE_SPEC.md#background-selection)

### Look up telluric standards

Ordinary setup and reduction work offline. Optional lookups use the existing Astropy
installation and the Harvard VizieR mirror. No Astroquery installation or API key is
needed. Only the lookup flags send standard positions or catalog numbers to VizieR.
Use a working copy of a night when comparing against a saved plan. Setup always
regenerates the default plan and reports.

```bash
shuck setup night --write-log
# Review roles, cuts and group IDs in night/night.setup.md. Save corrections in the TOML.
shuck setup night --write-log --resolve-standards
```

Open **Catalog review** in `night/night.setup.md`. The ordinary **Telluric standards**
table still shows only adopted values. Check the names and offsets for each visit.
An alias can agree with the pointing even when the spectral type is unsuitable.
Check the hydrogen lines, possible variability and competing RV measurements. A
catalog velocity may differ from the systemic velocity. Use the full records and
per-file separations in `night.setup.json` when in doubt.

If Gaia and XHIP RVs differ by more than three combined uncertainties, the
report shows both measurements and marks the RV suggestion as withheld.
You can still review and copy the identity and photometry. Verify the systemic
velocity independently before supplying `rv_kms`. Any RV already in the TOML
remains in force.

For example, suppose the fictional header `HIP222` matches HD 111 by ID and
position and the observer verifies the catalog values. Add the reviewed block to
`night/night.overrides.toml`. Preserve the provenance comment from the report.
If the table already exists, insert just the missing lines there.

```toml
[objects."HIP222"]
frametype = "standard"
# VizieR 2026-12-22 · HD 111, HIP 222, ASCC 17 (illustrative)
# I/280B/ascc Johnson B/V (mag), I/355/gaiadr3 RV (km/s)
catalog_id = "HD 111"
bmag = 7.1
vmag = 7.0
rv_kms = -4.3

[associations."Planet_J3"]
telluric_group = "HIP222_J3"
```

Use the actual group IDs from the matching table. An approved `catalog_id` records
identity without renaming the target or changing its group ID. A position-only match
needs independent confirmation, for example from a finding chart or another catalog.
If evidence conflicts, investigate before approving anything. Leave unknown values
absent. A referenced missing RV still blocks a full reduction.

```bash
shuck setup night                       # offline, reads the reviewed TOML
# Check night/night.shuck, including any nondefault extraction settings.
shuckit night/night.shuck               # offline, after preflight decisions are resolved
```

Archive the lookup reports separately if needed before regenerating them. Only the
TOML persists approval. A later `shuck setup night --refresh-standards` requests new
data and still leaves the TOML untouched. See [matching limits and cache behavior](docs/CONTROL_FILE_SPEC.md#standard-catalog-review)
and the [three-night validation](docs/VALIDATION_PLAN.md#standard-catalog-validation).

### Inspect a reduced night

Open `qa/index.html` in a browser. The terminal prints its path when `shuckit` finishes.
Start with **Scientific concerns** when present. Follow the group link for the measured
value, decision rule and figure. Science pages lead with the merged spectrum and show
the absolute-flux orders, their continuum residuals and the adopted standard. Open
**Extraction quality** on a science or standard page to compare exposures by UTC or
jump to an individual extraction. Calibration sets have shared diagnostic pages.

To build the report for an existing or partially reduced night, run

```bash
shuck qa /path/to/night/night.shuck
```

To add or refresh the interactive figures for an existing night, use

```bash
shuck qa /path/to/night/night.shuck --refresh-plots
```

This reads saved spectra and refreshes the displays under `qa/diagnostics/`. It reuses
current measurements and generates missing or outdated diagnostics from saved products.
A successful `shuckit` builds the viewers automatically.
Each plotted diagnostic has one current PNG beside its measurements. A plot refresh updates
that file and removes verified older display copies. Calibration and individual
extraction figures remain in place.

Plain report regeneration selects current figures and measurements. Both commands preserve
the raw data and scientific FITS products. Copy the whole `qa/` directory to share a
report offline. It contains the native spectra, so treat it as observational data.
[Report contents, metric definitions and legacy products](docs/PIPELINE_SPEC.md#night-qa-report)

New reductions put the PNG and JSON pairs under `qa/diagnostics/`. To browse by category
in Finder, open `index.html` inside `science/`, `standard/`, `calibrations/`, or
`extractions/`. Ordinary report generation also reads older, flat QA directories. To preview
and then organize one of those directories, run

```bash
shuck qa /path/to/night/night.shuck --organize --dry-run
shuck qa /path/to/night/night.shuck --organize
```

Check the terminal for conflicts or unrecognized files. The extraction index also lists
saved extraction diagnostics outside the current galleries.

### Inspect spectral features

Open a science group from the night overview. Drag a box around a line in **Zoom**
mode. The merged flux density, formal uncertainty and S/N share one wavelength axis.
Hover to read a native sample. Switch to **Pan** to drag either axis. **Uncertainty**
toggles the error panel. All wavelengths are vacuum µm. Flux density and its uncertainty
are in erg s⁻¹ cm⁻² Å⁻¹.

The default flux range uses padded percentiles in high-transmission windows, without
a cut on flux sign or S/N. The count above the plot tells you how many valid samples
lie outside this view. Choose **Full range** to see the extremes or **Reset** to
return to the initial view. Gaps remain gaps in both views.

In the absolute-flux comparison, click an order number or **Merged** to toggle it.
Shift-click to isolate it. Select an adjacent pair or **Largest mismatch** to expand
an overlap and compare the two unnormalized orders with the merge. The standalone
comparison PNG includes the formal-error bands and signed mismatch plot.

In the remaining order plots, use **All orders** to select one order and zoom to its
wavelength interval. Click the numbered buttons to change the selection or Shift-click
to isolate an order. **Reset** restores the original orders, traces and limits.

- **Telluric correction** links the observed standard and modified Vega, the correction
  multiplier, the corrected science spectrum and its S/N. Zoom on a suspect line and
  follow the wavelength guide across the panels. Toggle either standard trace or
  overlay **Uncorrected science** when available. The spectra are normalized per order.
  Hover for the original flux or count rate and available formal error.
- **Spectral combination** shows median-normalized orders and S/N for both science and
  standards. Expand **Exposure scale factors** for the multipliers used in combination.
  The extraction gallery retains the individual diagnostics.
- **Extraction quality** aligns nine measurements by exposure start in UTC. Hover to
  identify an exposure and its advisories. Click a point or choose **Select exposure**
  to highlight the exposure and follow **Open extraction** to its gallery entry.
  Marker shapes distinguish measured slit geometry, reference-window fallback, fixed
  windows and unavailable geometry. Missing measurements leave gaps.
- **Order-scale continuum modulation** shows corrected flux and the broad continuum,
  residuals folded by order position, and center-to-edge contrast. Isolating an order
  keeps the saved median and 16th–84th percentile band as a reference. Hover on the
  median for the number of contributing orders. The advisory remains experimental.

**Export PNG** downloads your current zoom, visible orders and panels with the
observational heading, units and a color key. The title and subtitle come from the
viewer, including the median S/N for merged spectra. This leaves the report unchanged.

Below the figure, **Open larger interactive view** opens a separate page. **PNG**
opens the current standalone Matplotlib figure. **Full-range PNG** appears when valid
flux lies outside the default limits. **QA measurements (JSON)** opens the saved
measurements. With scripts disabled the PNGs remain visible.
Plotly is installed with Shuck and copied locally with its [license](THIRD_PARTY_NOTICES.md#plotlyjs).
Opening the report needs no Python, server, CDN or network connection.
[Display policy and limitations](docs/PIPELINE_SPEC.md#interactive-spectral-views)

### Review ambiguous associations

Read **Telluric matching** in `night.setup.md`. Setup compares active standards in the
same mode and slit, using every contributing visit. Lower scores favor similar airmass
and time, with a smaller contribution from sky separation. Signs are standard minus
science. Neither integration time nor a catalog name establishes suitability.

For example, these rows come from two April 27 draft tables.

| Science | Candidate | Δ airmass | Δ min | Sky (°) | Score | Rank | Decision |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| K2_198_Kgas | HD_106965_Kgas | −0.018 | −39.7 | 16.4 | 0.98 | 1 | Automatic |
| K2_198_Kgas | HIP190367_Kgas | −0.002 | +118.0 | 100.7 | 2.82 | 2 | Alternative |
| K2_198_J3 | HD_121968_J3 | −0.135 | +36.9 | 11.4 | 2.06 | 1 | Recommended |
| K2_198_J3 | HIP190367_J3 | −0.460 | +107.1 | 100.7 | 7.23 | 2 | Alternative |

The Kgas winner is much closer in time and direction. The J3 leader exceeds the 0.1
airmass review limit. **Recommended** alone leaves `telluric_group` blank, even with
one candidate. Check the visit differences, recording quality, stellar identity and
B, V and radial velocity. Even an automatic pairing can need stellar inputs. To confirm
the J3 pairing, add the following to `night.overrides.toml` and rerun setup.

```toml
[associations."K2_198_J3"]
telluric_group = "HD_121968_J3"
```

A reviewed choice stays explicit even when it differs from rank one. A small score
difference or conflicting visits also require review. See the [policy and limits](docs/CONTROL_FILE_SPEC.md#telluric-matching)
and [three-night comparison](docs/VALIDATION_PLAN.md#telluric-matching-in-setup).
The following example combines an association with calibration and dark rules.

```toml
[associations."Planet_J3"]
telluric_group = "HD_100_J3"
calib = "C02"
dark = "D01"

[files."science_long_a.fits"]
calib = "C01"
dark = "D02"
```

File-level assignments take precedence over group defaults, then setup fills omitted fields using
its usual proposals. Use file-level `comb_id` to split visits that need different standards. Rerun
`shuck setup /path/to/night` and check the refreshed report and plan before reduction. See the
[full schema and worked example](docs/CONTROL_FILE_SPEC.md#worked-example).

## Current scope

Version 0.1 supports iSHELL J3 and Kgas point-source observations reduced as A-Sky/Dark, with one
positive aperture, optimal extraction, ThAr wavelength calibration and rectification, spectral
combination, A0V/Vega telluric correction using the iSHELL instrument profile, and order merging.

The [night-level background choice](#keep-a-background-method-across-setup-runs) defaults to
`spextool`. With `on_slit`, inspect the fallback counts in combined and merged FITS headers.
[Background selection and failure handling](docs/PIPELINE_SPEC.md#point-source-extraction)

Deliberate exclusions include other iSHELL modes, A-B and extended-source extraction, multiple
apertures, spectral shifting/pruning/shape correction, residual telluric shift fitting, xcleanspec,
and GUI interaction. The pipeline has unit and synthetic numerical coverage and has run end to end
on the private 260406 night; direct Spextool regression work remains part of science validation.

## Relationship to Spextool

Shuck's algorithms and bundled calibration/reference assets derive from, and are intended to
reproduce the relevant behavior of, Spextool 5.0.3. Selected upstream assets are bundled with
permission so installed copies of shuck are self-contained for the supported workflow. Original
filenames and layout are retained where practical, and a checksum manifest makes the import
auditable.

## Citation

Users of `shuck` should cite:

Cushing, M. C., Vacca, W. D., & Rayner, J. T. 2004,
"Spextool: A Spectral Extraction Package for SpeX, a 0.8–5.5 Micron Cross-Dispersed
Spectrograph," PASP, 116, 362.
[https://doi.org/10.1086/382907](https://doi.org/10.1086/382907)

Because `shuck` implements the Spextool telluric-correction procedure, users of that procedure should
also cite:

Vacca, W. D., Cushing, M. C., & Rayner, J. T. 2003,
"A Method of Correcting Near-Infrared Spectra for Telluric Absorption," PASP, 115, 389.
[https://doi.org/10.1086/346193](https://doi.org/10.1086/346193)

The Spextool documentation requests citation of both papers when its telluric algorithms are used.

## License and bundled material

Shuck's original code is available under the [MIT License](LICENSE). Bundled Spextool-derived
material is not represented as MIT-licensed; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)
and the provenance README under `src/shuck/data/spextool/` for its attribution and terms.
