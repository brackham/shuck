# Pipeline specification — v0.1

## Supported observations

- Instrument: iSHELL
- Modes: J3 and Kgas only
- Slit: read from FITS header; v0.1 is validated first on the 0.75 arcsec reference data
- Source: point source
- Beam strategy: A-Sky/Dark
- Apertures: one positive aperture
- Wavelength calibration: ThAr

## Routine workflow

The standard layout is `<NIGHT>/{raw,cal,proc,qa}` with a generated `<NIGHT>/<NIGHT>.shuck`
reduction plan and persistent `<NIGHT>/<NIGHT>.overrides.toml` classification and association
decisions. The `raw/` directory must exist. Setup creates the other three directories when needed
and never modifies raw FITS files. `--write-log` additionally creates the complete FITS-header inventory
`<NIGHT>/<NIGHT>.obslog.csv`; any observatory `obslog.txt` remains untouched.

1. `shuck setup NIGHT_DIRECTORY --write-log` (or use `NIGHT_DIRECTORY/raw`) generates the initial
   `.shuck`, proposed override file, and optional observing log. Suggestions are not applied yet.
2. The user reviews and edits `<NIGHT>.overrides.toml`. Classification and file-level
   combination membership establish the final groups. Group assignments and file exceptions
   record the user's choice of calibrations, darks, and standards.
3. `shuck setup NIGHT_DIRECTORY` automatically reads the reviewed overrides and regenerates the
   default `.shuck` plan without changing the override file.
4. `shuckit FILE.shuck` performs automatic validation and all stages below.

In the generated plan, each raw exposure retains an explicit role: `flat`, `arc_on`, `arc_off`,
`dark`, `science`, `standard`, or `ignore`. The A-Sky/Dark B-beam exclusion applies only to target
science and standard exposures; B-beam calibration frames remain calibration frames.

Stage commands remain available independently for development and inspection.

Reduction commands recompute extraction products by default. For iterative downstream work,
`--reuse-extractions` may be passed to `shuck extract`, `shuck combine`, `shuck telluric`,
`shuck merge`, or `shuckit`. Reuse is limited to complete combination groups whose checksummed
extraction files are at least as new as their raw inputs and match the requested background method.
A legacy extraction without `BGMETHOD` counts as `spextool`. Because this does not fingerprint code,
control parameters, or calibration products, a final reduction must run without this option.

## Calibration and reduction stages

### Detector read/correction

Reference behavior is SpeXTool 5.0.3 iSHELL FITS reading/correction. The implementation must
construct the science image, uncertainty/variance, and mask from the iSHELL MEF, including the
same amplifier, linearity, and saturation behavior used by the supported SpeXTool workflow.

At the raw-reader boundary, the primary difference, summed pedestal, summed signal, and reconstructed
pedestal-minus-signal arrays are divided by the FITS `DIVISOR` and stored in detector-native
NumPy `(row, column)` orientation with units of DN. The corresponding initial variance is stored in
DN squared and the mask is a zero-initialized `uint8` array. Exposure-time normalization and detector
corrections belong to later processing stages. The native primary difference is retained for
diagnostics, but equality with the independently reconstructed pedestal-minus-signal image is neither
assumed nor enforced.

### Master dark

Group by detector/exposure configuration, not by an assumed number of frames. Combine using the
SpeXTool default robust weighted mean with 8-sigma clipping. A small number of members is a warning,
not automatically an error.

### Normalized flat

Reproduce the supported SpeXTool flat path: detector-read/correction, order scaling, combination,
order-edge location, and 2-D order normalization. Flat products must retain the information needed
for subsequent order location/extraction.

### Wavelength calibration

For J3 and Kgas use ThAr on/off exposures and the mode-specific reference information. Reproduce
1DXD wavelength fitting, 2-D line distortion mapping, and rectification coordinates. Automatically
accept the normal cross-correlation offset; emit QA and warn on suspicious offsets/residuals.

Setup forms a calibration set only from a contiguous same-mode sequence containing flats, ThAr-on,
and ThAr-off frames. It proposes the nearest complete same-mode sequence in observation time for
each target exposure; target identity and pointing do not constrain this proposed association.
An explicit same-mode calibration takes precedence over the proposal, with file-level assignments
taking precedence over group defaults.

### Science/standard preprocessing

For every A exposure: apply detector corrections, subtract the explicitly associated master dark,
divide by the explicitly associated normalized flat, and rectify with the associated wavecal.
B exposures are ignored in v0.1.

### Point-source extraction

- number of apertures: 1
- aperture finding: automatic
- tracing degree: 2
- optimal extraction: on
- PSF radius: 1.0 arcsec
- aperture radius: 1.0 arcsec
- background subtraction: on
- background start: 1.1 arcsec
- background width: 2.0 arcsec
- background polynomial degree: 0

The default `background_method = spextool` uses the original fixed background windows and
variance calculation. The optional `on_slit` method measures both edges on each dark-subtracted,
unflattened A exposure. Eight dispersion intervals per order provide spatial profiles from the
continuum and from positive emission lines shared by the two interior shoulders. Line profiles
subtract adjacent spectral samples. Oppositely signed edge gradients must have compatible shifts,
strength, spatial scatter and support across the detector. With broad coverage, separate planes
describe the lower and upper edges versus order number and dispersion position. Sparse, coherent
evidence supports a constant displacement for each edge. The smallest reported edge scatter is
half a spatial row. A wider detector search checks for coherent, out-of-range slit translations.

In measured orders, intersect the nominal sky windows with the measured slit interior. Leave a
margin of two spatial rows plus twice the edge scatter and exclude positions closer than 1.25
source FWHM or within the configured aperture. Reject masked or nonfinite samples and nonpositive
variances. Clip each side at four scaled MADs and require two retained samples per side. The sky
at an aperture pixel interpolates the two inverse-variance means at their weighted spatial
centroids. This accounts for a local linear background gradient and unequal sideband lengths.
Propagate each sideband variance through the final extraction weights as a shared error across
the source pixels. The formal uncertainties are conditional on the measured geometry, retained
samples and profile. The variance map retains the reference rectification convention.

If the edges are unmeasurable, warn and use the reference sky windows and constant sky for that
exposure. The opt-in estimator still propagates the shared sky error. Review fallback exposures
when drawing continuum or line-strength conclusions. A coherent displacement outside the supported
search (about 1.1 arcsec for the 5-arcsec slit) stops reduction with the raw filename. An
insufficiently sampled measured column returns NaN flux and uncertainty and extraction bit 8.
There is no substitution of a one-sided sky estimate or interpolation across failed columns.

Extracted FITS products identify `BGMETHOD`, `BGFALL`, `APRAD`, `PSFRAD`, `BGSTART` and `BGWIDTH`. In each valid
on-slit order, `SLITLOW/HIGH` give the measured boundaries in arcseconds. `BGEVID`, `BGSUPP`
and `BGSCAT` identify the evidence source, number of supporting tiles and scatter. Unmeasured
bounds are NaN. `BGUSED` is a packed post-clipping bitmap in ascending slit position, with
row coordinates `BGROW0 + i * BGSTEP`. Failed sky fits retain the post-clipping bitmap so
the undersampled side can be inspected. `BGELIG` counts eligible rows before mask rejection.
`BACKGROUND`, `BGERR` and `BGNOM` give the sky at the trace, its standard error and the
reference-window estimate in DN/s. QA plots show native and rectified examples and the JSON
summarizes coverage and rejected columns per order. Combined and downstream headers count
fallback exposures (`NBGFALL`). Corrected and merged products also identify the standard's
method and fallback count (`STDBG`, `STDBGF`).


### Spectral combination

- statistic: robust weighted mean
- clipping threshold: 8 sigma
- scale to median spectrum
- determine one scale factor from order 402 (J3) or 224 (Kgas), then apply it to all orders
- no spectral shifting
- no pruning
- no spectral-shape correction

### Telluric correction

- A0V standard + Vega model
- iSHELL precomputed IP kernel path
- B and V magnitudes and standard radial velocity are explicit control-file metadata
- one standard combination group per science combination group
- do not run the optional residual `Find Shifts` step

Setup proposes a telluric assignment when there is exactly one compatible same-mode standard
group. Use persistent association overrides to select a standard when multiple groups qualify.
See the [setup override specification](CONTROL_FILE_SPEC.md#setup-overrides-and-observing-log).

### Merge orders

Reproduce the normal xmergeorders behavior used in the reference reduction, with no manually selected
order override.

## Deliberately unsupported in v0.1

Other iSHELL modes, A-B source extraction, extended sources, multiple apertures, thermal-mode sky
wavecals, adaptive extraction parameters, xcombspec shifting/pruning/shape correction, xtellcor
residual shift fitting, xcleanspec, and GUI interaction.
