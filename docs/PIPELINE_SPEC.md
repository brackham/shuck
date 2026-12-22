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
reduction plan and persistent `<NIGHT>/<NIGHT>.overrides.toml` classification, association and
background choices. The `raw/` directory must exist. Setup creates the other three directories when needed
and never modifies raw FITS files. `--write-log` additionally creates the complete FITS-header inventory
`<NIGHT>/<NIGHT>.obslog.csv`; any observatory `obslog.txt` remains untouched.

1. `shuck setup NIGHT_DIRECTORY --write-log` (or use `NIGHT_DIRECTORY/raw`) generates the initial
   `.shuck`, a comment-only override template, the Markdown and JSON setup summaries, and
   the optional observing log with classification evidence. Setup uses each exposure's
   `DATATYPE` to distinguish science and standards.
   See [role and identity decisions](CONTROL_FILE_SPEC.md#observing-role-and-object-identity).
2. Read [`<NIGHT>.setup.md`](CONTROL_FILE_SPEC.md#observing-night-summary) and edit
   `<NIGHT>.overrides.toml`. Check unresolved ignored frames and mixed roles first. Then
   check associations and stellar parameters. Classification and file-level
   combination membership establish the final groups. Group assignments and file exceptions
   record the user's choice of calibrations, darks, and standards.
   To persist a [background selection](CONTROL_FILE_SPEC.md#background-selection), set
   `background_method` under `[extraction]` in the same TOML before regenerating the plan.
3. `shuck setup NIGHT_DIRECTORY` automatically reads the reviewed overrides and regenerates the
   default `.shuck` plan and both summaries without changing the override file. Repeat
   `--write-log` to refresh CSV annotations. A report describes the setup draft at generation
   time. Later edits to the plan and actual saved-product membership are outside its scope.
4. `shuckit FILE.shuck` performs automatic validation and all stages below.

Optional `shuck setup NIGHT_DIRECTORY --resolve-standards` compares active standard
identities with VizieR after the plan is built. It only adds evidence and suggested
missing fields to the setup reports. The [catalog policy](CONTROL_FILE_SPEC.md#standard-catalog-review)
defines the frame, epoch, uncertainty and cache conventions. An approved `catalog_id`
documents the object in TOML. Only the explicitly adopted B, V and RV enter the
control table. Offline setup and all numerical stages have no catalog dependency.

In the generated plan, each raw exposure retains an explicit role: `flat`, `arc_on`, `arc_off`,
`dark`, `science`, `standard`, or `ignore`. The A-Sky/Dark B-beam exclusion applies only to target
science and standard exposures; B-beam calibration frames remain calibration frames.

Stage commands remain available independently for development and inspection.

Setup describes chronological visits independently of combination membership. The summary
uses the classified headers and final data rows already in memory. No setup output other
than the control plan enters reduction. An advisory can identify a missing observation even
when every active row passes preflight. See [the replay checks](VALIDATION_PLAN.md#setup-summaries)
for the distinction between setup concerns and validation errors.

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

Native files have three 2048 × 2048 image HDUs. The reader keeps the original primary
header and checks `INSTRUME` (iSHELL Spectrograph), `XDTILT`, `IRAFNAME`, `OBJECT`, `BEAM`
(A or B), `DATE_OBS`, `TIME_OBS`, finite `MJD_OBS` and finite `POSANGLE`. The detector
requires positive finite `ITIME`, `TABLE_SE` and `DIVISOR`, positive integral `NDR` and
`CO_ADDS`, and a finite, nonnegative multiple-read variance factor.

| Raw role | Pointing required by the reader |
| --- | --- |
| Science and telluric standards, including reused extractions | Positive finite `TCS_AM` and valid `TCS_RA`, `TCS_DEC`, `TCS_HA` |
| Flats, arcs and unconfirmed roles | Same requirements |
| [Confirmed dark](CONTROL_FILE_SPEC.md#darks-read--darks-end) | Each of these four fields may independently be absent or blank. Supplied values undergo the usual checks. |

Both raw readers return `None` for each unavailable dark pointing field. They preserve
valid values independently of `TCS_OK`. Detector correction and dark combination use
no pointing quantities. `POSANGLE` is recorded separately from the TCS parallactic
angle `TCS_PA` and remains required.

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

Setup records one requested method for the whole night in the plan and identifies
its source in the summaries. Both science and standard A exposures use this setting.
Only extraction determines the actual geometry and records per-exposure fallback.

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

Setup ranks active, matching-mode and matching-slit groups independently of stellar
parameters. Automatic pairing requires complete, consistent pointing, time and airmass
evidence, a clear preference across visits and differences within 0.1 airmass, 60 min
and 30° even for a sole candidate. The [matching policy](CONTROL_FILE_SPEC.md#telluric-matching)
defines the score, ambiguity checks and explicit override precedence. This is a Shuck
setup policy. Only the association in the control file enters reduction. Both the
numerical correction and the post-reduction QA criteria below are unchanged.

### Merge orders

Reproduce the normal xmergeorders behavior used in the reference reduction, with no manually selected
order override.

## Night QA report

After a successful `shuckit` run, open the printed `qa/index.html` path in a browser.
For an existing night, `shuck qa FILE.shuck` reads the saved plan, run summary, QA
measurements and FITS headers. It runs independently of numerical preflight so that
incomplete nights and archives without a raw directory remain inspectable. Move the
night as a unit to preserve the relative links.

| Page under the configured QA directory | Contents |
| --- | --- |
| `index.html` | Science and standard groups, shared calibration sets, exclusions, background geometry and stage inventory |
| `{science,standard,calibrations,extractions}/index.html` | Category listings with links to individual pages and the night overview |
| `science/<comb_id>.html` | Observation, review notes, merged spectrum, correction, combined orders, extraction summary and dependencies |
| `standard/<comb_id>.html` | Combined spectrum, stellar parameters and their sources, observer notes, gallery and associated science |
| `extractions/<comb_id>.html` | Chronological exposure table, sortable measurements, linked full-resolution figures and per-exposure navigation |
| `calibrations/<calib_id>.html` | Input files, flat, wavelength residuals, rectification and the groups using the set |
| `assets/` | Local stylesheet, table sorting, viewer script, one Plotly bundle and its license |
| `diagnostics/{flat,wavecal,rectification}/` | Original PNG/JSON pairs by calibration set |
| `diagnostics/extraction/<comb_id>/` | Original PNG/JSON pairs for individual raw exposures |
| `diagnostics/{combination,telluric,merge}/` | Current spectral PNG/JSON pairs by combination group |
| `diagnostics/combination/exposures_<group>.{png,json}` | Exposure measurements versus UTC for science and standards |
| `diagnostics/merge/absolute_<group>.{png,json}` | Corrected orders and merge on the physical flux scale, paired overlaps |
| `diagnostics/telluric/continuum_<group>.{png,json}` | Broad continuum estimates, folded residuals and per-order contrast |
| `diagnostics/telluric/assessment_<group>.json` | Telluric observational context and advisory decisions |
| `diagnostics/{merge,combination,telluric}/full/` | Full-range PNGs for clipped spectral views |
| `diagnostics/merge/interactive/` | Merged and absolute-flux views, native merge, pair measurements |
| `diagnostics/combination/interactive/` | Combination and exposure views, one combined spectrum per group |
| `diagnostics/telluric/interactive/` | Telluric and continuum views, corrected orders per science group, response and Vega per standard |

The QA root has one report file, `index.html`. The category index for extractions also links
to archived diagnostics outside the active galleries. A group named `index` keeps its filename
at `<category>/groups/index.html` to leave the category entry point available.

### Organizing an older night

```bash
shuck qa FILE.shuck --organize --dry-run
shuck qa FILE.shuck --organize
```

The preview lists proposed moves and files needing review. Applying the migration organizes
recognized flat pairs and regenerates the reports. Run `--refresh-plots` to consolidate
older display copies against the saved products.
The filenames retain the stage prefix. Extraction pairs use the full raw filename stem, including
the beam suffix when present. Shuck uses recorded combination membership first, then an explicit
control-plan assignment. With missing or ambiguous membership, identified exposure diagnostics
go into `diagnostics/unassigned/extraction/`. Ambiguous filenames and unrelated files stay in
place. The terminal identifies collisions. When distinct files compete for a destination, the
source pair stays available for review and the command reports a conflict.

Migration verifies matching bytes before releasing an old filename. Identical existing files
can serve as destinations on a retry. Only QA path entries in `proc/shuck_pipeline_summary.json`
are updated. Their membership, ordering, the recorded scientific provenance, and the summary's
reduction timestamp are preserved. New and migrated QA path entries resolve relative to the
summary's directory. Move the whole night to retain working links to the plan and run records.
Plain `shuck qa FILE.shuck` reads organized and legacy locations without relocating files.

### Reading the measurements

- Group identity and per-file calibration assignments come from the control plan. Separate
  combination IDs retain separate visits. Expand the UTC table on the night overview for the
  first and last recorded exposure start in each group. Setup owns classification and observing
  sequences.
- Exposure totals use the raw filenames in merged or combined FITS history, with combination QA
  input lists available for older products. The report sums `ITIME × CO_ADDS` over these files.
  A missing integration for any member makes the total unavailable. Planned-only and ignored
  exposures are listed separately. When membership is unavailable the gallery shows the plan.
- Times are UTC. Airmass is the recorded group mean or the arithmetic mean of all included
  exposures with complete metadata. The observation-log CSV can supply raw-header quantities
  when the raw frames are archived elsewhere.
- Merged S/N is the median of flux divided by positive uncertainty in finite, unmasked pixels.
  Extraction and combination S/N summarize the existing per-order QA medians with equal order
  weights. The extraction gallery gives median spatial FWHM, trace RMS and aperture position
  in arcseconds. Slit shift is the median displacement of the measured order centers from their
  nominal positions. Failed-column percentage is the median of the recorded per-order fractions
  of nonfinite extracted flux. Unavailable measurements appear as a dash.
- Background statistics distinguish measured on-slit geometry, reference-window fallback and
  fixed Spextool geometry. A legacy extracted FITS file lacking `BGMETHOD` uses the existing
  Spextool compatibility convention. Airmass warnings retain the pipeline criterion
  `abs(standard − science) > 0.1`. The scientific assessment also reports the formal noise contribution of the standard.
- Adopted stellar values are labeled by source. Comments from the night override file can carry
  catalog identifications, spectral types and provisional values, including an assumed velocity.
  The Vega model describes the correction procedure. Confirm the star's classification with the
  recorded observer notes or catalog source.

### Reduction records and older products

The recorded endpoint and runtime describe the last completed pipeline invocation. FITS counts
describe products found for the plan. Neither constitutes a scientific quality grade.
New summaries store the Shuck version, elapsed seconds, reused extraction groups and a SHA-256
digest of the parsed plan. Reports flag plan changes, input-list and background mismatches,
products outside the last invocation and suspicious relative modification times. Older summaries
lack the digest or timing information. Their product currency remains unverified. Timestamps can
change when copying data. These checks do not authenticate every input or establish the history
of an interrupted legacy run.

Plain report regeneration updates HTML and local browser assets. With `--refresh-plots`, Shuck
plots saved combined orders, correction and model tables, and the merged spectrum. Each
diagnostic uses one current PNG beside its JSON, including in a flat archive. The writer
stages a replacement before updating that path. An unchanged file keeps its timestamp.
The reduction manifest continues to identify the same diagnostic. Full calibration images,
extraction profiles and native detector previews used by the other plot writers are not all
stored in the final FITS spectra. Archives retain those original figures. A report-writing
failure leaves the scientific outputs available for a later `shuck qa FILE.shuck` retry.

For older reports Shuck can select a matching display in `refreshed/` or
`spectral-plots/` when the canonical PNG has no current display signature.
It checks the recorded source filenames, sizes, modification times and heading
metadata. An explicit refresh retires an old copy only after writing the current
PNG and matching its inputs. Unverified copies, symlinks and old paths explicitly
listed in a run manifest stay in place for review. The two reductions of a night
with different background methods each have their own QA and provenance.

### Interactive spectral views

The science, standard and larger standalone pages use the same local viewer. The browser
loads Plotly and the data scripts as each figure approaches the viewport. The merged
payload also serves the absolute comparison. The comparison, telluric and continuum
figures use the same corrected-order script. Combined count rates serve the group
view and the corresponding telluric panels. Each standard supplies one response
script containing the multiplier and modified Vega for all its science groups.
An identical Vega wavelength vector uses the multiplier's copy. Distinct grids
remain separate. Small scripts hold the figure settings and saved measurements.
The loader caches scripts by relative URL within a page. Classic script tags work under
`file://` without a web server, cross-origin fetch or a local JSON request. All
links are relative. The pinned Plotly Python wheel supplies the browser bundle and
MIT license. The standalone HTML needs the rest of the QA directory.

Data scripts encode native wavelength, flux and formal uncertainty as little-endian
binary64 and masks as 16-bit patterns in base64. The browser derives S/N from the
same sample. Hover values come from these arrays, independently of rendering precision.
WebGL draws the native lines where available, with SVG as a fallback. Small
exposure, continuum and contrast series use SVG. Once more than two WebGL figures
are active, the page releases offscreen plots outside the preload margin. Returning
to the plot restores its axes, traces and visibility. A gap separates
nonfinite values, flagged pixels, invalid uncertainties and steps larger than twice
the median positive absolute wavelength step in each spectrum. Isolated valid
samples have point markers. Display arrays include separators. Saved arrays are
unchanged. The full finite wavelength extent includes masked ends.

**Initial limits.** Pool the native samples for the plotted flux axis. The merged
viewer uses the merge alone. The absolute comparison uses all corrected orders and
the merge together in erg s⁻¹ cm⁻² Å⁻¹. Each valid sample contributes once per
plotted spectrum. Keep zero mask, finite wavelength, flux and error, and positive
error. Select wavelengths strictly inside the existing J3/Kgas ATRAN >0.90 intervals
when they contain at least 100 valid samples and at least 10% of the valid set.
With insufficient or unknown coverage, use all valid samples. A low S/N or negative
flux never disqualifies a sample. The selection describes a reference atmosphere.

Use the 0.1st and 99.5th percentiles with linear interpolation and add 12% of their
separation at each end. Keep both percentile ranks at least one sample in from the
ends to resist isolated spikes in shorter arrays. With fewer than 20 samples, pad
the selected extrema instead. For a constant or nearly constant level (span ≤10⁻¹²
times the largest absolute endpoint), pad by 12% of that absolute level, using one
as the scale at zero. An empty selection gives an empty panel labeled “No valid
samples” with limits −1 to 1. Broad or asymmetric distributions use the same rule.
The uncertainty panel starts at zero and uses its own padded upper limit from the
same selection. The S/N panel uses all valid ratios.

The annotations count valid samples below and above the default flux limits.
**Full range** includes all valid extrema with 4% padding. **Reset** returns to
the original wavelength and flux ranges. Zoom and pan operate on the shared
wavelength axis and the selected vertical axis. The uncertainty panel is optional.
Click to toggle an order or the merge, or Shift-click to isolate a trace. Selecting
a shaded overlap isolates the pair and merge with local flux limits. **Largest
mismatch** uses the largest absolute measured median difference. The static detail
panel retains its own scale and ±1σ bands.

**Combined and telluric orders.** All panels within either figure share one vacuum
wavelength axis and have independent vertical axes. Use the order menu or Shift-click
a numbered button to isolate an order and expand its wavelength interval. Click
buttons to combine orders. Full range retains the selection. Reset restores the
defaults. A vertical guide marks the hovered sample. The native grids can differ
between products. The guide does not imply a common pixel index.

The combination panel and corrected science panel divide each order by the median
of its unmasked finite flux with finite uncertainty, preserving signed values. A zero
or unavailable median leaves the normalized trace blank. The S/N panels use the native
flux and positive formal error. The combination heading gives the scaling order.
The expandable list uses recorded multipliers from FITS history, falling back to
combination QA. Individual extractions stay in the gallery.

The standard and modified Vega divide by their own positive, finite, unmasked
per-order medians. Both show positive samples. A model has no measured uncertainty.
The multiplier is the saved correction in erg cm⁻² Å⁻¹ DN⁻¹, including valid filled
values. Both the model and the multiplier use finite wavelength and flux and zero
mask without requiring positive uncertainty. The optional uncorrected overlay uses
the combined science spectrum with its own median normalization. Native hover reports
combined count rate in DN/s, Vega and corrected flux density in erg s⁻¹ cm⁻² Å⁻¹,
and error and S/N when available. No shifts or corrections are fitted in the viewer.

For normalized flux and multiplier axes use the high-transmission coverage test
and padded percentiles above, independently per panel. The standard and model
share a normalized axis. Normalized limits include at least −0.02 through 1.02
to retain absorption to zero and the median level. The optional uncorrected overlay
contributes to full range only. All valid S/N extrema remain in view. The PNGs
use the same default limits and count samples outside them.

**Exposure quality.** Nine SVG panels use matched date axes including the UTC day.
The range covers the first through last start with 9% padding or 30 seconds per side,
whichever is larger. All measured values, including extreme scales, determine the
vertical ranges. Hover for the raw file, UTC, integration, geometry, advisories
and measurement. Select a point or exposure number to outline the corresponding
measurements and link to its gallery entry. The selector includes untimed records.
Empty panels explicitly report missing measurements. Narrow screens use a single
column when the viewer initializes.

**Continuum modulation.** The corrected orders use the physical flux policy above.
The residual and contrast panels include zero and every measured extremum with
9% padding. Select an order across all three panels. The wavelength, fractional
position and order-number axes zoom independently. The continuum, profiles, saved
stack and dispersion can be toggled. The median, band, bin counts, contrast and
experimental advisory always describe the original group. Unmeasured bins and
contrasts remain absent. The scientific definitions appear below.

**Export PNG** snapshots the plot at twice its displayed dimensions, preserving
the current limits, visible traces, panel layout and axis units. A detached canvas
adds the target, mode, stage and the available observation details from the viewer
heading. These include date, exposure count, total integration time, mean airmass
and merged median S/N. The color key follows the visible traces and selected
orders. Exposure exports retain the geometry key and selected point outlines.
Hover labels, the transient wavelength guide and HTML controls are excluded. Export leaves the
live plot and report files unchanged. The **PNG** and optional **Full-range PNG**
links open the standalone Matplotlib views, independent of the interactive controls.

**Currency and portability.** A successful `shuckit` builds the views. Use
`shuck qa FILE.shuck --refresh-plots` on older nights. It updates the current PNGs,
reuses current measurements and generates missing or outdated scientific diagnostics.
Plain `shuck qa FILE.shuck` selects saved artifacts
without calculating diagnostics. Display signatures include source names, sizes,
nanosecond timestamps, SHA-256 content digests, observation metadata, diagnostic
context, transmission-window digest and versioned display settings. The absolute, continuum and exposure
PNGs carry both the scientific `Shuck-QA` signature from the JSON and a separate
`Shuck-Display` signature for the rendering. Interactive
signatures add the viewer version, asset digests and dependency version. The
generator checks the script contents and associated HTML. The PNG remains the
fallback for missing, unsupported, stale or disabled interactive views.

Rerun the report command after changing the saved products. An already open or
copied HTML page cannot check FITS currency. A copied QA directory contains native
science data. Some browser policies block local scripts or graphics acceleration.
SVG can be slower on long spectra. Dense blends can obscure individual traces until
zoomed, and formal errors omit systematic uncertainties. The atlas and percentile
limits can still exclude real features. Check the full range before interpreting
an apparent cutoff. [Validation and timing](VALIDATION_PLAN.md#spectral-viewer-validation)

## Deliberately unsupported in v0.1

Other iSHELL modes, A-B source extraction, extended sources, multiple apertures, thermal-mode sky
wavecals, adaptive extraction parameters, xcombspec shifting/pruning/shape correction, xtellcor
residual shift fitting, xcleanspec, and interactive intervention in numerical reduction.

### Scientific quality assessment

`shuckit` generates these diagnostics after the numerical stages. For an archive, run
`shuck qa FILE.shuck --refresh-plots`. The night overview links to concerns on group
pages. Each concern gives the affected spectrum or exposure, units, value, rule,
interpretation and diagnostic link. Exposure concerns also link to the gallery entry.
A dash denotes an unavailable measurement. The diagnostics support observer review.
They never change a spectrum, its weights, or its membership.

**Exposure measurements.** Each point uses the recorded UTC start, including the
date. Missing times omit a point from the figure and remain explicit in the JSON.
Extracted S/N is the median of per-order medians of flux divided by its formal error.
Use zero mask, finite wavelength, flux and uncertainty, and positive uncertainty.
The invalid percentage counts the complement across all saved order samples.
Background is the median of the per-order median sky at the trace (DN/s). FWHM,
aperture position and trace RMS are equal-order medians in arcseconds. Group profile
and trace fits can give identical values for several exposures. Slit displacement
uses the measured midpoint of the two edges relative to the nominal slit midpoint.
Marker shape distinguishes measured, fallback, fixed-window and unknown geometry.
Only measured geometry supplies a displacement. The combination scale is the
actual multiplicative factor used by the reduction. Legacy extraction QA can
supply saved order summaries where FITS columns are missing. The gallery retains
its original failed-column definition based on nonfinite flux.

**Absolute flux and overlaps.** The full panel shows the valid corrected orders and
the saved merged spectrum in erg s⁻¹ cm⁻² Å⁻¹ versus vacuum wavelength in µm.
The middle panel expands the overlap with the largest absolute median mismatch. Its
bands give the formal single-sample errors. Display limits use robust flux percentiles.
The measurements apply a fixed high-transmission selection derived from Spextool's
R=60,000 ATRAN atlas, linearly interpolated transmission >0.90. It is a wavelength
selection for this diagnostic. It does not estimate the night's transmission.

For each consecutive pair, sample the higher-numbered order on the native wavelength
grid of the lower-numbered order. Linear interpolation requires two valid, selected
adjacent native samples (one for an exact match). Exclude extrapolation, nonmonotonic
grids, missing brackets and steps larger than twice the median sampling. For weights
(1-t,t), the interpolated variance is ((1-t)^2 σ_1^2 + t^2 σ_2^2). Require at
least eight comparison samples, median S/N ≥3 on each side, and at least eight
positive interpolated denominators. The signed mismatch is the median of
`100 × (lower-order flux / interpolated higher-order flux − 1)`. The spectrum
summary takes the median absolute pair mismatch. Each sample and each pair have
equal weight at their respective stages to limit the influence of line cores,
throughput and unusually small formal errors. The JSON gives counts, geometric
ranges and the typical first-order propagated ratio error per pixel. Neighboring
resampled points and shared calibrations can be correlated. A cross below the
measured points indicates an unavailable pair.

**Order-scale modulation.** Divide the native array of each corrected order into 20
near-equal contiguous pixel bins, independently for unequal-length orders. Within
each bin use the same validity and atmospheric selection. Require four samples and
median signed S/N ≥3 before taking the median flux. An order with at least ten
populated bins supplies a continuum anchor, the median bin flux at the order's
median wavelength. Estimate a local slope from a finite difference of log anchors
versus wavelength, centered internally and one-sided at the ends. Divide by the
exponential slope within the order, then by the median detrended bin. This removes
one gray level per order and approximates the broad spectral slope. Gray flux
offsets remain visible in the absolute-flux comparison.

The median normalized profile across orders is the stack. Each phase bin needs
three orders and at least half the anchored orders. The figure shows individual
profiles, the median and the 16th–84th percentile dispersion. **Contrast** is
`100 × (mean central level / mean edge level − 1)`, with the central 20% and
the equally weighted blue and red outer 20% means. Each of these three regions
requires at least two measured bins. **Span** is 100 times the maximum minus
minimum normalized stack level and requires all 20 bins. **Coherence** is the
fraction of measurable per-order contrasts with the stack sign. The signed contrast
identifies depressed or enhanced order centers. Broad features, residual atmospheric
lines and heavily masked orders can still affect the estimate. No stellar spectrum
enters the continuum calculation.

**Telluric suitability.** The science page gives combined science, combined
standard and corrected S/N using the same valid-pixel, equal-order statistic,
with legacy QA fallback for combined spectra. The signed airmass difference is
standard minus science. The time separation uses mean exposure starts in UTC.
The angular separation uses the recorded telescope pointings, requiring parseable
sexagesimal coordinates for every member and consistency to within one arcminute
of the first pointing on each side. The result describes the two directions on
sky. The standard page gives adopted B, V, RV, slit width, IP coefficients, Vega
shift and model resource provenance where recorded. Human-entered spectral types
and provisional parameters can appear in the linked observer notes. Formal S/N
excludes systematic errors in the stellar model or transmission.

| Review indication | Decision and scientific basis |
| --- | --- |
| Low extracted S/N | Below one third of the median of at least three other exposures at the same integration in that group. This selects a large relative loss under comparable exposure settings. |
| Extreme combination scale | Factor outside [⅓, 3]. The scaling order required a greater than threefold adjustment in either direction. Inspect source acquisition and throughput. |
| Low standard S/N | Combined standard S/N <20. A multiplicative correction then carries a typical formal noise contribution of at least about 5% per sample. |
| Airmass difference | Absolute difference >0.1, the existing pipeline review criterion for unequal atmospheric columns. Elapsed time and angular distance provide context. |
| Coherent modulation (experimental) | Absolute contrast ≥5%, at least eight measured orders, and at least 80% with the stack sign. This targets repeated multi-percent curvature while limiting triggers from isolated bands or weak/noisy orders. |

Span, overlap disagreement and residual telluric correlations have no calibrated
general-purpose warning threshold. Span and mismatch are displayed as measurements.
The validation found that standard noise and stellar lines confound residual
atmospheric correlations.
[Validation and limitations](VALIDATION_PLAN.md#scientific-qa-validation)

The JSON records the estimator version, definitions, settings, group context, input
paths relative to QA, file sizes, nanosecond modification times and the transmission
mask digest where applicable. Scientific PNGs and their sidecars share an input
signature. Plain `shuck qa` only selects matching pairs. Rerun with
`--refresh-plots` after changing the plan or saved inputs. These signatures
detect ordinary file changes and do not authenticate file contents.
