# Numerical validation plan

## Principle

A visually reasonable final spectrum is not sufficient. Each major Python stage should be compared
against the corresponding SpeXTool 5.0.3 product for the same raw data and choices.

## Local reference-data layout

Full-resolution raw and SpeXTool products remain outside Git. Point to them with:

```bash
export SHUCK_REFERENCE_DATA=/path/to/shuck-reference/260406
```

The pipeline loads its pinned Spextool 5.0.3 calibration/reference assets from the installed
`shuck` package. The separate Spextool tree used to inspect upstream IDL behavior is a read-only
developer reference, not a runtime requirement.

Suggested private layout:

```text
$SHUCK_REFERENCE_DATA/
  raw/
  spextool_cal/
  spextool_proc/
  manifests/
```

Regression tests should skip with an explicit message when the environment variable is unavailable.

## Comparison sequence

1. Raw MEF reading and detector-corrected image/variance/mask.
2. Master darks for representative exposure configurations.
3. J3 and Kgas normalized flats.
4. J3 and Kgas 1DXD wavelength solutions and 2-D rectification products.
5. One representative J3 extracted science exposure.
6. One representative Kgas extracted science exposure.
7. Representative extracted A0V exposures.
8. J3 and Kgas combined science/standard spectra.
9. J3 and Kgas telluric correction spectra and corrected science spectra.
10. J3 and Kgas merged spectra.

For every regression, report shape compatibility, finite/masked-pixel agreement, absolute and relative
residual statistics, and scientifically relevant fit metrics. Do not choose final tolerances until the
first independent Python implementation has been compared and discrepancies understood.

## Known reference caveat

Do not make a regression test reproduce known manual bookkeeping errors in the existing Kgas A0V
reduction. The target is SpeXTool's numerical algorithm applied to the correct raw-frame/dark
associations, not an accidental duplicate or incorrect association.


## Illuminated-slit background validation

Run `pytest -m regression tests/regression/test_background_reference.py` with
`SHUCK_REFERENCE_DATA` pointing to the reviewed 260406 archive (`260406.shuck`, `raw/`, `proc/`).
It rebuilds the TOI-3884 J3 and Kgas group traces and extractions from raw inputs under the
omitted-key default and compares flux, wavelength, uncertainty, trace, background and mask to the
archived Shuck products. Independent IDL products provide a separate scientific comparison.

Evaluate `on_slit` against known truth in detector injections and off-target skies. Measure signed
edge error, continuum and equivalent-width recovery, normalized residual scatter, fallback and
false-measurement rates. Include aligned slits, both signs of displacement, weak illumination,
gradients, source wings and bad pixels. Validate the wide-search veto on held-out scenes. For
real science compare absolute orders, overlaps and merged contrast at common high-transmission
wavelengths. Report throughput, usable coverage, formal uncertainties and control-target effects.
An IDL residual alone cannot determine whether a change in background estimation is physical.
Keep the reference method as default pending independent bright-sky nights and validation of
the fallback regime. The independent end-to-end 260427 SpeXTool comparison remains unavailable.

The issue 11 validation found that WASP-80 Kgas center-to-edge order contrast changed from
−8.45% to −1.47%, and median absolute adjacent-order disagreement from 3.30% to 0.89%.
K2-3 and K2-198 Kgas order contrasts changed by less than 0.04 percentage point. Both
controls used reported reference-window fallbacks. Injections on five real blank skies
recovered median line equivalent widths of 88–90% (reference) and 101–105% (on slit).
These medians do not bound the error on a single real stellar line.

For aligned, bright, in-range held-out detector simulations, and for their shifted
counterparts, assess median continuum/integrated bias against 2%, median equivalent-width bias
against 3%, and robust normalized-error scatter against 0.8–1.2. Test fallback cases
separately. The 79 held-out faint-sky fallbacks reached a 95th-percentile absolute continuum
bias of 5.4%. Two weak J3 exposures produced false large shifts in a prototype wide search.
The final veto requires support across at least a third of all tiles and residual scatter
within one spatial row. Real data with intermediate contrast remain important for assessing
both missed displacements and false detections.
