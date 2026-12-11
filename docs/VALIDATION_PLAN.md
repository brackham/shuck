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

## Scientific QA validation

The measurements below use saved Shuck FITS, the recorded group membership and the
two-mode high-transmission windows. The original 260427 reference-window run and
the revised on-slit production run have different K2-3 membership. Their comparison
includes the observer's exclusion of 00014. The real-data sample comprises nine
distinct night/target/mode combinations, five with paired reductions.

| Reduction | Target | Mode | Signed contrast (%) | Span (%) | Overlap (%) | Standard S/N | Corrected S/N | Advisory or experimental concern |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 260406 | TOI-3884 | J3 | −0.56 | 2.17 | 0.68 | 86.3 | 67.6 | Airmass |
| 260406 | TOI-3884 | Kgas | −0.79 | 1.53 | 0.49 | 109.2 | 88.8 | — |
| 260406 | WASP-107 | J3 | +0.91 | 2.36 | 1.21 | 86.3 | 54.7 | — |
| 260406 | WASP-107 | Kgas | −0.09 | 1.02 | 0.43 | 109.2 | 65.4 | — |
| 260427 reference | K2-198 | J3 | +1.61 | 6.25 | 6.09 | 10.4 | 10.1 | Standard noise, airmass |
| 260427 reference | K2-198 | Kgas | +1.01 | 2.95 | 0.46 | 88.5 | 59.4 | — |
| 260427 reference | K2-3 | Kgas | +1.29 | 2.04 | 0.42 | 88.5 | 67.5 | Exposure 00014 S/N and scale |
| 260427 reference | WASP-80 | J3 | +1.96 | 4.54 | 1.70 | 113.4 | 39.4 | Airmass |
| 260427 reference | WASP-80 | Kgas | −8.27 | 13.40 | 3.30 | 96.0 | 47.3 | Coherent modulation, airmass |
| 260427 production | K2-198 | J3 | +1.93 | 7.42 | 6.24 | 9.5 | 9.1 | Standard noise, airmass |
| 260427 production | K2-198 | Kgas | +0.98 | 2.79 | 0.51 | 85.2 | 56.0 | — |
| 260427 production | K2-3 | Kgas | +1.34 | 2.16 | 0.41 | 85.2 | 64.6 | — |
| 260427 production | WASP-80 | J3 | +1.87 | 4.63 | 1.82 | 108.6 | 35.9 | Airmass |
| 260427 production | WASP-80 | Kgas | −1.50 | 4.00 | 0.89 | 92.8 | 34.1 | Airmass |

Twenty-seven adjacent pairs provided a measurement in each spectrum, out of 27 in
Kgas and 30 in J3. A dash in the concern column denotes no triggered rule. All 28
archived WASP-80 Kgas orders had negative contrasts. Only 21 of 28 did in production.
The original issue #11 calculation, replayed on the same WASP-80 files, gives
−8.449% / −1.466% contrast, 13.959% / 4.000% span and 3.301% / 0.887% overlap.
That estimator used positive pixels, accepted sparsely populated bins and pooled
the outer bins. Report QA retains signed pixels, adds bin occupancy, S/N and
order-coverage requirements, and gives the two ends equal weight. The small
changes in amplitude preserve the scientific interpretation. The pairing alone
does not establish the cause of an artifact on another target.

Archived K2-3 exposure 00014 had median masked S/N 0.0913, against 31.47 for
other 119.5445 s exposures, with combination scale 13.911. Its invalid fraction
was 19.17%, comparable to other members. Missing columns alone would have missed
the acquisition problem. Production used 14 exposures and generated neither
exposure advisory. In K2-198 J3, standard and corrected S/N are both about ten.
The elevated overlap disagreement merits direct inspection. Its amplitude alone
does not separate a scale error from a noisy standard. The K2-198 stack signs split
almost evenly. WASP-80 J3 and Kgas retain standard-minus-science airmass differences
of +0.211 and +0.368, at separations of 57 and 127 minutes. TOI-3884 J3 also
warrants review at −0.2305 airmass and 116 minutes.

### Controlled spectra

The deterministic generator in `tests/unit/test_scientific_qa.py` samples 18
overlapping orders on each of two wavelength grids. It includes an exponential
continuum slope, a broad absorption band, 60 fixed-wavelength narrow lines,
absorption in the excluded ATRAN windows, 9% random flags, and a contiguous
missing interval. For the sensitivity study use seeds 0–19, S/N 8, 30 and 120,
and both modes (120 realizations per scenario). Fractional multiplicative errors
vary as a cosine over native order phase. The additive error has the same phase
and constant absolute amplitude on the sloped spectrum.

| Injected pattern | Triggered / tested | Range of median recovered contrasts across mode and S/N |
| --- | ---: | ---: |
| Noise and astrophysical features only | 0 / 120 | −0.03% to +0.17% |
| 1.5% multiplicative amplitude | 0 / 120 | −2.40% to −2.03% |
| 3.5% multiplicative amplitude | 97 / 120 | −5.60% to −5.03% |
| 6% multiplicative amplitude | 120 / 120 | −9.48% to −9.36% |
| Additive amplitude 0.045, continuum near unity | 120 / 120 | −10.23% to −9.59% |

The intermediate amplitude triggered 24/40 times at S/N 8, 34/40 at 30 and
39/40 at 120. Near the decision boundary, both measured contrast and sign
agreement matter. A separate alternating ±5% gray-scale test recovered about
10% overlap mismatch without a modulation warning. A fully masked edge gives
unavailable contrast and span. Low-signal overlaps give unavailable disagreement.
These results quantify the rule on these simulated families. Other stellar types,
correlated noise, transmission states and phase patterns need independent tests.

### Residual telluric investigation

We high-pass filtered log corrected flux, log correction multiplier and log
atlas transmission with a 41-pixel running median per order. Interpolation filled
masked samples for the filter only. Rank correlations used common valid positive
samples with model transmission >0.3. We summarized the Spearman coefficients
by their median across orders and repeated the template comparison at offsets
of ±2 native samples. The production K2-198 J3 coefficients were +0.861 against
the multiplier and +0.016 against transmission. The latter ranged from −0.042
to +0.091 across the central 80% of orders. The corresponding WASP-80 template
coefficients were −0.018 in J3 and −0.183 in Kgas. The Kgas value ranged from
−0.123 to −0.193 in the two shifted comparisons.

In 30 synthetic log-flux trials per condition, noisy standard division gave
median multiplier correlation +0.70 with essentially zero template correlation.
An increase in optical depth from either airmass or changing absorber abundance
gave template correlation +0.60. Placing intrinsic absorption at atmospheric
lines gave +0.48, a two-pixel registration offset gave +0.19, and injecting
a line mismatch in the standard model gave −0.46. The coincident-line and
mismatch cases deliberately test degeneracy. They do not model any specific
star. The multiplier shares the standard noise with the corrected flux. The
fixed atmospheric atlas also omits time-variable line depths. These effects
preclude a generally interpretable contamination flag on the present evidence.
The reports expose the observable quantities and the adopted model instead.

Run the private saved-product regression with `SHUCK_QA_VALIDATION_NIGHT` set
to the 260427 directory containing `spextool_reference/`. The independent
260406 extraction regression uses `SHUCK_REFERENCE_DATA` as above. The latter
matches all six saved array columns exactly across five exposures, 149 orders and
154,094 order samples. Validation of scientific QA on 260428 and attribution
of individual residual lines are follow-up work.
