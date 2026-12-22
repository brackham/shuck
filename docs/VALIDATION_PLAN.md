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

## Setup classification

Run `pytest -m regression tests/regression/test_setup_reference.py` with
`SHUCK_REFERENCE_DATA` pointing to the reviewed 260406 directory, alongside 260427
and 260428. Each night needs its raw files, control file and override TOML. The test
builds a temporary night with links to the raw files and copies the reviewed rules
there. It compares the first plan, an unchanged-template rerun and a reviewed rerun.
No reduction runs. See the [classification policy](CONTROL_FILE_SPEC.md#observing-role-and-object-identity).

### Evidence from the inventories

The [IRTF iSHELL observing manual](https://irtfweb.ifa.hawaii.edu/~ishell/iSHELL_observing_manual_20210827.pdf)
describes the flat and ThAr macros (§4.5), separate target and standard observations,
and Mirror darks (§7). The keyword interpretation below comes from inspecting all
657 FITS headers and the reviewed plans. The manual describes the observing procedure
without guaranteeing that a recorded role or name is current.

- `DATATYPE` was the only explicit role field. `DTYPE_ID` is a counter, with values shared
  between roles. The image extensions supplied no additional role evidence.
- `OBJECT`, `TCS_OBJ` and the pointing label `LS_NAME` identify objects. Even matching
  names can be stale. `IRAFNAME` matched the disk filename throughout, including six
  HD_106965 standard exposures named K2-3 on 260427. On 260406 twelve TOI3884 exposures
  used the filename label `fname`, and three files labeled TOI3884 recorded HD_106965.
  The observer kept the HIP190367 header spelling despite a catalog discrepancy.
- `XDTILT` identifies the mode and `BEAM` identifies the nod position. Both target roles
  occurred in J3 and Kgas and on both beams. The dark sequences used Mirror with J1
  and a dark filename. Five 260427 flats retained K2-3 with the QTH lamp on. On 260428
  the B-beam arc 00062 retained HIP190367 with `DATATYPE=calibration`, the arc filename,
  `ARG_LAMP=Off` and the arc stage in. Both the automatic and reviewed plans kept it
  as `arc_off`.

### Replay against the reviewed plans

The comparison uses the setup code at `e7e8d22` and the revised setup on the same inventories.
The policy used 260406 and 260427 for development. The independent 260428 replay followed
rule selection. Counts use active A exposures in each reviewed plan. The separate exclusions
are TOI3884 file 00030 on 260406 and K2-3 file 00014 on 260427. Neither exclusion is inferred.
Role/identity notes include mixed-group conflicts and filename discrepancies, excluding beam,
association, incomplete calibration and override-application messages.

| Night | Files | First draft correct science / standard (both versions) | First draft wrong / unresolved (both) | Incorrect TOML rules before → after | Role/identity notes before → after | Role edits to generated TOML before → after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 260406 | 220 | 26 / 6 | 8 / 0 | 0 → 0 | 4 → 3 | 0 → 1 |
| 260427 | 255 | 46 / 29 | 0 / 0 | 1 → 0 | 3 → 2 | 1 → 0 |
| 260428 | 182 | 13 / 11 | 0 / 0 | 1 → 0 | 2 → 1 | 1 → 0 |

Role edits count object rules to add, change or delete to recover the reviewed science
and standard roles. This excludes quality cuts, stellar metadata and telluric pairings.
The old code wrote active rules that first took effect on the next invocation.

| Night | Correct science on unedited rerun | Correct standards before → after | Wrong roles before → after | Correct science / standard with reviewed rules |
| --- | ---: | ---: | ---: | ---: |
| 260406 | 26 | 14 → 6 | 0 → 8 | 26 / 14 |
| 260427 | 46 | 13 → 29 | 16 → 0 | 46 / 29 |
| 260428 | 13 | 8 → 11 | 3 → 0 | 13 / 11 |

On 260406 eight reviewed Kgas standards had `DATATYPE=target`. Other exposures of
HD_106965 had `DATATYPE=standard`. The old HD guess happened to agree with the observer.
The new draft flags one mixed label, splits the two roles and leaves their same-label
pairing blank. The existing object rule resolves all eight. The reviewed plan still
contains three stellar parameter placeholders. It lists nine TOI3884 J3 exposures,
while the archived combined FITS history uses three, omitting six early acquisitions.
The table measures the reviewed setup plan.

On 260427 and 260428 the old unedited rerun turned HIP190367 into science. The new
draft and rerun agree. Multiple standards leave 47 and 9 draft science rows respectively
without a unique telluric assignment (46 and 9 after exclusions). Stellar values and
the observer's group assignments still come from the reviewed rules.

All reviewed data rows, standard tables, calibration and dark groups, combination memberships
and associations matched. The three inventories contain 42, 75 and 24 ignored target B
beams, 3, 2 and 2 complete calibration sets and 12, 9 and 12 dark groups, respectively.
The isolated flat 00105 on 260406 remains outside a complete set. The 260427 archive
retains 00014 and also matches when replayed with its own rules. In this historical
comparison setup wrote `spextool` for every night. The production 260427 and 260428
plans separately selected `on_slit`. The [persistence replay](#persistent-background-selection)
below includes that choice.

## Setup summaries

Use the [private setup replay](#setup-classification) to check group membership, candidate
lists, cuts, coverage of the original notes and unchanged-template reruns. The synthetic
tests in `tests/unit/test_setup_summary.py` exercise missing metadata, date changes, gaps,
mixed settings, override precedence, CLI outputs and immutability without private data.
The summary uses [these visit rules](CONTROL_FILE_SPEC.md#visits-exposures-and-times).

The development nights show why ITIME alone is a poor visit boundary. On 260427 the first
K2-3 Kgas visit has ten 59.7722 s frames followed by twenty 119.5445 s frames at the same
pointing label. HD_106965 changes both ITIME and NDR. Keeping configurations together lets
the observer see the integration and dark choices for each visit. Within otherwise
continuous runs the time left between frames after the preceding integration reached
about 217 s on K2-3 and 278 s early in HIP190367 J3. The 300 s display threshold separates
the longer interruptions of 390 s on TOI3884 J3 (260406) and 685 s later on HIP190367 J3
(260427). Neither gap changes the combination ID. This threshold has no calibration or
extraction significance.

### Three-night comparison

Replay `shuck setup NIGHT --write-log` from the merged classification baseline
(`5b12d7c`) and this implementation in separate fresh temporary layouts. Link only raw
FITS inputs, copy the original TOML for reviewed cases and omit it for automatic cases.
The times are wall-clock medians of three runs per version and case on the same machine,
alternating order between pairs. They include the log and all setup writes, excluding
Python imports, fixture preparation, preflight and verification. I/O varies between runs.
These measurements do not establish a speed change.

| Night | Rules | Original notes | Concerns | Decisions (blocking) | Info | Blocks | Products | CSV bytes | Markdown bytes | Seconds before → after |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 260406 | Automatic | 46 | 15 | 3 (2) | 12 | 9 | 5 | 219968 | 10571 | 3.63 → 4.42 |
| 260406 | Reviewed | 47 | 14 | 1 (1) | 13 | 8 | 4 | 219966 | 9966 | 4.91 → 4.14 |
| 260427 | Automatic | 124 | 21 | 8 (5) | 13 | 11 | 5 | 255179 | 12014 | 3.09 → 3.06 |
| 260427 | Reviewed | 127 | 22 | 0 (0) | 22 | 11 | 5 | 255061 | 12065 | 4.76 → 4.36 |
| 260428 | Automatic | 34 | 11 | 4 (3) | 7 | 6 | 3 | 180984 | 8205 | 2.30 → 2.34 |
| 260428 | Reviewed | 40 | 12 | 0 (0) | 12 | 6 | 3 | 180940 | 8241 | 2.54 → 2.57 |

Original counts include every setup review line, including a few messages already grouped
by identity. Concerns equal decisions plus information, including a routine B summary per
affected visit. The terminal and Markdown roll those B counts up for the night. Decisions
include advisory checks of candidate stellar data. Blocking counts use full `shuckit`
requirements. One missing-metadata decision can correspond to three validation errors.

- **260406.** The draft shows HD_106965 in both roles and nine active same-label science
  assignments requiring review. The object rule restores the intended standard role, and
  the file rule excludes 00030. One remaining decision covers three missing stellar
  values. The isolated flat 00105 remains incomplete.
- **260427.** The old terminal count rose from 124 to 127 after review. The new draft
  groups 47 unresolved rows into five choices and identifies three stars needing values
  if selected. Reviewed rules resolve all five groups and exclude 00014. The K2-3 active
  count drops from 15 to 14 and its planned integration from 1494.306 to 1374.7615 s.
  The two HIP190367 J3 visits contribute 9 and 2 active files to one standard group.
- **260428, held out until the report design was fixed.** HATP12 appears in J3 and Kgas,
  HD129653 in Kgas and J3, then WASP-80 and HIP190367 in J3. The two J3 science groups
  need decisions for seven and two A files. HATP12 Kgas uses HD129653 automatically,
  making its parameters required. The reviewed J3 choices are HD129653 and HIP190367
  respectively. C01 and C02 are complete. Three of twelve dark groups are used (D10–D12).
  Arc-off 00062.b retains `OBJECT=HIP190367` and appears in C02 with its lamp evidence.

All six replays matched the baseline CSV and control settings and tables byte for byte
after excluding control comments. Every original message appears verbatim in JSON with
exactly one concern reference (418 messages across the six plans). Reruns reproduced
both reports byte for byte. Expanding the Markdown filename keys recovered the ordered
visit members for every night. Independent sums from the CSV matched all recorded and
planned totals exactly. The largest absolute difference in mean airmass was 2.22 × 10⁻¹⁶.
Source file sizes and modification times were unchanged. No numerical reduction was run.

The Markdown alone identifies the mixed roles, candidate IDs, group assignments and
exact file keys needed to draft overrides. It cannot establish which exposure failed
scientifically, whether a label is a catalog alias, or whether an adopted velocity
is measured. Consult the CSV for individual pointing changes (e.g. around K2-3 file
00014), the observing notes and saved QA for quality cuts, and the TOML comments for
stellar assumptions.

## Telluric matching in setup

The [matching policy](CONTROL_FILE_SPEC.md#telluric-matching) supersedes the assignment
behavior in the historical classification and summary replays above. The comparison
uses merged PR #20 (`833e746`) as the baseline. Run only setup and saved-product tests
against these private data. Set `SHUCK_REFERENCE_DATA` to the reviewed 260406 night
with the two other nights alongside it and `SHUCK_QA_VALIDATION_NIGHT` to 260427.

```bash
pytest -m regression tests/regression/test_setup_reference.py tests/regression/test_saved_qa_reference.py
```

For each version use a fresh temporary night, symlink individual raw FITS files, copy
the night TOML for reviewed cases and omit it for drafts. Run setup with `--write-log`.
The table gives group decisions and median seconds for three alternating pairs, including
setup output writes and excluding interpreter startup, fixture creation and validation.
Explicit assignments are counted separately from inference. Pairs count compatible
science–standard combinations, including one same-label identity check on 260406.

| Night | Rules | Science | Pairs | Automatic before → after | Blank before → after | Explicit kept | Recommendations agreeing | All open decisions before → after | Seconds before → after |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 260406 | Draft | 5 | 5 | 4 → 1 | 1 → 4 | 0 | 4/4 | 3 → 6 | 1.438 → 1.531 |
| 260406 | Reviewed | 4 | 4 | 4 → 2 | 0 → 2 | 0 | 4/4 | 1 → 3 | 1.448 → 1.521 |
| 260427 | Draft | 5 | 13 | 0 → 2 | 5 → 3 | 0 | 5/5 | 8 → 6 | 1.783 → 1.875 |
| 260427 | Reviewed | 5 | 13 | 0 → 0 | 0 → 0 | 5 | 5/5 | 0 → 0 | 1.780 → 1.873 |
| 260428 | Draft | 3 | 5 | 1 → 1 | 2 → 2 | 0 | 3/3 | 4 → 4 | 1.172 → 1.230 |
| 260428 | Reviewed | 3 | 5 | 0 → 0 | 0 → 0 | 3 | 3/3 | 0 → 0 | 1.197 → 1.227 |

With reviewed membership, before applying explicit telluric choices, setup resolves
three of seven multiple-candidate groups, up from zero. It now withholds three of five
sole matches. Both policies therefore resolve five of twelve, with different risks.
Across fresh drafts, open association decisions rise from eight to nine, including
the spurious mixed-role science group. Fix roles before acting on those counts.
There were no conflicting visit winners or disagreements with reviewed IDs. Manual
choices alone cannot establish the quality of the corrected spectra.

- **260406.** The draft withholds the same-label pairing. The existing rules restore
  eight HD_106965 standards and exclude 00030. The two standards then serve two
  science groups each. TOI3884 Kgas and WASP107 J3 pass. TOI3884 J3 and WASP107 Kgas
  now require confirmation at 152 and 157 minutes. Neither had an explicit rule.
  Adding those two associations in the temporary TOML reproduces the reviewed plan.
  HD_106965 still lacks B, V and RV, one decision across both modes.
- **260427.** HD_106965 wins both K2 Kgas comparisons. Their airmass offsets after
  cuts are −0.035 and −0.018, at 52 and 40 minutes. The K2_198 J3 and both WASP-80
  choices require review. The two HIP190367 J3 visits contribute nine and two
  exposures. The closer WASP-80 comparison (29 min, +0.137) misses the earlier
  contribution (63 min, +0.227). The combined values are 57 min and +0.211.
  Production and archived replays reproduce all associations, excluding and retaining
  K2-3 file 00014 respectively. The draft has three stellar decisions, one required
  and two conditional.
- **260428.** The policy and scoring implementation were fixed on 260406 and 260427
  before this replay. Previously recorded associations and QA were known. No
  thresholds or weights changed after evaluation. HAT-P-12 increases from 1.533 to
  1.779 in J3 and 1.877 to 2.225 in Kgas. HD129653 wins J3 (+0.338, 85 min) and is
  the only Kgas candidate (−0.211, 25 min). Both require review. HIP190367 wins
  WASP-80 J3 automatically (+0.084, 17 min, 10°). This exchanges a poor sole
  assignment for a better supported multiple-candidate one. Two stellar decisions
  remain in the draft. Reviewed values for HIP190367 include a provisional zero RV
  on both nights.

The six replays preserved calibration, dark, standard and membership tables and
byte-identical CSVs relative to the baseline. Rerunning setup with the generated
template or copied rules reproduced both summaries and the plan byte for byte.
The two production plans still select `on_slit` separately. Sizes and modification
times of 2,326 source and product files were unchanged. No reduction ran.

### Alternative policies and sensitivity

Airmass-first would prefer HIP190367 for both K2 Kgas groups despite 210 and 118
minutes and sky distances over 100°. It also prefers HD_106965 for WASP-80 Kgas
despite a 285-minute gap. Time alone happens to recover all twelve reviewed IDs,
including poor matches. Requiring superiority on all three metrics distinguishes
only four of seven multi-candidate cases. Hard windows alone give no ordering when
all candidates are poor. The adopted distance retains the ordering, with separate
absolute and relative checks for automatic use.

Vary one setting at a time, recomputing scores, eligibility for inference and visit
preferences. Halve or double each weight, omit the angular term, vary the airmass scale
to 0.05, 0.075 and 0.125, time to 45, 75 and 90 min, angle to 20° and 45°, lead to
0.125 and 0.5 and the trade-off fraction to 0.25 and 0.75. Scale changes also change
the matching windows. All 19 variants preserve all twelve recommendations. Halving
the airmass weight or doubling time weight swaps the two WASP-80 Kgas alternatives.
With reviewed membership, 45 min withholds TOI3884 Kgas, WASP107 J3 and K2-3 Kgas.
An airmass limit of 0.075 withholds WASP-80 J3 on 260428, and 0.05 also withholds
WASP107 J3. These close-to-limit matches merit inspection in variable conditions.
The uncorrected 260406 draft would also admit TOI3884 Kgas at 75 or 90 min.
Synthetic ties, weight reversals, incomplete metadata and opposing visit winners
exercise vetoes absent from these reviewed groups.

Integration weighting moves the reviewed K2-3 mean airmass from 1.467 to 1.497
and its mean start by 5.25 min. It does not measure throughput. For 16 matching
saved memberships, maximum absolute differences from QA were 2.23 × 10⁻¹⁶ or less
in signed airmass, 3.30 × 10⁻⁷ min in absolute time and 1.07 × 10⁻¹⁴ degrees in
sky distance. TOI3884 J3 on 260406 uses nine planned exposures (−0.489, 152 min).
The saved product uses only the late three (−0.2305, 116 min).

K2-198 J3 illustrates the main limitation. HD_121968 is closer in all three quantities
than HIP190367. The saved production standard and corrected S/N are 9.46 and 9.13.
The alternative standard has S/N 108.65 but a −0.460 airmass offset, 107-minute gap
and 100.7° separation. No alternate correction was computed. HIP190367 itself has
S/N 18.50 in the independent 260428 J3 product. See [scientific QA](#scientific-qa-validation)
for the estimators. Neither these measurements nor stellar parameters enter ranking.

## Standard catalog validation

Follow the [catalog policy](CONTROL_FILE_SPEC.md#standard-catalog-review). Unit
tests use synthetic VOTables through the real transport boundary. Run
`pytest tests/unit/test_setup_catalog.py` without a network or private data.
Check a moving star at +60° declination, conflicting pointings across visits,
repeated fields, alternate labels, an incorrect prefix, ambiguous Gaia sources,
missing measurements, timeouts, cache expiry, refresh and offline regeneration.
A name-only or ambiguous result must never produce adopted metadata.

For a private replay, use the three-night layout and regression commands above.
Create fresh temporary night directories, link individual raw files read-only
and copy the reviewed TOML into each. Set `XDG_CACHE_HOME` to a clean scratch
directory shared by the replays. From the parent of the temporary nights run
the following, saving a copy of each set of outputs between steps.

```bash
shuck setup 260427 --write-log
shuck setup 260427 --write-log --resolve-standards
shuck setup 260427 --write-log
```

Repeat for each draft and reviewed night. Compare the control, CSV, TOML and all
JSON fields outside `catalog`. Inspect each candidate, its timestamp and separations.
Recheck the 260406 confirmations only in a temporary copy. Inspect saved telluric
headers for historical B, V and RV. Do not use products to select an identity.

### Three-night results

The December 2026 VizieR replay used ASCC-2.5 V3, XHIP and Gaia DR3. Compare
the draft and reviewed decisions with [PR #21](#telluric-matching-in-setup).
All 657 data rows and every ranking, choice, calibration and grouping were
unchanged between offline and catalog runs. The observer TOML and CSV were
byte-identical. Both unconfirmed 260406 groups stayed open. Confirming them
in a scratch copy recovered the archived assignments. The separate 260427
archived rules also reproduced their original assignments.

| Night | Active A standards | Identities | Largest slew / pointing offset (arcsec) | Explicit pairings preserved |
| --- | ---: | ---: | ---: | ---: |
| 260406 | 14 | 1 | 0.057 / 4.028 | 0 |
| 260427 | 29 | 3 | 0.126 / 7.227 | 5 |
| 260428 | 11 | 2 | 0.126 / 7.548 | 3 |

Both repeated fields were cache hits and were verified anew. Independent
propagation from Gaia J2016.0 gave offsets within 0.14″ of the ASCC results.
All four unique ASCC sources had unique Gaia counterparts within 0.103″.
The data do not establish a false-match rate in crowded fields.

- A positional query on the repeated HIP190367 slew returned HD 190367 /
  HIP 98903. The literal HIP number returned no ASCC row. Hipparcos independently
  links the two valid identifiers. A separate [Gaia DR3 variability query](https://vizier.cfa.harvard.edu/viz-bin/VizieR-4?-source=I/358/vclassre&Source=6880753696587521408)
  returns the combined DSCT/GDOR/SXPHE class. Gaia DR3 supplies no RV.
  The reviewed zero remains an assumption. The A9 V classification also makes
  the Vega color and line assumptions questionable.
- HD 106965 is an example of the limits of the tables. The compiled spectral
  types are early A. [Shokry et al. (2018), p. 12 and Fig. C.36](https://www.aanda.org/articles/aa/pdf/2018/01/aa31536-17.pdf)
  report emission and possible shell features for HIP 59970. Gaia DR3 measures
  −8.36 ± 0.63 km/s and XHIP lists +7.90 ± 1.30 km/s. Their 16.26 km/s
  difference exceeds the 4.33 km/s review threshold. Verify that both values
  remain visible and `rv_discrepancy` is true. The 260406 suggestion should
  contain only `catalog_id`, `bmag` and `vmag`. The saved 260406 telluric headers
  contain values absent from the setup rules. The explicit 260427 RV of
  −8.36 km/s must stand despite the warning. Check the literature and actual spectrum.
- HD 121968 is a B star. The low-quality XHIP measurement is no replacement for
  a reviewed spectroscopic velocity. [McEvoy et al. (2017), Table 4](https://pureadmin.qub.ac.uk/ws/portalfiles/portal/131816785/McEvoy_2017_ApJ_842_32.pdf)
  support the adopted +29 km/s with a UVES uncertainty of 3 km/s.
- HD 129653 has differing A2 and A4 V classifications and an XHIP variability
  flag. Its Gaia RV agrees with the approved value. Check photometric epoch and
  intrinsic line residuals separately from the large airmass differences.

The largest difference between ASCC and saved-product photometry was 0.015 mag.
This comparison tests bookkeeping and identity evidence. It cannot certify
any of the standards for A0 V correction.

## Persistent background selection

Run the [private setup and saved-product tests](#telluric-matching-in-setup) with
the pre-migration reviewed TOML files. Copy each plan and TOML into a temporary
night with links to the raw FITS inputs. Run setup with `--write-log`. The two
production copies should warn before reverting to `spextool`. Add
[`background_method = "on_slit"`](CONTROL_FILE_SPEC.md#background-selection)
under `[extraction]` in those two TOML copies. Leave the reference method implicit
on 260406. Rerun setup from both the night and its `raw/` directory.

| Night | Files | Active science / standard | Calibration sets / dark groups | Setup before → after | Saved plan |
| --- | ---: | ---: | ---: | --- | --- |
| 260406 | 220 | 26 / 14 | 3 / 12 | spextool → spextool | spextool |
| 260427 | 255 | 46 / 29 | 2 / 9 | spextool → on_slit | on_slit |
| 260428 | 182 | 13 / 11 | 2 / 12 | spextool → on_slit | on_slit |

The regenerated production plans matched every parsed setting and table, including
memberships, exclusions and standard assignments. On 260406 the same nine
TOI3884 J3 and three WASP107 Kgas rows still need confirmation. Adding those two
historical associations in the temporary TOML reproduced the entire archived plan,
including the three missing HD_106965 stellar values.

Against `ba02ade` with reviewed rules, the CSV and all pre-existing JSON fields
were unchanged for all 657 files. Only the requested method changed in the two
production control files. With the same TOML, repeated setup produced byte-identical
plans, Markdown, JSON and CSV and preserved the input TOML bytes. This checks
configuration and dispatch. It does not remeasure the slit or compare new spectra.

## Dark metadata and numerical equivalence

Run `pytest tests/unit/test_dark_metadata.py` without private observations. Check setup
classification, header-only preflight and both raw readers with individual and simultaneous
pointing omissions, blanks and a TCS communication failure. Reject ambiguous membership,
invalid detector or timing cards, malformed HDUs and any change in the group configuration.
Use identical native detector samples with and without pointing. Require exact equality
of the reconstructed images, variances and masks and of the corresponding master products,
including the locations of invalid samples. Pointing enters none of the arithmetic.

The eight-night 2025B and 2026A review found one such failure in 920 darks. On 251013,
D11 member 00060 recorded `TCS_OK=0` and omitted the four TCS pointing cards. All 920
recorded a finite `POSANGLE`. With the role-specific check, all 920 passed the metadata
audit and all ten D11 members contributed to the master. For a repeat comparison, rebuild
251013 D10, 260427 D04 and 260428 D12 from the same ordered inputs and bundled detector
assets in separate directories. The pre-change and updated float64 images and variances
and integer masks agreed exactly. Compare before FITS serialization as well as after it.
The independent 251013 slit-width mismatch remains open.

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
154,094 order samples. The viewer checks below extend the sample to 260428. Attribution of
individual residual lines remains follow-up work.

## Spectral viewer validation

Phase 1 of #16 uses the saved 260406 spectra, production and archived 260427
reductions and independent 260428 spectra. No numerical stages run during this
check. The sample comprises 17 science groups. For each group, decode the
binary64 wavelength, flux and error vectors and 16-bit masks and compare them to
the FITS tables, including masked and nonfinite entries. Check the PNG
`Shuck-View` metadata against the corresponding viewer and compare every saved
measurement sidecar before and after refreshing. The 34 comparisons agreed across
994,360 native samples. A separate SHA-256 comparison covers raw and scientific
FITS files.

### Current PNGs and exports

On disposable copies, verify the legacy display signatures against each reduction's
own products and headings. Check combined FITS membership and scale order, telluric
science and standard IDs, merged order lists, wavelength endpoints and sample counts,
and the absolute comparison's measurement signature. Compare the new PNG pixels to
the verified display copies before refreshing the observing directories. Repeat both
the refresh and the ordinary build and compare file lists and SHA-256 digests.

The four reductions had 83 matching copies across 32 combined spectra, 17 telluric
corrections, 17 merges and 17 order comparisons. The replacement figures matched
pixel for pixel. The four reports now have 374 current figures and 34 full-range
figures. All 4,308 relative references, including fragments and viewer scripts,
and 604 run manifest paths resolved. SHA-256 checks found no changes to the
995 FITS files, 391 QA measurement files or four run summaries. Repeated
regeneration gave identical file lists and contents.

In offline Chrome, compare viewer screenshots at the same viewport before and
after the change. The two viewers for each of HAT-P-12 J3, TOI-3884 Kgas and
the two WASP-80 Kgas reductions were pixel-identical. Check the downloaded
title, subtitle and visible trace key. Compare the image below the heading to
a Plotly snapshot at the same dimensions after zooming and hiding uncertainty,
isolating one order and selecting a measured overlap.

### Choice of display limits

Tested ranges on the 260428 HAT-P-12 J3 merge are expressed in units of the
median flux in the high-transmission windows. The last column counts **only**
valid high-transmission samples outside the padded range, out of 12,225.

| Selection | Percentiles | Padding | Width / median | Clear samples outside |
| --- | --- | ---: | ---: | ---: |
| All valid, former merge display | 1–99 | 10% | 32.70 | 0 |
| ATRAN windows | 1–99 | 10% | 1.09 | 140 |
| ATRAN windows | 0.5–99.5 | 12% | 1.38 | 65 |
| ATRAN windows | 0.1–99.9 | 15% | 2.46 | 6 |
| ATRAN windows | 0.05–99.95 | 10% | 2.51 | 5 |
| ATRAN windows | 0.02–99.98 | 10% | 2.94 | 1 |
| **Adopted windows** | **0.1–99.5** | **12%** | **1.79** | **37** |

The more inclusive lower tail preserves deeper absorption. The 99.9th percentile
gave the noisy production K2-198 J3 absolute comparison a width of about seven
median fluxes. The adopted upper tail brings that width below three. This choice
trades some visibility of positive spikes for continuum detail. It sets no
scientific threshold.

For HAT-P-12 J3 the new flux limits are 5.89 × 10⁻¹⁷ to 2.32 × 10⁻¹⁴
erg s⁻¹ cm⁻² Å⁻¹. Of 16,651 valid samples, 458 lie below and 827 above.
The full view reveals −2.03 × 10⁻¹⁰ near 1.35584 µm and +4.26 × 10⁻¹⁰
near 1.36286 µm. After two box zooms, the hover readout at 1.312580738 µm
agreed with the native sample, including flux 2.047970 × 10⁻¹⁵, error
5.2633 × 10⁻¹⁶ and S/N 3.891.

Inspect WASP-80 Kgas in both 260427 reductions. The archived center depression
remains visible across the order sequence (−8.27% stack contrast, 3.30% median
absolute disagreement). The largest measured mismatch is −5.86% in orders
218/219 across 127 samples. Production gives −1.50% contrast and 0.89%
median disagreement. Inspect the separate overlap detail, the unnormalized
orders and the existing continuum diagnostic together. Also check the Kgas
slope of HAT-P-12, WASP-80 J3 and both TOI-3884 modes.

### Local performance

The following are single-workstation measurements, with sizes in MiB. The three
sizes give the archive before interactive QA, the first viewer build with duplicate
PNGs, and the current build with one default PNG per diagnostic.
Timings are in-process wall seconds for a full QA plot refresh and the subsequent
plain report build before and after introducing the viewers. Baselines used
disposable copies. Filesystem caching and concurrent workloads vary.

| Reduction | QA before → viewers → current | Interactive directory | Refresh before → viewers (s) | Plain before → viewers (s) |
| --- | ---: | ---: | ---: | ---: |
| 260406 | 32.49 → 49.62 → 41.92 | 7.68 | 29.75 → 34.52 | 0.15 → 0.28 |
| 260427 production | 79.79 → 100.79 → 90.49 | 10.04 | 52.87 → 69.11 | 0.43 → 0.46 |
| 260427 reference | 46.25 → 67.04 → 56.96 | 10.04 | 52.25 → 50.40 | 0.33 → 0.29 |
| 260428 | 28.28 → 46.42 → 40.59 | 5.31 | 29.26 → 29.28 | 0.21 → 0.22 |

The single Plotly asset costs 4.63 MiB per report. Native payloads are
0.65–1.03 MiB per merge and 0.82–1.33 MiB for the additional orders.
Consolidation saved about 34 MiB across the four reports.

For the browser check use headless Chrome, offline, at 1440 × 1000. Measure
navigation through the load event (median of four visits), then time each
lazy script insertion through the interactive figure becoming visible. The
merge loads the bundle. Scroll to initialize the comparison. The final column
gives the median time for six wavelength zoom/pan updates through the next
animation frame. These timings exclude user gestures and final GPU presentation.

| Science page | Load before → after (ms) | Merge / comparison initialization (ms) | Merge / comparison updates (ms) |
| --- | ---: | ---: | ---: |
| 260406 TOI-3884 J3 | 20.6 → 24.1 | 436 / 207 | 11.5 / 16 |
| 260427 production WASP-80 Kgas | 19.3 → 26.1 | 1245 / 220 | 16 / 17 |
| 260427 reference WASP-80 Kgas | 27.3 → 24.3 | 1206 / 221 | 16 / 16.5 |
| 260428 HAT-P-12 J3 | 14.8 → 24.5 | 1251 / 220 | 16 / 16.5 |

With both plots loaded, Chrome reported 38–42 MiB used JavaScript heap. This
excludes GPU memory. In an isolated three-panel HAT-P-12 trial, SVG initialized
in 264 ms and WebGL in 539 ms. Median updates took 141 ms with SVG and 12 ms
with WebGL. This motivated WebGL with lazy loading, one shared wavelength axis
and a fallback to SVG. Check other browsers and graphics drivers before
extrapolating. Interactive timings have no counterpart in the original PNG report.

### Reproduction

Install the development extras and Chrome, then run the optional browser test.
It opens a copied QA directory without a server, exercises zoom, pan, reset,
range selection, hover, uncertainty, order visibility and export, and checks
the fallback with missing scripts and with JavaScript disabled.

```bash
SHUCK_QA_BROWSER=chrome pytest -q tests/unit/test_spectral_viewers.py
SHUCK_QA_VALIDATION_NIGHT=/path/to/260427 pytest -m regression tests/regression/test_saved_qa_reference.py
```

The saved-product tests look for the sibling 260428 directory and the
`260427/spextool_reference` archive. They do not invoke the reduction pipeline.

## Interactive diagnostic validation

Repeat the saved-product checks above on disposable copies of 260406, 260427
production, its separate `spextool_reference` reduction and 260428. Compare the
expanded report against the final version of Phase 1. Use the same control files
and product timestamps. Never run a reduction to refresh the display.

### Scientific inspection

- Isolate order 402 in HAT-P-12 J3 and zoom the corrected panel to
  1.3121–1.3142 µm. At 1.312580738 µm, the native corrected flux is
  (2.047970 ± 0.52633) × 10⁻¹⁵ erg s⁻¹ cm⁻² Å⁻¹, or 0.162255 of the order median,
  with S/N 3.891. The deeper standard dip farther to the red illustrates why
  registration across panels matters. At 1.313713520 µm the standard reaches
  0.1694 of its median while Vega stays close to unity. The multiplier reaches
  1.9741 × 10⁻¹³ erg cm⁻² Å⁻¹ DN⁻¹. The nearby corrected S/N falls to about one.
  Inspect this feature at full range or pan the multiplier axis upwards. The
  correspondence alone does not identify a stellar line or prove a wavelength error.
- Check that HAT-P-12 retains standard-minus-science airmass differences of +0.3384
  (J3) and −0.2112 (Kgas). In production K2-198 J3 the standard S/N is 9.46 and
  the corrected S/N is 9.13. For WASP-80 J3 on 260428 the values are 18.50 and
  13.54. Inspect the standard and the correction together before interpreting
  features in these spectra.
- Compare the saved stack and dispersion in WASP-80 Kgas. In the archive all 28
  orders have negative center-to-edge contrast. The stack contrast, span and
  median absolute adjacent-order disagreement are −8.27%, 13.40% and 3.30%.
  Production gives −1.50%, 4.00% and 0.89%. Only the archive triggers the
  experimental advisory. Check TOI-3884 Kgas for a modest signal and K2-198 J3
  for substantial scatter and incomplete bin coverage.
- Select K2-3 exposure 00014 in the reference reduction. The 10:11:18.574655 UTC
  start, S/N 0.0913 and scale 13.911 identify the same exposure in the summary,
  both advisories and the linked gallery. Production has 14 members and excludes
  00014. Across science and standards, 260427 production contains 7 measured
  geometries and 68 fallbacks. On 260428 the counts are 6 and 18. The archive
  and 260406 use fixed windows throughout. Verify that no fallback or fixed
  window has a plotted displacement.

### Browser and file checks

Open a relocated copy with spaces, `#` and `&` in its path using `file://`. Verify
that the PNG remains accessible when a payload is missing, JavaScript is disabled
or an asset is stale. Disable WebGL to check the SVG path. At 390 pixels wide,
inspect wrapped order controls and the single-column exposure layout. Compare the
selected order, limits, headings, legend and dimensions before and after each PNG
download. The two optional Chrome tests exercise the original and expanded views.

Chrome 158, Playwright Firefox 162 and Playwright WebKit 27.2 loaded all four new
standalone diagnostics and exported their selected views. Chrome was exercised
offline throughout. Playwright's offline emulation timed out on Firefox local
navigation. With HTTP requests blocked separately, the files loaded and exported.
SafariDriver required the disabled **Allow remote automation** setting, so the
WebKit check is the available engine test. Native Safari remains unverified.

### File sizes and timings

Times below are wall seconds for `generate_report` on disposable copies. The refresh
reads the saved products, reuses the current measurements and renders default and
applicable full-range PNGs. The plain build verifies signatures and links. These
single-workstation timings include filesystem caching and concurrent tests. Sizes
are sums of file lengths in MiB. The payload column counts stage data scripts
separately from the one 4.63 MiB Plotly bundle per tree.

| Reduction | QA before → after | Payloads | Refresh (s) | Plain (s) |
| --- | ---: | ---: | ---: | ---: |
| 260406 | 41.92 → 58.63 | 17.92 | 83.95 | 0.89 |
| 260427 production | 90.49 → 119.01 | 28.78 | 103.79 | 2.00 |
| 260427 reference | 56.96 → 85.28 | 28.78 | 123.23 | 1.63 |
| 260428 | 40.59 → 57.38 | 16.39 | 78.67 | 0.96 |

For 17 science groups and 15 standard groups the four trees hold 32 combined
scripts, 17 corrected-order scripts and 13 distinct response scripts. Combined
and corrected tables each take 0.82–1.33 MiB per group. A response including
Vega takes 1.38–2.25 MiB. Across all groups the continuum descriptors take
0.60 MiB and the exposure summaries take 0.11 MiB. Compare the decoded wavelengths,
fluxes, uncertainties and masks to the FITS columns, including masked and nonfinite
samples. The check covered 2,871,794 samples and 132 figure/PNG pairs. All 5,878
relative references, including the payload dependencies and gallery links, resolved.
The subsequent plain build produced byte-identical files.

Measure the six figures in page order on a 1440 × 1060 offline Chrome viewport.
**Load** is the median navigation time through the load event over four visits.
Each **initialization / update** pair gives milliseconds from lazy script insertion
until the viewer appeared, followed by the median of six range changes through
the next animation frame. Initializations can overlap and include local bundle
startup. They should not be summed. Timing excludes final GPU presentation.
Heap is the largest sampled used JavaScript heap in MiB after updates in the
first pass, excluding GPU allocations. Scroll back to the merged and telluric
plots to check that the selected ranges survive WebGL release.

| Science page | Load (ms) | Merge | Absolute | Continuum | Telluric | Combined | Exposures | Heap (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 260406 TOI-3884 J3 | 45 | 2234 / 11 | 2113 / 16.4 | 469 / 49.5 | 1425 / 54.7 | 303 / 13.4 | 107 / 37.4 | 76 |
| 260427 production WASP-80 Kgas | 53 | 2261 / 14.6 | 2120 / 15.3 | 480 / 49.9 | 1173 / 34.1 | 310 / 14.5 | 113 / 38.2 | 91 |
| 260427 reference WASP-80 Kgas | 40 | 2374 / 16.2 | 2211 / 16.6 | 468 / 51.2 | 1191 / 39 | 312 / 14.4 | 111 / 38.6 | 91 |
| 260428 HAT-P-12 J3 | 35 | 2208 / 13.6 | 2132 / 16.6 | 514 / 50.5 | 1447 / 46.3 | 329 / 16.6 | 113 / 39 | 76 |

The largest mixed SVG and WebGL plots update more slowly than the merge. Peak
heap varies with garbage collection. Under concurrent test and refresh load,
individual median update times reached 124 ms for the continuum and 99 ms
for the telluric plot. Both the standard and science combination viewers use
the same rendering path. Loading individual extractions would add a separate
spectrum for each member and is deliberately left to the gallery.

For a simple comparison of the two WASP-80 reductions, hide **Profiles** and
set the residual axis to the same limits on both views (−10% to +18% in this
exercise). The stack and band retain their original bin coverage. Return to
the defaults to see outlying profiles beyond this interval.
