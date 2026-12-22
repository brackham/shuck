# `.shuck` control-file specification — draft format version 1

The `.shuck` file is the complete human-readable recipe for a reduction. `shuck setup` may infer
and propose values, but all science/calibration associations used by the reduction must be explicit
in the file.

The format is INI-like configuration sections plus pipe-delimited tables. Blank lines and lines
beginning with `#` are ignored.

## Standard night layout

Format version 1 uses this portable directory layout:

```text
<NIGHT>/
├── raw/
├── proc/
├── cal/
├── qa/
├── <NIGHT>.shuck
├── <NIGHT>.overrides.toml
├── <NIGHT>.setup.md
├── <NIGHT>.setup.json
└── <NIGHT>.obslog.csv       # only with --write-log
```

`raw/` must already exist and contain the input FITS files. `shuck setup` creates `cal/`, `proc/`,
and `qa/` when needed, but never creates `raw/`. Setup accepts either `<NIGHT>` or `<NIGHT>/raw` as
its input and, unless `--output` is supplied, writes `<NIGHT>/<NIGHT>.shuck`. It does not search
other subdirectories recursively.

Raw FITS files are immutable inputs. The `.shuck` file is a generated reduction plan,
`<NIGHT>.overrides.toml` stores persistent classification, association and background choices, and the
optional `<NIGHT>.obslog.csv` is derived header metadata. An observatory-provided `obslog.txt` is
left untouched and is not an authoritative setup input in format version 1.

The HTML report uses the configured `qa_dir/index.html` and the explicit `comb_id`,
`telluric_group` and per-frame `calib` associations in this file. Generating a report adds
no required control keys. [Night QA report](PIPELINE_SPEC.md#night-qa-report)

## Observing-night summary

Run `shuck setup . --write-log` in the night directory. Open `<NIGHT>.setup.md` to review the
draft. Make corrections in `<NIGHT>.overrides.toml`, then rerun setup. Both summary files
always stay at the night root, including with `-o` or `--overrides`. They describe the last
successful setup, so check the paths at the end of the report when using alternate plans.
Only `--write-log` refreshes the CSV. No summary is read as configuration.

### Visits, exposures and times

- Each block (`B01`, `B02`, …) describes a contiguous visit. A change of adopted name, role,
  mode or recorded slit starts a new block. Calibration and dark frames interrupt visits and
  appear separately. Unknown roles are visible as ambiguous blocks. A/B nods, pointing
  offsets, file labels, combination IDs and changes of ITIME, NDR or coadds do not split
  a visit. The report counts each configuration in the visit.
- Explicit cuts retain the visit context of the applicable object role or underlying header
  classification where known. The file's final `ignore` still wins. File membership and
  scientific associations come directly from the plan. Multiple visits can contribute to
  one `comb_id`, and a single visit can contribute to several through file rules.
- The usual order is `MJD_OBS`. UTC uses `DATE_OBS` with `TIME_OBS`, falling back to
  `MJD_OBS`. If some MJDs are missing, complete UTC starts can restore chronology for the
  visit report and telluric comparisons. Otherwise the report marks natural filename
  order as uncertain. Calibration selection, control rows and the CSV retain their
  original ordering rules.
- A gap greater than 300 s between consecutive starts **after subtracting the preceding
  ITIME × coadds** starts a new visit. Both starts and that integration must be available.
  This visit convention can split a long pause or miss a short reacquisition. It makes
  no inference about the purpose of an interruption. The [validation examples](VALIDATION_PLAN.md#setup-summaries)
  explain the choice.
- Span measures first to last exposure **start** in UTC, including any intervening overhead.
  A single timestamped frame has zero span. Integrated seconds sum ITIME × coadds per file.
  Recorded time includes B beams and cuts. Planned time counts only active science or
  standard A frames, including rows that still need associations. NDR never multiplies time.
- Block airmass uses every observed member. Product and standard means use active members.
  Each exposure has equal weight. A missing required input makes the corresponding total,
  mean or range unavailable (dash in Markdown, `null` in JSON). Coordinates show the first
  available TCS RA/Dec pair (hour angle and degrees), which may include a nod offset.
  The CSV retains all original pointings and detector metadata.

### Decisions and evidence

Review in the following order.

1. Check unknown roles, invalid beams, missing identities and labels used in both roles.
   An ambiguous role or invalid target beam falls back to `ignore` and can pass preflight.
   Recover the intended exposure with the applicable [classification rules](#observing-role-and-object-identity).
   A role correction alone cannot repair an invalid header beam. Explicit cuts and routine
   B exclusions are informational. A beam mismatch in the filename does not change BEAM.
2. Check active groups against calibration sets, exact dark configurations and compatible
   standard IDs. Unmarked assignments are automatic and recomputed on rerun. File and
   group annotations identify persistent rules. If membership changes, recheck all IDs.
   Check [telluric rankings](#telluric-matching) before confirming a proposed standard.
   A missing match is distinct from an unused set. Small dark
   groups and incomplete sequences are informational unless a required input is missing.
3. Verify stellar values for each adopted identity. Missing values for a referenced
   standard block `shuckit`, `telluric` and `merge`. The earlier stage commands defer
   those placeholders. A possible candidate's missing values are advisory until selected.
   Values supplied in TOML are observer choices and can include assumptions.

**Blocking** describes known failures of full reduction preflight, including missing active
group IDs, required associations and referenced stellar values. **Review** identifies
advisory decisions. Both count toward decisions to review. **Info** includes applied or
superseded rules, routine exclusions, metadata disagreements and other diagnostics. The
report groups equivalent concerns by visit, group, stellar identity or exact rule, retaining
distinct configurations or conflicting evidence. One stellar decision can cover three
parameters in multiple modes. Counts refer to decisions, not the number of validation
messages. Setup still stops on invalid explicit references. Preflight remains authoritative.

For external review, the Markdown gives the sequence, exact group keys and a compact
filename key for visits. Use it to draft rules, then verify the choice of standards,
identities and exclusions yourself. Check the CSV for per-exposure pointing, airmass or
configuration changes, duplicate header cards, or ambiguous detector and lamp evidence.
Review TOML comments for the provenance of assumed stellar values. The default report does not assess exposure quality or query catalogs.
See [optional standard review](#standard-catalog-review).

### Telluric matching

For each final science `comb_id`, setup checks every active standard group. It uses the
same visits as the sequence table but takes **only the group's active A files within
each visit**. Neither an ignored outlier nor the B beam contributes to a mean. A group
with no active members disappears. This calculation does not change roles or membership.

**Eligibility.** Require iSHELL Spectrograph, the same supported mode (J3 or Kgas)
and a common positive numeric slit width, consistent within each group and across the
pair to 10⁻⁶ arcsec. Require a unique entry in the bundled iSHELL IP table (0.375,
0.75 or 1.5 arcsec). Combination requires a single slit per group. Matching the two
widths is a conservative setup rule to avoid dividing spectra of different resolution.
Setup rejects incompatible explicit references too. Detector settings can differ.
Each exposure still needs its own compatible calibration and exact dark configuration.
B, V and RV are independent decisions about a standard identity. Missing values never
exclude or downrank the group. No catalog lookup, spectral-type inference or S/N model
enters this calculation.

**Observational evidence.** The table shows whole-group quantities. Signs are standard
minus science. The JSON also gives absolute differences and every visit pair.

- Use the arithmetic mean and range of active `TCS_AM` values. Require finite values
  ≥1 for matching. Also report a mean weighted by ITIME × coadds when complete. The
  score follows the equal-exposure convention of combined spectra and QA. Integration
  time alone cannot recover the wavelength-dependent combination weights.
- Use arithmetic mean exposure starts, with full UTC dates as in [visit timing](#visits-exposures-and-times).
  Report first and last starts and whether the standard precedes, follows or overlaps
  the science span. The signed difference in minutes compares the means even when spans
  overlap. Reject reversed chronology or a disagreement greater than 1 s between UTC
  and MJD when both exist. This allows rounding of clocks to seconds. A missing
  timestamp without a fallback invalidates the mean.
- Parse sexagesimal TCS RA (hours, 0 to <24) and Dec (degrees) with colon or space
  separators. Reject bare numbers with uncertain units. Astropy computes great-circle
  distances, including across 0 h. As in saved QA, use the first active pointing if
  every member lies within 1 arcmin of it. Missing or inconsistent positions give an
  unknown separation. A matching normalized label, pointings within 1 arcmin across
  groups, or `TCS_OBJ` in conflict with the adopted name calls for an identity check.
  A filename disagreement remains visible in the original diagnostics. A filename
  alone does not supersede consistent FITS labels and coordinates.

**Ranking policy 1.** For science visit i and standard visit j, form the distance

```text
d(i,j) = |Δ airmass| / 0.10 + |Δ minutes| / 60 + 0.25 × separation_deg / 30
score  = sum(n_i n_j d(i,j)) / sum(n_i n_j)
```

Here n counts active exposures. The average uses **all** visit pairs because the
pipeline combines the entire standard group. Opposite signs cannot cancel before
ranking. The closest visit alone could give an unrepresentative result. An individual
science visit preference uses the same calculation restricted to that visit. Scores
are dimensionless ordering aids. Their precision does not describe errors or
probabilities. The table rounds after ranking, so use the JSON to check close results.

**Scientific basis.** The [iSHELL observing manual, §§7–8](https://irtfweb.ifa.hawaii.edu/~ishell/iSHELL_observing_manual_20210827.pdf)
describes observing an A0 V star and deriving the correction with the instrument
profile. The [iSHELL Spextool manual, §6.2.1](https://irtf.ifa.hawaii.edu/research/dr_resources/ishell_spextoolmanual_v10jan2020.pdf#page=45)
and Spextool 5.0.3 `xtellcor.pro` flag large atmospheric column differences at 0.1.
[Vacca, Cushing & Rayner (2003), p. 397](https://irtfweb.ifa.hawaii.edu/~spex/Telluric.pdf#page=9)
describe separations up to 30–60 minutes and 0.1 airmass under particularly stable,
dry conditions. [Sameshima et al. (2018)](https://arxiv.org/abs/1805.00495) show the
importance of time-variable water absorption at high resolution at 0.90–1.35 µm.
Their tighter airmass matches and performance estimates do not establish Kgas accuracy.
Use the outer scales as screening limits. Shorter intervals and smaller differences
are preferable, especially in variable weather.

Give these two normalized differences equal weight in the absence of a measured
water-vapor history. Angular separation adds context about direction, but recorded
celestial directions at different times cannot specify the traversed air. We use
30° as a broad locality check and assign that interval one quarter of a primary
term. Thus a full 30° advantage alone is comparable to 15 minutes or 0.025 airmass.
These are Shuck judgment calls. No atmospheric coherence length or calibrated
exchange rate is implied. See the [alternative policies and sensitivity checks](VALIDATION_PLAN.md#telluric-matching-in-setup).

**Decision rules.**

1. Rank complete, distinct-identity candidates by increasing score. Keep compatible
   candidates with missing evidence or identity concerns visible without a score.
   Any such candidate blocks automatic assignment. Scores within 10⁻¹² share rank
   to accommodate floating-point roundoff. IDs order exact ties for display only.
   A tied first place has no unique recommendation.
2. Require the winning group's absolute differences and **each** of its visit pairs
   to be within 0.10 airmass, 60 min and 30°. A sole candidate must also pass.
   Earlier setup assigned any sole different-label candidate in the mode. Check for
   new blanks when regenerating an older plan that relied on that default.
3. With alternatives require a lead of at least 0.25, one secondary scale. The
   winner must remain strictly ahead if any **one** weight is doubled or halved.
   Also request review if a rival improves either primary mean absolute difference
   by more than half its scale (0.05 or 30 min). These margins keep small leads,
   weight-sensitive rankings and large trade-offs with the observer.
4. Every science visit must independently support the same winner under these
   preference checks. Inspect conflicting visits and consider separate combination
   IDs. Use [file membership overrides](#worked-example) on all affected files,
   including standard visits if needed. Setup never splits products by visit.
5. Only **automatic** writes an inferred assignment. **Review** gives a unique
   recommendation with reasons to confirm it. **Unresolved** means no unique
   ranking choice, and **unavailable** means no compatible standard. Blank rows
   stop preflight. **Explicit** uses file then group rules ahead of inference.
   The table retains atmospheric cautions and shows competing recommendations
   without reopening an assigned decision. Partial file rules still require one
   consistent, populated standard across the entire science combination.

The Markdown displays up to five candidates plus an adopted choice outside that
set. The terminal summarizes open concerns. Check the observing log for suspicious
pointings and inspect the saved QA after reduction for actual standard noise and
residuals. A score cannot detect clouds, acquisition failures or a stellar mismatch.

### Standard catalog review

Run `shuck setup NIGHT --resolve-standards` to add a separate review after
classification, combination membership and [telluric matching](#telluric-matching).
This option requires no extra package. Only active standard A exposures enter,
grouped by exact adopted target across visits and modes. No science position, raw file,
observer name or night directory is submitted. An exposure classified as a standard
may still be misclassified, so review roles before connecting. Ordinary setup,
preflight and reduction neither read this cache nor call the service.

**Service and evidence.** Shuck requests VOTables from the
[Harvard VizieR mirror](https://vizier.cfa.harvard.edu/viz-bin/VizieR).
It uses these specific tables for bright stellar standards.

| Table | Fields and use |
| --- | --- |
| [ASCC-2.5 V3](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/I/280B?format=html) | Candidate list, stable ASCC number, HD, HIP and Tycho identifiers, FK5 J2000 coordinates at J1991.25, proper motion, compiled Johnson B and V, errors, spectral type, variability and duplicity flags |
| [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3) | Source ID, ICRS position at J2016.0, proper motions, errors, HIP link, variability and non-single-star flags, barycentric radial velocity and error |
| [Gaia DR3 astrophysical parameters](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/paramp) | ESP-ELS emission classification and flag by Gaia source ID |
| [XHIP](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/137D/XHIP) | HIP-linked spectral types, classifications from the compilation's SIMBAD snapshot, literature sources and heliocentric RV with quality and error for comparison |

Resolve HD, HIP, ASCC numbers and complete TYC triples. Accept case, padding,
spaces and underscores in these queries. Do not reinterpret one prefix as another.
Display the first available HD, HIP or ASCC designation as the preferred name.
Check numeric identifiers against the full field, querying ASCC separately for a
recognized missing name. This can show both a distant named star and a different
positional candidate. Other names can still return positional candidates.
The list is limited to ASCC entries. It cannot exclude a fainter unlisted companion.

**Astrometry.** Use sexagesimal RA in hours and Dec in degrees. The primary
headers in the three inventories distinguish the following measurements.

- With `LS_VALID=1`, `LS_RA` and `LS_DEC` are the coordinates supplied for the last
  slew. Interpret FK5 at equinox `LS_EQ` and compare at proper-motion epoch `LS_EP`
  (Julian years). Transform to ICRS with Astropy. A valid slew with unsupported
  frame or missing information requires review. A slew can be stale.
- `TCS_RA` and `TCS_DEC` give the actual FK5 J2000 pointing, potentially offset.
  Compare at the exposure UTC epoch, using the same UTC/MJD fallback as setup.
  Check TCS communication and non-sidereal rates where recorded. An invalid rate,
  missing pointing, inconsistent clock or missing observing epoch prevents confirmation.
  Without a valid slew record use pointing alone and report the weaker evidence.
- Propagate the catalog direction separately to each epoch along the sphere using
  linear east and north motion in mas/yr. Catalog pmRA already includes cos Dec.
  Do not reapply `LS_PMRA` (seconds of RA time per year) or `LS_PMDEC` to a
  catalog position. Do not treat equinox as observation date or use apparent
  coordinates. Ignore perspective acceleration and parallax at this screening scale.
  Missing proper motions leave an unpropagated comparison and require review.

**Limits.** These are conservative decision thresholds, not probabilities or
estimates of centroid precision. Check the largest great-circle separation of each
kind over all active exposures. A single inconsistent visit matters.

| Limit | Rationale |
| --- | --- |
| 2″ at the slew epoch | The commanded position is quoted to 0.01 s of time and 0.1″ of Dec. Allow modest rounding and older input astrometry, well above the measured subarcsecond residuals. |
| 15″ at observation time | The [IRTF TCS3 design requirements, §1.3](https://irtfweb.ifa.hawaii.edu/~tcs3/tcs3/Design/Requirements/Requirements.pdf) give 10″ for initial pointing within 60° of zenith. Allow another 5″ for acquisition offsets. This is a screening rule, independent of the 1′ grouping test used in ranking. |
| 30″ retrieval cone | Twice the pointing allowance leaves room for neighboring candidates and epoch differences. Search each distinct field. Without a slew, a named position within 15″ can center the cone. Fast movers and large offsets may need a manual search. |
| 1″ between catalogs | Require a unique Gaia counterpart near ASCC propagated to J2016.0, without a conflicting HIP ID. Check XHIP against HIP, HD if present, and J1991.25 position. This tighter test compares catalog astrometry without telescope offsets. Crowding and high motion can prevent a join. |

**Read the assessments separately.**

1. Identity is `consistent` only for matching identifier and positional evidence.
   `position only` presents one possible correction for independent confirmation.
   Multiple plausible candidates, mismatches, conflicting labels, incomplete
   astrometry and failed queries get no TOML suggestion. No candidate changes the
   name, classification, membership or assignment. Use `catalog_id` to record an
   approved cross-identification under the original key. Subsequent opt-in
   comparisons check that ID. Actual renames still require file rules.
2. Completeness lists missing ASCC B/V or Gaia RV. Shuck omits approximate or
   placeholder photometry flagged by ASCC v4 and never derives B from color,
   substitutes a TCS magnitude or fills an absent RV. XHIP may list another
   measurement, sometimes with a large error. Check the quality flag and original
   source. Neither velocity guarantees the center-of-mass velocity.
   If the absolute RV difference exceeds three times the quadrature sum of
   both reported uncertainties, the review flags the conflict and withholds
   only `rv_kms` from the TOML suggestion. Both measurements remain visible.
   No correction for cross-survey systematics is applied. If either uncertainty
   or the XHIP RV is missing, the comparison is inconclusive and an available
   Gaia RV remains eligible for review. XHIP never supplies a missing Gaia RV.
3. Suitability cautions include a missing or non-A0 V classification, emission
   indicators, peculiar spectra, multiplicity and possible variability. These are
   conservative catalog screens. Inspect the observed spectrum and current
   literature even when no flags are present. An early-type star can still have
   hydrogen lines quite different from Vega.

Only missing fields are offered. Review object-wide scope first. A mixed-role target
requires resolving roles before accepting a snippet. Align provenance comments with
the values you actually approve. A zero supplied by the observer remains in force
and is flagged for review. The normal decision counts and plan comments exclude
this optional review. See the [worked workflow](../README.md#look-up-telluric-standards).

**Cache and failures.** The client memoizes each exact query for one invocation.
It stores successful VOTables, stable identifiers, request URLs and UTC retrieval
times under `$XDG_CACHE_HOME/shuck/standards-v1/` (default
`~/.cache/shuck/standards-v1/`). Treat this cache as private pointing information.
A repeated slew can reuse the entire field across names and nights. A different
field can require a new query. Recompute all offsets and comparisons every time.
A populated field, even with incomplete measurements, expires after 180 days.
Empty ASCC results expire after one day. These lifetimes balance semester reuse
with retrying misses. `--refresh-standards` implies resolution and bypasses prior
entries. A stale, future-dated or unreadable entry is ignored. Service failures,
unexpected columns or units, and a table reaching 100 rows prevent a positive
decision. Failed queries do not replace successful entries or reuse expired data.
A cache write failure still permits live review. Ordinary offline regeneration
replaces the reports without consulting them.

### JSON schema version 2

`<NIGHT>.setup.json` is a UTF-8 object with `schema_version = 2`. All views use
`build_setup_summary(result)` from `shuck.setup_summary`. Times are ISO UTC starts and
fields ending in `_s` are seconds. Filenames are exact raw basenames. Lists of files
retain both endpoints. IDs for visits and concerns are local to a particular draft.

| Fields | Meaning |
| --- | --- |
| `night`, `files`, `order`, `counts` | Night label, paths relative to the night (including the optional log location), ordering source and shared totals |
| `extraction` | Requested `background_method` (`spextool` or `on_slit`) and `background_method_source` (`default` or `override`) for science and standards |
| `matching_policy` | Score version, scales, weights, units, signs and review limits |
| `sequence`, `blocks` | Interleaved visit references and calibration/dark runs, plus visit evidence, boundary, member files, configurations, timing and assignments |
| `products`, `standards` | Active combination groups, contributing blocks, per-field assignments with counts and sources, compatible candidates for science, adopted and missing parameters and reverse associations for standards |
| `calibrations`, `darks` | Members, usage and dependent groups. Incomplete calibration sequences have no assigned ID |
| `exposures` | Map keyed by filename with the five CSV annotations, header intent and selected metadata, block, exclusion reason, plan fields, sources and applied rule keys |
| `concerns`, `review_notes` | Category, status, scope, affected files, candidates, rule and zero-based `note_indices` into the original messages. Additional plan checks can have no original note |

`extraction` is an additive field in version 2. Older summaries can lack it. An
explicit `"spextool"` has source `override`. The request adds no review decision
and contains no measured slit geometry or fallback information.

An approved identity adds `catalog_id` to the corresponding standard groups.
The opt-in `catalog` object adds table references, frames, units, limits and one
`reviews` record per exact target. It retains observed labels, approved ID,
adopted parameters, query status and timestamps, identity, notes, candidates and
an optional TOML snippet. Candidate `offsets_arcsec` align with the review's
`positions` by index. `records` uses VizieR table names and native column names.
Parameter differences are catalog minus adopted, with null for unavailable comparisons.
Candidate `rv_discrepancy` is `true` above the 3σ threshold, `false` at or below
it and `null` when the comparison lacks a measurement or uncertainty. A conflict
preserves the RV entries in `parameters`, `uncertainties` and `delta`. Only an
absent Gaia RV puts `rv_kms` in the candidate's `missing` list.
The existing schema and counts are unchanged without these options.

Version 2 retains the alphabetical `products[].candidates` ID lists, now filtered
by compatibility. Both products and standards have `observations` with active
measurements and a `visits` map keyed by block ID. `pointing_deg` is [RA, Dec].
Join the standard by `comb_id` for its files, parameters, missing fields and source.
Each product's `matching` contains the following fields.

| Fields | Meaning |
| --- | --- |
| `ineligible`, `candidates` | Rejection reason by standard ID and ordered eligible records with group differences, issues, warnings, rank, `visit_pairs` and `per_visit` distances |
| `distance` on a candidate | Mean absolute differences in airmass, minutes and degrees, normalized weighted `terms` in that order and total `score`. Unavailable quantities and unranked scores are null |
| `recommendation`, `automatic`, `lead`, `review_reasons` | Best unique ID, ID passing automatic checks, gap to second place and reasons for withholding inference, all computed independently of explicit rules |
| `visit_preferences`, `visit_conflict` | Each science visit's leader, lead and ambiguity reasons, and whether different visits favor different IDs |
| `selected`, `status` | Actual complete assignment or null and decision state. Per-file and per-field sources stay in `exposures` and `assignments` |

The CLI writes a consolidated index in control comments. The complete exposure-level
diagnostic text remains in JSON and the Python `SetupResult.review_notes` property.
See the [terminal and Markdown example](../README.md#review-a-proposed-night).

## Setup overrides and observing log

On the first run, setup writes the inferred `.shuck` plan and a comment-only
`<NIGHT>.overrides.toml` template. Unresolved classifications get commented file entries
with no proposed role. Rerunning setup with the untouched template preserves the draft.
Review the plan, add any corrections to the TOML, then rerun setup. Setup never rewrites
an existing TOML file. Check older unreviewed files for active suggestions from earlier
versions, since setup honors them exactly like handwritten rules.

A default-output rerun regenerates `<NIGHT>.shuck`. An existing explicitly selected
`--output` still requires `--overwrite`.

The default file is discovered at `<NIGHT>/<NIGHT>.overrides.toml`; `--overrides PATH` selects an
explicit file. Object names, FITS basenames, and IDs match exactly, including case. Existing
object and file classification rules keep their syntax.

| Table | Key | Fields |
| --- | --- | --- |
| `[extraction]` | Entire night | Optional [`background_method`](#background-selection) only. Omit the table or key for the default. |
| `[objects."name"]` | Resolved object name | `frametype` is required and can be `science`, `standard`, or `ignore`. A standard rule also accepts numeric `bmag`, `vmag`, `rv_kms` and an optional nonblank `catalog_id` string recording the reviewed cross-identification. |
| `[files."name.fits"]` | FITS basename in `raw/` | `object`, `frametype`, `comb_id`, `calib`, `dark`, `telluric_group`. Specify at least one field. A file rule may use any supported raw-exposure role. |
| `[associations."group"]` | Final `comb_id` of an active science or standard group | One or more of `calib`, `dark`, and `telluric_group`. |

Setup applies rules in this order.

1. A file-level `object` correction sets the name for matching an object rule. A file-level
   `frametype` takes precedence over the matching object rule, which takes precedence over
   header classification. Standard metadata are taken from the resolved object's rule.
2. Setup excludes B-beam target exposures and forms the automatic combination groups. File-level
   `comb_id` values then set membership for active A exposures. A new ID creates a group and
   repeating the same ID joins compatible exposures to it.
3. Setup resolves `[associations]` against the resulting groups, including standards named by
   `telluric_group`. For each association field, the file rule has highest precedence, then the
   group rule, then the automatic proposal. A field omitted from both rules follows the usual
   automatic behavior.

Automatic `comb_id` values take the form `OBJECT_MODE`. Non-alphanumeric runs in the object name
become underscores, with leading and trailing underscores removed. Names with no ASCII letters or
digits use `UNNAMED`. Setup allocates IDs to classified header targets first, then reserves other
raw target names, then allocates IDs for corrected names. Within each set, collisions get numeric
suffixes in sorted name order, ignoring case on the first comparison. Reserving raw names keeps
their IDs stable when file rules reclassify, rename, or regroup exposures. Copy exact IDs from the
generated table and use explicit
`comb_id` values to name individual visits. Keep explicit IDs unique except when exposures are
intended to combine. IDs in the override file use ASCII letters, digits, underscores, and hyphens
and start with a letter or digit.

`calib` and `dark` refer to the `calib_id` and `dark_id` in the generated tables. Setup numbers
complete calibrations `C01`, `C02`, and so on in observation order, and dark groups `D01`, `D02`,
and so on by sorted `(ITIME, NDR, CO_ADDS)`. Check these IDs against the generated groups after
changing the raw inventory or calibration classifications. An explicit calibration must be
complete and match the exposure's mode. A dark must match the exposure's configuration exactly.
Use a file-level dark exception when a member requires a different configuration from its group's
default. Because setup creates one dark group per configuration, specifying a dark records the
intended match and checks it on reruns.

Combination-group members must share a role, target, and supported mode. A `telluric_group` names a
compatible, active standard combination group and applies only to science. All exposures in a
science group must resolve to the same standard group, because telluric correction is performed
after combination. A file-level telluric override is valid when the resulting group still has one
standard. To assign different standards to different visits of a target, use distinct `comb_id`
values and give each group its own association.

Unknown or incompatible explicit references, unmatched `[associations]` keys, and unmatched
or inactive file rules with combination or association fields stop setup with an error. Fixing a
stale group key may require checking classification and membership before changing the key. Legacy
unmatched classification rules stay advisory. Setup records applied values, group fields
superseded for all members, and unresolved automatic assignments in the generated plan's review
notes. When automatic inference leaves a blank association, setup can still write a draft.
Reduction preflight rejects unresolved required associations.

### Observing role and object identity

Setup assesses each iSHELL spectrograph exposure independently. It trims and case-folds
`DATATYPE` and checks all nonblank occurrences in the primary header.

| Evidence | Decision before observer overrides |
| --- | --- |
| Unsupported instrument, conflicting detector or lamp aliases, or disagreeing `DATATYPE` cards | Mark the classification unresolved and explain the conflict. |
| `DATATYPE=calibration` | Apply the dark, flat and arc rules [below](#data-read--data-end). Ignore the telescope pointing for this decision. |
| `DATATYPE=target` or `standard` with conflicting calibration evidence | Request review. Examples include a lit calibration lamp, `CALMIR=In`, `SLIT=Mirror`, `XDTILT=Darks` or an explicit calibration label such as `ThAr off`. |
| `DATATYPE=target` | Science, including a star with an HD name. |
| `DATATYPE=standard` | Telluric standard, including HIP190367. |
| Missing, blank or unrecognized `DATATYPE` | Leave the role unresolved. No other independent role keyword was found in the three reviewed inventories. |

An unresolved role appears as `ambiguous` in the observation log and `ignore` in the draft.
Read the review notes before reduction. Use an exact file rule to recover such an exposure.
A target-wide rule requires target or standard metadata without calibration evidence.
A file rule can set both the name and role when both are missing. Existing calibration,
mode, beam and association checks still apply. For example, one exposure of a star normally used
as a standard can be designated as science.

```toml
[objects."HIP190367"]
frametype = "standard"

[files."example.a.fits"]
frametype = "science"
```

The example assumes the file has the same object label. A file-level `object` edit changes
the name used for rule matching, even when its `frametype` is omitted. Use the exact name
shown by setup. A file-specific role wins over the object rule. A target B beam still
becomes `ignore` after these decisions.

**Identity.** Use `OBJECT` as the draft target name. If absent, blank or `no_name`, use a
usable `TCS_OBJ` and flag the fallback. If neither is usable, retain any known role and leave
the target and combination ID blank until corrected. A material discrepancy between the two
names or between the header and a structured iSHELL filename gets a review note. The filename
cannot replace the target or beam. Case, spaces, underscores and hyphens are ignored when
comparing labels. Exact spelling still controls override lookup and group membership. Classification
does not resolve catalog aliases, infer roles from words in a name or filename, or use
brightness, spectral type, proximity or sequence to guess intent.

**Mixed roles.** If one label appears in both roles, setup reports it and retains the
per-exposure evidence. Verify whether this was intentional. If file rules leave both roles
in the same automatic group, the standard keeps `OBJECT_MODE` and science gets
`OBJECT_MODE_science`. A standard with the same normalized label requires an
explicit telluric assignment. File-level membership and association overrides remain
available. If the recorded role was wrong throughout a visit, correct the affected files.
Use an object rule only when its scope is appropriate.

### Observation log

With `--write-log`, setup writes `<NIGHT>/<NIGHT>.obslog.csv` with one row for every FITS file
directly inside `raw/`. `filename` is the first column. The raw columns contain the deterministic
first-seen union of scalar cards in all HDU headers. Absent cards become empty CSV fields.
When present, `OBJECT`, `TCS_OBJ`, `DATATYPE`, `ITIME`, `XDTILT`, and `BEAM` follow `filename` in
that order; all other columns retain their deterministic first-seen order.
Primary-header keywords retain their simple names, while extension keywords use `HDU<N>.KEYWORD`
to avoid collisions. Repeated cards receive deterministic `#<N>` suffixes. Blank, `COMMENT`,
`HISTORY`, and `CONTINUE` cards are omitted. Rows use the setup observation order: `MJD_OBS` when
all files provide it, otherwise natural filename order. Standard CSV quoting is used.

Five derived columns follow the raw cards. `shuck_role` and `shuck_role_source` show the
role before beam filtering and the decision source (header evidence, object override, file
override or unresolved). `shuck_object` and `shuck_object_source` show the selected label
and where it came from. `shuck_frametype` is the final data-table role. For example, a
B-beam standard can have `shuck_role=standard` and `shuck_frametype=ignore`. The raw cards
always retain their original values. Rerun with `--write-log` after editing overrides to
refresh the derived columns. See the [three-night checks](VALIDATION_PLAN.md#setup-classification)
for the observed reliability of these fields.

### Worked example

Run `shuck setup night --write-log`. In the illustrative J3 night below, the initial plan lists
two standard groups, `HD_100_J3` and `Old_Pointing_J3`. Use `night.setup.md` to inspect the
sequence and copy exact IDs and filenames. Check the disputed pointing against the raw
cards in `night.obslog.csv` before correcting the identity. These example values are fictional.

```toml
[objects."HD_100"]
frametype = "standard"
bmag = 7.1
vmag = 7.0
rv_kms = 12.0

[objects."HD_200"]
frametype = "standard"
bmag = 8.2
vmag = 8.1
rv_kms = -5.0

[files."standard_late_a.fits"]
object = "HD_200"
comb_id = "HD_200_late_J3"

[files."science_late_a.fits"]
comb_id = "Planet_late_J3"

[associations."Planet_J3"]
telluric_group = "HD_100_J3"
calib = "C02"
dark = "D01"

[associations."Planet_late_J3"]
telluric_group = "HD_200_late_J3"
calib = "C02"

[files."science_long_a.fits"]
calib = "C01"
dark = "D02"
```

Save this as `night/night.overrides.toml` and rerun `shuck setup night`. The resulting science rows
have these assignments. [Download the worked TOML](../examples/association-overrides.toml).

| Filename | `comb_id` | `telluric_group` | `calib` | `dark` |
| --- | --- | --- | --- | --- |
| `science_a.fits` | `Planet_J3` | `HD_100_J3` | `C02` | `D01` |
| `science_long_a.fits` | `Planet_J3` | `HD_100_J3` | `C01` | `D02` |
| `science_late_a.fits` | `Planet_late_J3` | `HD_200_late_J3` | `C02` | `D01` (inferred) |

Review the applied values and any unresolved fields in the regenerated plan before running
`shuckit night/night.shuck`. The schema keeps the issue's `[associations]` table and uses
`[files]` for membership and per-exposure exceptions, so each exposure's corrections live
under its exact filename. Group defaults can also apply to standards for calibration and dark
assignments.

## Required top-level configuration

```text
[shuck]
format_version = 1
raw_path = raw
calib_dir = cal
proc_dir = proc
qa_dir = qa
```

These paths are relative to the control file. The default control-file location therefore keeps the
entire night directory portable when it is moved as a unit. When an explicit output path is outside
the night directory, setup writes paths relative to that control-file location.

## Background selection

Set one method for all science and standard extractions in `<NIGHT>.overrides.toml`
or the file chosen with `--overrides`. The two exact string values are `"spextool"`
(fixed reference windows, the default) and `"on_slit"` (measure the illuminated slit).

```toml
[extraction]
background_method = "on_slit"
```

An empty table or absent key selects the implicit default. An invalid value, a
non-table section or any other extraction key stops setup before it writes the
plan, summaries or observing log. The terminal and Markdown show the requested
method with `(default)` or `(observer override)`, including an explicit `"spextool"`.

**Migrating a plan.** Before regenerating an existing `on_slit` plan, add the lines
above to the selected TOML, rerun setup and check the summary. If an allowed
overwrite would reset a parseable `on_slit` plan to the implicit default, setup
warns on stderr and continues. Add the setting and rerun setup to restore it.
This check concerns only the selected output. Explicit choices suppress the
warning. A missing or incomplete previous plan supplies no settings. Existing
overwrite requirements still apply, including `--overwrite` for an existing `-o` path.

Setup always writes the unquoted effective value in the plan's `[extraction]`
section, for example `background_method = on_slit`. Manually written format-1 plans
use the same syntax. An omitted method in a plan still means `spextool`. Reduction
reads only the plan. Reuse checks the requested method. See the
[extraction diagnostics](PIPELINE_SPEC.md#point-source-extraction) for actual
measured geometry and reference-window fallback.

## Reduction defaults

```text
[extraction]
reduction_mode = A-Sky/Dark
n_apertures = 1
optimal = true
psf_radius = 1.0
aperture_radius = 1.0
background_method = spextool
background_start = 1.1
background_width = 2.0
background_degree = 0
trace_degree = 2

[combine]
statistic = robust_weighted_mean
sigma_clip = 8.0
J3_scale_order = 402
Kgas_scale_order = 224
shift_spectra = false
prune = false
shape_correction = false

[telluric]
method = IP
find_shifts = false
```

`shuck setup` always writes the `[telluric]` section. A format-version-1 parser may accept the
section as absent and substitute the fixed v0.1 values shown above.

## Tables

### `calibrations read` / `calibrations end`

One row per distinct, complete flat+wavecal association. Required fields:

`calib_id | mode | flat_files | arc_on_files | arc_off_files`

The three file fields are comma-delimited lists and each must contain one or more files. A
calibration set contains a same-mode sequence of flats and compatible ThAr lamp-on and lamp-off
exposures. Setup identifies separate sequences conservatively from observation/file order; it must
not merge every calibration exposure of a mode across an entire night. Incomplete or ambiguous
sequences remain unresolved for user review.

Setup orders the raw stream by `MJD_OBS` when every scanned FITS file provides it, otherwise by
natural filename order. A non-calibration exposure or a mode change ends the current candidate
sequence, and a new flat after arc exposures starts a new candidate. Only candidates containing at
least one flat, arc-on exposure, and arc-off exposure become calibration sets.

Setup assigns the uniquely nearest complete same-mode calibration set in observation time to a
science or standard exposure, without requiring a matching `TCS_OBJ` or pointing. A tie or other
ambiguity leaves the `calib` field blank. Every proposed assignment is written explicitly in the
data table.

### `darks read` / `darks end`

One row per master-dark group. Required fields:

`dark_id | itime | ndr | coadds | files`

Dark groups match exactly on `(ITIME, NDR, CO_ADDS)`; format version 1 does not apply an
integration-time tolerance. A group with fewer than five files produces a warning, but dark-frame
count alone is never fatal.

Preflight checks every listed dark against the [raw classification rules](#data-read--data-end)
and the [native FITS and metadata requirements](PIPELINE_SPEC.md#detector-readcorrection).
It reads the HDU headers without loading detector arrays. The master-dark builder requires
the same positive dark identification. Neither a table entry, a missing pointing nor
`TCS_OK=0` establishes the role. Conflicting `DATATYPE` cards or detector and lamp aliases
prevent confirmation.

An identified dark may lack any combination of `TCS_AM`, `TCS_RA`, `TCS_DEC` and `TCS_HA`.
Blank cards count as unavailable. Malformed nonblank values still fail. No override or
substitute sky position is needed. A successful check establishes metadata compatibility
only. It does not test detector pixels or establish slit compatibility.

### `standards read` / `standards end`

One row per telluric standard identity. Required fields:

`standard_id | target | bmag | vmag | rv_kms`

### `data read` / `data end`

One row per relevant raw exposure. Required fields:

`filename | frametype | target | mode | beam | calib | dark | comb_id | telluric_group`

`frametype` explicitly records the raw exposure role. Supported values are `flat`, `arc_on`,
`arc_off`, `dark`, `science`, `standard`, and `ignore`. Calibration and dark frames also appear in
their dedicated grouping tables; their data rows retain the raw-frame role rather than using
`ignore`.

For `DATATYPE=calibration`, a filename containing `dark` with `SLIT=Mirror`, a `Darks`
mode or `OBJECT=dark` identifies a dark. `OBJECT=QTH`, `ThAr on` and `ThAr off` identify
`flat`, `arc_on` and `arc_off`, respectively. If these labels are absent, setup checks
`ARG_LAMP` (alias `ARGLAMP`) for ThAr and `QTH_LAMP` or `IR_LAMP` for flats. Simultaneous
arc and flat illumination cannot resolve the fallback. An arc or ThAr label in the name
or filename with the ThAr lamp off identifies `arc_off`. A retained astronomical name can
therefore coexist with a valid calibration role. Without sufficient evidence the exposure
requires review. Normal filename/label pairs and stale calibration `TCS_OBJ` values do
not trigger identity notes. The B-beam exclusion applies only to science and standards.

`comb_id` identifies exposures that will be spectrally combined. Exposures in one combination group
may reference different `dark` IDs when their exact detector/exposure configurations differ; there
is no one-to-one relationship between `comb_id` and `dark`.

For a science row, `telluric_group` is the `comb_id` of the standard-star exposures that are
combined to form its telluric standard spectrum. Standard and ignored rows leave
`telluric_group` blank.

## Validation principles

Fatal errors include missing files, unsupported modes, incomplete or incompatible calibration
assignments, science or standard A frames without darks, unresolved telluric associations, and
invalid table references. Warnings include dark groups with fewer than five exposures, suspicious
wavecal metrics, and large object-standard airmass differences.
