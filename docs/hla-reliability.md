# Adding RNA and long reads to HLA typing

Use `flyby patient --joint-hla shared` with the [patient inputs](shared-hla.md).
Version 0.2.37 uses `flyby-shared-v3`. The default for bare
`--joint-hla` remains consensus. Identity and mixture screening run first.
An RNA or tumor library cannot establish a germline genotype on its own.

## Current shared model

The current model retains a ranked normal observation if RNA alone adds
a new expression suffix or proposes a replacement pair without independent
RNA ranking support. A supported singleton can remain partial. For fewer
than 20 supporting ONT fragments, a conflicting call sharing an allele
can leave a replicated short or HiFi pair visible as `discordant_normal`.
This requires distinct declared extractions, two independent assay or
platform groups and a fresh restricted DNA search. Disjoint calls retain
the conflict veto. All such results require review.

Ties in individual normal libraries and excess fragments unexplained by
the leading pair now trigger review, even with unanimous calls.
On replay of the previously examined 114 follow-up loci, RNA plus WES
scored 110 exact versus 107 with WES alone (three gains, zero losses).
RNA plus WGS scored 110 versus 107 (five gains, two losses). RNA plus
both DNA assays scored 110 versus 108 (two gains, zero losses).
Review covered 104/114 follow-up loci and 196/260 reserved DNA loci.
All three high-weight errors in the latter group were flagged. The
reserved DNA total remained 247/260. These are retrospective checks
on data examined during development. New independent validation is needed.

## Optional empirical calibration

For each donor in an independent calibration cohort, pair the full shared
patient report with a mapping of loci to independently resolved two-field
allele lists. Omit ambiguous labels. One report per donor is required.

```python
import json
from pathlib import Path
from flyby import fit_joint_calibration

table = fit_joint_calibration(cases)  # iterable of (patient_report, labels)
Path("calibration.json").write_text(json.dumps(table))
```

Add `--joint-calibration calibration.json` to `patient --joint-hla shared`.
Only supported or refined pairs with 20 or more matching labeled donors
receive an empirical estimate and Wilson interval. Bins match locus,
review status, model weight above or below 0.95, roles, assay, platform,
capture label, build, reference and ranking method. Keep calibration
donors and families separate from the cases being evaluated.
On the 120 eligible pairs in a development-to-reserved replay, the
smoothed estimate averaged 91.0% against 97.5% observed. Brier scores
were 0.0281 for the estimate and 0.0248 for raw model weight (lower is
better). Calibration remains experimental and disabled by default.
Neither number is a validated individual probability.

## Safeguards and benchmarks from 0.2.32

Start with `joint_hla.review_loci`. Every new safeguard below sends the
locus to review. Check `loci[gene].calls` for the reported set and the
first entry of `alternatives` for the leading model set when available.
They can differ. `leader_support` describes that model leader.

| Observation | Decision |
|---|---|
| All retained short or HiFi normal libraries call the same pair and the added RNA or ONT libraries call that pair too | Keep that pair if the model would substitute a different pair. |
| The primary normal pair is well separated and each RNA library independently calls the allele that scoring would remove | Keep the normal pair when RNA is the only additional source and all libraries rank pairs. |
| Short or HiFi normal DNA supports one name, the model leads with that name and the added libraries include it | Report the shared name as partial when an additional partner would otherwise block reporting. |
| Every normal observation is an unranked fallback to the same name | Only report it as partial if all retained calls agree and ranked RNA confirms it with at least three compatible fragments in each supporting RNA and normal library. |

The first three checks require agreement among primary libraries without a
revised realignment. They run after the normal conflict veto and the
existing replicated-normal check. `independent_agreement` and
`partial_normal` identify guarded results. Inspect `model_calls`,
`model_status` and `confirming_runs` for a protected call, or
`partial_support` for a confirmed fallback. A single name cannot establish
homozygosity, a deletion or silencing.

Other new review reasons for reported pairs are

- `competing_model_weight` when the model leader has less than 0.95 of the
  weight across candidate sets.
- `no_independent_pair` when no contributing library ranked that pair first.
- `library_sensitive` when a library omission changes the set and the
  omitted library is RNA or ONT, or contributing pairs disagree. Omitting
  the only normal DNA and losing normal evidence is expected.

Model weight is conditional on the candidates tested. It is uncalibrated
and `confidence` stays null by default. A missing flag cannot establish correctness.

## Repeated DNA benchmark

Exactness requires the unordered two-field names to match the available
label. A single name matches a one-name label. Withheld calls count as
failures. Only resolved labels enter the denominators.

| Previously studied group | 0.2.31 exact | 0.2.32 exact | Review, old → new | Errors outside review, old → new |
|---|---:|---:|---:|---:|
| Development | 256/288 | 256/288 | 89 → 115 | 17 → 6 |
| Reserved | 245/260 | 247/260 | 69 → 84 | 5 → 1 |
| Catalog | 27/36 | 27/36 | 10 → 14 | 4 → 1 |

The 172 reserved donors had 57/62 exact HLA-A, 67/68 HLA-B and 123/130
HLA-C. Both gains were partial single-name calls. Incorrect nonempty calls
stayed at ten and withheld calls fell from five to three. Consensus scored
230/260. Review increased to 84/260 and the remaining 176 calls included
one error. Of 220 reported pairs with model weight at least 0.95, three
were wrong. Review flagged two of them. All three libraries agreed on the
missed HLA-C call and the label was absent from the five leading sets.
These libraries had already been examined during research. The catalog
still missed its one rare CIWD name.

## Effect of one additional library

Each row compares exactly the same labels before and after adding one
library. Single-library baselines include the short-read HLA-B recheck.
For the two-DNA baseline we rerun discovery and scoring with the added
library omitted. A loss includes withholding a previously correct answer.

| Added library | Baseline | Exact before | With library in 0.2.31 | With library in 0.2.32 | Gains / losses in 0.2.32 |
|---|---|---:|---:|---:|---:|
| Reserved ONT WGS | WES | 68/79 | 69 | 72 | 5 / 1 |
| Reserved ONT WGS | WGS | 68/79 | 68 | 70 | 6 / 4 |
| Reserved ONT WGS | WES + WGS | 72/79 | 70 | 72 | 1 / 1 |
| Earlier RNA | WES | 71/87 | 69 | 72 | 3 / 2 |
| Earlier RNA | WGS | 68/87 | 64 | 74 | 8 / 2 |
| Earlier RNA | WES + WGS | 72/87 | 72 | 72 | 0 / 0 |
| Follow-up RNA | WES | 107/114 | 101 | 106 | 3 / 4 |
| Follow-up RNA | WGS | 107/114 | 95 | 108 | 5 / 4 |
| Follow-up RNA | WES + WGS | 108/114 | 109 | 109 | 2 / 1 |

The new caller reduced losses when adding RNA to a single library. The
follow-up WES result still fell by one. For WES, WGS and both DNA inputs
respectively, the 95% paired donor bootstrap intervals for the change from
adding RNA were −5.7 to +3.6, −4.5 to +6.0 and −1.9 to +4.1 percentage
points. All include zero. Two DNA assays plus RNA produced 109/114 in both
versions, with two errors and three withheld calls. Review rose from 62 to
63 loci, leaving one unflagged error instead of two.

On development DNA, adding ONT to both short-read assays still lost one
net call (157 to 156 of 177). The reserved HiFi subset had only eight
resolved loci, all exact with or without HiFi. These results do not
establish a consistent gain from additional libraries.

## Remaining confident errors

The 29 earlier RNA donors still had eight errors outside review across
87 labeled loci with both DNA assays and RNA. All eight received at least
0.95 model weight, five had unanimous calls and none had the correct set
in the top five. Seven had all the expected names in the candidate pool.
In a separate diagnostic rerun, adding the missing name to the pool for
the eighth case did not recover the labeled set. The unflagged errors in
reserved DNA and follow-up RNA were also HLA-C calls with unanimous
support and the expected names in the pool. This points to scoring and
reference discrimination as well as candidate discovery. No label was
added during benchmark prediction.

## Scope

The follow-up comparison used 75 newly linked public Geuvadis RNA
libraries from donors already in the DNA cohorts. Of 76 planned libraries,
one failed index verification. The scoring rules were fixed before testing
these new libraries. One library per donor was linked by archive metadata.
These alignment slices span builds and cannot test identity. This
benchmark uses known links and independent extraction assumptions.
It does not validate tumor-specific loss or predict clinical accuracy.
Keep the RNA groups and the earlier DNA results separate.

See the [inputs and reproduction steps](../benchmarks/README.md#shared-fragment-scoring).
The score files include donor-paired intervals, omitted-library results,
model-weight errors and the number of unflagged errors where a required
name was missing from the candidate pool.
