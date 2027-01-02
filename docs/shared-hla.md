# Shared HLA evidence

For the current model and its safeguards, see [adding RNA and long reads](hla-reliability.md).

Use `--joint-hla shared` to test the same candidate HLA-A, B and C genotypes
against the fragments in each identity-verified library. A normal genome
can support an allele discovered by another assay even if that allele
missed the genome's original shortlist. Calls are provisional. The
[consensus caller](joint-hla.md) remains the default for bare `--joint-hla`.

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
    --joint-hla shared --realign --hla-cache "$HOME/.cache/flyby/hla" \
    -o patient-shared.json.gz
```

Install `flyby[realign]` for the optional HLA-B recheck. For the Python API
use `profile_patient(manifest, sites_vcf, joint_hla="shared")`.
The same [manifest, fingerprint and mixture checks](patient.md) apply.
By default a single run, possible mixture, insufficient comparison or incompatible
donor blocks joint calling before HLA reference access. The patient path
requires a common build and normal DNA. A cutoff via `--as-of-day` applies
before discovery. Only representatives contribute, with no substitution
of excluded replicates in leave-one-out checks.

## Read the report

1. Start with `joint_hla.status`, `review_loci` and `excluded_replicates`.
   Compare `loci[gene].calls` with `normal_calls`, `consensus.loci[gene]` and
   `independent[run].loci[gene]`. A single name never establishes homozygosity.
2. `alternatives` lists up to five model leaders with log scores, reference
   credit, contributions relative to each library's best fit, and weights
   normalized over **all** tested sets. `gap` is the top log score separation.
   The model weights are uncalibrated. The model leader can differ from
   the reported call. A withheld call has an empty `calls` list.
3. `leader_support` gives first-only, second-only, shared and incompatible
   fragment counts for that leader. Some long fragments have fractional
   weight. `exclusive_fraction` is the first allele's share of exclusive
   support. `first_balance` is a model average conditional on the pair.
   Both are null without discriminating evidence. `normal_pair_support`
   shows the original pair when the leader differs.
4. `balance_comparison` names the pair used for comparison. This is the
   leading pair, or the original normal pair if a singleton leads.
   `exclusive_fraction_delta` subtracts the anchor fraction when both
   libraries have at least ten exclusive fragments. A shift of 0.30 or
   more, or an anchor minor fraction at most 0.10, triggers review.
   Capture, mapping and reference differences can all affect these values.
   They cannot establish a deletion, silencing, contamination or tumor ancestry.
5. Inspect `run_comparisons`, `leave_one_out`, `review_reasons`,
   `coding_aliases`, `excluded_runs` and `excluded_names`. Each omission
   reruns candidate discovery using only the remaining rankings. A call
   that depends on a single library merits particular scrutiny.

## Model and safeguards

Take the independent calls, HLA-B recheck, six eligible alternatives and
three screened alternatives per representative. Restrict names to the
anchor genomic panel. Test every unordered pair, including one-name sets.
More than 64 names gives `candidate_limit`. Recover collapsed coding suffixes
only from actual matching IPD entries. A library missing any required name
or contributing fewer than three usable fragments is excluded explicitly.

Reuse linked 21-mer signatures from ranking. For each name use the template
with greatest compatible support in that library. The genomic and coding
templates can differ. This model shares two-field names, without phasing
higher-resolution subtypes across samples. Only fragments compatible with
some panel template contribute. Long incompatible fragments split one
vote across local windows. Reusing those matches during omissions preserves
the windows needed if a whole-read match disappears. Patient observations
stay in memory and never enter the disk reference index.

Given first-allele fraction `f` and background parameter `e`, a first-only
fragment contributes `log(e + (1-e)f)`, a second-only fragment uses `1-f`,
a match to both contributes zero and a match to neither contributes
`log(e)`. Scale by `min(1, 100 / usable_fragments)` before marginalizing.
The error floor is 0.10 for ONT, 0.05 for unknown platforms and 0.01
otherwise. Integrate extra background at 0, 0.01 and 0.05 with weights
0.80, 0.15 and 0.05. This permits unexplained observations. The separate
DNA mixture screen estimates unrelated contamination where possible.

Normal DNA uses a balance grid from 0.05 to 0.95 with weights proportional
to `(f(1-f))^k` for k of 5 in exomes and 10 in genomes. Tumor DNA uses a
uniform grid including both endpoints. RNA gives more mass to either
endpoint, proportional to `1/sqrt((f+0.025)(1.025-f))`. All steps are 0.05.
Each normal assay and technology shares unit weight across visits. All
tumor DNA shares 0.6 and all RNA shares 0.4. Add the genomic reference's
bounded sequence-diversity credit once per allele slot, including both
slots for a singleton. This heuristic can favor common templates. It
does not estimate ancestry or population frequency.

Strong discordant normal pairs veto inference. Reporting a pair requires
ranked normal evidence. A [partial observation](hla-reliability.md) can
survive when a ranked RNA singleton confirms a fallback normal name. Ties, flat evidence across competing sets,
fewer than three normal fragments exclusive to either partner or a
singleton replacing a normal pair all withhold the pair. A proposed revision
from tumor or RNA cannot override a pair unanimously called by all retained
normals across at least two assay/technology groups and recovered by a
fresh normal-only comparison. That decision has status `normal_consensus`,
retains `model_calls` and lists `confirming_normals`. Review flags also
include small score gaps, ties or reversals before reference credit,
incomplete panels and selective realignment revisions.

## Evaluation

These results describe the original 0.2.31 model.

Counts are exact unordered two-field sets over resolved labels. Withheld
calls count as failures. All methods used the same public alignment slices
with optional short-read DNA HLA-B rechecking. The comparison uses known
donor links and assumes independent extractions. The slices span builds
and lack the genome-wide evidence required by the patient command.

| Group | Donors | Labeled loci | WGS | WES | RNA | Consensus | Shared |
|---|---:|---:|---:|---:|---:|---:|---:|
| DNA development | 134 | 288 | 239 | 243 | | 239 | 256 |
| DNA reserved | 172 | 260 | 232 | 230 | | 230 | 245 |
| Catalog challenge | 40 | 36 | 24 | 26 | | 24 | 27 |
| Earlier matched RNA | 12 | 36 | 28 | 30 | 30 | 31 | 31 |
| Additional matched RNA | 17 | 51 | 40 | 41 | 37 | 41 | 41 |

WGS and WES columns refer to Illumina. Combined DNA arms include ONT or
HiFi when available. Families in the reserved DNA arm were held out of
shared-score development. Their results with earlier callers were already
known. The gains are retrospective and specific to these inputs.

- On the 172 reserved donors, shared scoring gained 18 loci and lost three
  versus consensus. The difference was 5.8 percentage points with a paired
  donor bootstrap interval of 2.6 to 9.1 points. Exact counts were 57/62
  at A, 66/68 at B and 122/130 at C. It recovered 480/493 labeled names.
  The 15 misses included five withheld calls, both B misses among them,
  and ten wrong calls. Eleven misses had the expected set in the top five.
  Five errors escaped review. Treat even unflagged calls as provisional.
- On the reserved ONT subset, adding ONT to WGS and WES changed 72/79
  correct to 70/79. All eight labeled HiFi subset loci were correct with
  or without HiFi. Added evidence can hurt.
- The catalog arm had 19 donors with resolved loci and four families
  overlapping earlier groups. Shared scoring recovered 10/13 CIWD
  intermediate names and missed the only CIWD rare name.
- Adding RNA gave no net gain in either matched group. The 17 additional
  families had previously evaluated RNA and newly paired DNA. Initially,
  collapsed coding suffixes excluded RNA at 14 loci. Restoring those
  entries reduced exact calls from 41 to 39. Two HLA-C reversals motivated
  the replicated-normal safeguard. It restored both in the same data.
  This post hoc rule still needs independent validation.
- Median extra shared scoring time was 0.20 s per reserved donor on the
  local Mac, including consensus and omissions. This excludes ranking,
  alignment I/O, reference preparation and fingerprints. In development,
  reuse of fragment matches reduced median time from 0.54 s to 0.23 s
  with identical decisions for 134 donors. We replayed in-memory inputs
  from saved rankings and locally computed signatures for the DNA study,
  checked eight direct alignment reruns across assay combinations and ran
  both RNA arms directly. Timing is hardware and workload dependent.

In separate end-to-end controls, HCC1395 and COLO829 each had three
matching comparisons. HCC1395 showed marked normal imbalance and shifts
at all three loci. COLO829 retained B and C and withheld A for possible
dropout. The combined manifest gave six matches and nine conflicts and
blocked typing. These controls test handling of discordance without
establishing the cause or the accuracy of tumor-specific calls.

See the [reproduction commands](../benchmarks/README.md#shared-fragment-scoring).
