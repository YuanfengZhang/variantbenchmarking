# Test maintenance for local master

Date: 2026-11-04

## Scope

This document records the upstream-test repairs, reviewed snapshot changes, and
repository-level parallel test infrastructure in the local `master`
working tree before the subsequent privacy/portability cleanup, based on commit `633c043`. These changes have not been committed or
pushed. Passing full-suite results apply to that pre-cleanup working tree, including its repairs and
reviewed snapshots, not to the untouched commit or a remote CI run.

The original retained upstream run contained **87 tests: 70 passed and 17 failed**.
After diagnosis and maintenance, the final complete run passed **87/87**, with no
failures or skipped tests. The final run did not update snapshots.

The subsequent reference check and documentation task does **not** replace the
upstream tests' full-reference downloads. Local analysis and local small-region tests use
local references; the upstream nf-test fixtures intentionally retain their
original reference sources.

## 1. Reference behavior: local runs versus upstream fixtures

| Entry point                                                                     | Reference behavior                                                                                                                                                                 |
| ------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Local production analysis through `scripts/hg002_benchmarking/run_benchmark.sh` | Uses `-profile local,docker` and the selected local parameter YAML. The seven production modes explicitly select the local GRCh38 FASTA and FAI.                                   |
| Local small-region/test modes through the same script                           | Uses the same local profile and explicit project-local FASTA/FAI. The nine small-region modes use the small reference or the reordering fixture's reference.                       |
| Local-reference Python regressions                                              | Use self-contained local fixtures and real Nextflow `-preview` calls, including a local genome-map fixture under `test,docker`. They do not require a complete reference download. |
| Upstream nf-test suite through `tests/run_nf_test.py` or direct nf-test         | Keeps the existing `test` profile and test-defined reference fixtures. Adding `docker` does not enable `local`; these tests may still download full iGenomes references.           |

Production FASTA and FAI are supplied explicitly in private parameter files.
Their machine-specific locations are not distributed. The production modes are
`small_pass`, `small_all`, `sv_bench`, `sv_refine`, `sv_wittyer`, `sv_svanalyzer`,
and `sv_bnd`.

The small-region modes are `small_region_small`, `small_region_small_nested`,
`small_region_small_stratified`, `small_region_small_reordering_fixture`, `small_region_sv_refine`, `small_region_sv_bench`,
`small_region_sv_bnd`, `small_region_sv_svanalyzer`, and `small_region_sv_wittyer`. Their references
are under `resources/hg002_benchmarking/small_region/`; the reordering case uses
`small_region/reordering_fixture/reference.fa`.

Each configured private production and small-region parameter YAML explicitly sets
`igenomes_ignore: true` and `custom_config_base: null`.
[conf/local.config](conf/local.config) additionally sets `igenomes_base = null`.
[workflows/variantbenchmarking.nf](workflows/variantbenchmarking.nf) creates its
FASTA and FAI channels directly from the resolved parameters with
`checkIfExists: true`. Missing local references fail instead of being silently
replaced by a downloaded reference.

The earlier master-integration small-region launcher also supplied `conf/local.config`
explicitly, even though its profile argument was only `docker`. Retained
parameter dumps and staging symlinks corroborate the use of local references.
These historical records are reference-provenance evidence, not a claim that a
new whole-genome analysis was executed for this document.

This is a **local-reference contract**, not a claim that all profiles or all
resources are offline. `NXF_OFFLINE=true` alone does not establish reference
provenance, preinstall plugins or container images, or prevent every tool from
requesting report assets. The upstream `test,docker` path deliberately remains
separate from the local-reference entry points.

## 2. Test definitions changed and why

### Reference initialization and precedence

File: [tests/local/test_local_reference.py](tests/local/test_local_reference.py).

The existing integration tests were expanded to seven real Nextflow preview
checks. They cover:

- Resolving a genome preset's FASTA, FAI, and dictionary before schema validation.
- Keeping explicit FASTA, FAI, and dictionary values ahead of a genome preset.
- Rejecting missing FASTA files and missing FAI files.
- Rejecting omitted reference parameters and explicitly null reference values.
- Rejecting absent references through the pipeline's custom check even when
  schema validation is disabled in that specific regression case.

Fixtures include a minimal FASTA, FAI, dictionary, VCF, and samplesheet. Temporary
fixtures are created under the checkout's `.work/` and cleaned automatically.
These tests exercise the real pipeline entry point without executing analysis
tasks; they are not mocks of reference resolution.

The corresponding production repair was necessary, not a snapshot-only fix:

- [nextflow.config](nextflow.config): removed the high-priority
  `fasta = null`, `fai = null`, and `dictionary = null` defaults that masked the
  script-level preset defaults.
- [main.nf](main.nf): resolves reference defaults before importing the
  initialization utility tree and owns `getGenomeAttribute()`. This avoids
  caching a module parameter copy before reference resolution. Nextflow's
  explicit configuration/CLI parameter precedence is preserved.
- [subworkflows/local/utils_nfcore_variantbenchmarking_pipeline/main.nf](subworkflows/local/utils_nfcore_variantbenchmarking_pipeline/main.nf):
  no longer owns that helper; input validation remains enabled.

The preview fixture reproduces the old initialization failure and passes with
the repair. Disabling validation globally was not used to obtain a pass.

### PREPARE_REFERENCES

File:
[subworkflows/local/prepare_references/tests/main.nf.test](subworkflows/local/prepare_references/tests/main.nf.test).

The two existing real/stub SDF-generation cases now explicitly set
`variant_type = "small"`. Their purpose is to test small-variant RTG reference
preparation, so relying on the inherited structural default was incorrect.

A new structural-variant regression asserts all three conditions:

1. The workflow succeeds.
2. The SDF output is empty.
3. No process task is created.

This protects the intended behavior that structural comparisons do not trigger
an unrelated RTG SDF build. It is additional coverage, not an ignored failure.

### SV_VCF_CONVERSIONS and relocated svdecompose coverage

Files:
[subworkflows/local/sv_vcf_conversion/tests/main.nf.test](subworkflows/local/sv_vcf_conversion/tests/main.nf.test)
and [meta.yml](subworkflows/local/sv_vcf_conversion/meta.yml).

The `convert sv vcf with svdecompose` case, its obsolete RTG test tags, and the
`rtgtools/svdecompose` metadata component were removed from this subworkflow.
The stub case now selects `svync`, which remains a supported conversion here.

The reason is a responsibility change: svdecompose is performed during VCF
preparation, not by SV_VCF_CONVERSIONS. Coverage remains in
[PREPARE_VCFS_TEST](subworkflows/local/prepare_vcfs_test/tests/main.nf.test)
for the structural svdecompose path, and in
[PREPARE_VCFS_TRUTH](subworkflows/local/prepare_vcfs_truth/tests/main.nf.test)
for real and stub execution. Those retained tests passed. The old conversion
snapshot was removed because its test no longer belongs to that component, not
because svdecompose was exempted from testing.

### MERGE_REPORTS: explicit DTP/PTP semantics

File:
[modules/local/custom/merge_reports/tests/main.nf.test](modules/local/custom/merge_reports/tests/main.nf.test).

The real report-merging case now reads the generated CSV and checks actual
`TP_base`/`TP_comp` values, sorted by `TP_base`:

```text
[[21, 21], [22, 24], [65, 65]]
```

This locks down the SVAnalyzer mapping **DTP to TP_base, PTP to TP_comp**. A
changed digest alone would not explain or protect these biological semantics;
the explicit values detect a swapped mapping.

### HAPPY_BENCHMARK and SMALL_BENCHMARK: truth/query provenance

Files:
[subworkflows/local/happy_benchmark/tests/main.nf.test](subworkflows/local/happy_benchmark/tests/main.nf.test)
and
[subworkflows/local/small_benchmark/tests/main.nf.test](subworkflows/local/small_benchmark/tests/main.nf.test).

The real and stub HAPPY cases explicitly require the four output tags
`FN`, `FP`, `TP_base`, and `TP_comp`. They additionally require `TP_base` to
come from a `.truth.` file and `TP_comp` from a `.query.` file.

These assertions protect the truth/query assignment already implemented by the
integrated pipeline. The previous snapshots had those two true-positive output
labels reversed. The tests retain their existing snapshot/content checks.

### Somatic SV: normalize only unstable Truvari log fields

File: [tests/somatic_sv.nf.test](tests/somatic_sv.nf.test).

A complete serial run exposed four Truvari log MD5 mismatches even though the
workflow and its 54 tasks succeeded. Comparing two valid runs showed only
run-specific timestamps and absolute input directories changing.

Before hashing these four logs, the test now removes:

- The timestamp prefix at the start of each timestamped log line.
- Directory prefixes in the Params JSON fields `base`, `comp`, `includebed`,
  and `reference`.

It preserves input filenames, log levels, warnings, all other parameter values,
thresholds, and TP/FP/FN statistics. The test also asserts that exactly four
Truvari logs are covered. No broad log exclusion was added.

The extracted assertion was tested against both retained real runs. Changing a
TP value, adding a warning, changing a reference filename, or changing a
threshold still produces a mismatch. The final complete run passed the actual
nf-test assertion without updating its snapshot.

## 3. Snapshot maintenance and evidence

Nine snapshot files changed. Differences were inspected against successful
workflow outputs before targeted refreshes; unrelated snapshots were not
regenerated. Snapshot timestamps and recorded nf-test/Nextflow metadata also
reflect the actual refresh environment where applicable.

| Snapshot file                                                  | Reviewed reason for the change                                                                                                                                                                                                                                                                                              |
| -------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `modules/local/custom/merge_reports/tests/main.nf.test.snap`   | Real summary CSV digest follows the correct DTP/PTP mapping, independently checked by the numeric assertion above.                                                                                                                                                                                                          |
| `subworkflows/local/happy_benchmark/tests/main.nf.test.snap`   | Real/stub TP_base and TP_comp filenames and associated content follow truth/query provenance.                                                                                                                                                                                                                               |
| `subworkflows/local/small_benchmark/tests/main.nf.test.snap`   | The same HAPPY truth/query correction at the containing subworkflow level; unrelated methods were not refreshed.                                                                                                                                                                                                            |
| `subworkflows/local/sv_vcf_conversion/tests/main.nf.test.snap` | Stub output changes from svdecompose to svync; the obsolete relocated svdecompose snapshot is removed.                                                                                                                                                                                                                      |
| `tests/concordance.nf.test.snap`                               | Task count 91 to 97, plus `BCFTOOLS_SORT_SPLIT` and `BCFTOOLS_SORT_NORM` version entries for bcftools 1.22. Traces confirmed these existing sorting steps; tracked stable output content was unchanged.                                                                                                                     |
| `tests/default.nf.test.snap`                                   | SVAnalyzer real/stub task count 68 to 72 and `BCFTOOLS_SORT_NORM`. The real MultiQC summary digest matches the corrected CSV DTP/PTP values; stub stable content was unchanged.                                                                                                                                             |
| `tests/germline_small.nf.test.snap`                            | Real/stub task count 158 to 161, `BCFTOOLS_SORT_NORM`, and the already-integrated modern hap.py version `v0.3.16-alpha` instead of 0.3.15. Real summary, extended, ROC, and plot data were checked; all eight summary rows satisfy `TP_base + FN = TRUTH_TOTAL`. The ten stub ROC files are valid 21-byte empty gzip files. |
| `tests/somatic_snv.nf.test.snap`                               | Real/stub task count 95 to 99 and `BCFTOOLS_SORT_NORM`; tracked stable content digests were unchanged.                                                                                                                                                                                                                      |
| `tests/somatic_sv.nf.test.snap`                                | Task count 51 to 54 and `BCFTOOLS_SORT_NORM`; 28 additional published paths cover two Truvari bench directories and their contents, plus two top-level logs. Summary counts and the MultiQC CSV relationship were checked. Four log entries use the precise normalization described above.                                  |

The sorting steps and modern hap.py integration already existed in the pipeline
being tested. Snapshot maintenance records those reviewed differences; the
parallel runner did not add workflow tasks or change the comparison algorithms.

Targeted refreshes were followed by complete validation **without**
`--updateSnapshot` or `--cleanSnapshot`. The nine changed snapshots also retained
identical independently recorded SHA-256 checksums across the final full run.

## 4. Formal parallel execution infrastructure

The speed improvement is a repository tool intended for reuse by later branches,
not a machine-specific historical launcher.

| File                                                                                       | Change and reason                                                                                                                                                                                                                                                                                                 |
| ------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [tests/run_nf_test.py](tests/run_nf_test.py)                                               | New Linux/Python 3.11+ standard-library CLI. Dynamically discovers tests and uses native nf-test round-robin shards, rather than hard-coding the present eight pipeline cases or 87 total cases.                                                                                                                  |
| [tests/local/test_parallel_nf_test_runner.py](tests/local/test_parallel_nf_test_runner.py) | New 16-test offline CLI/subprocess regression suite. Tests actual worker overlap, discovery and selection, isolated environments, wrapper invocation, budgets, complete/disjoint shards, malformed/missing/skipped reports, nonzero exits, source/snapshot mutations, overwrite prevention, signals, and locking. |
| [tests/nextflow.config](tests/nextflow.config)                                             | Conditionally includes the parallel budget configuration only when both runner-provided environment variables are present. Direct nf-test configuration is unchanged otherwise.                                                                                                                                   |
| [tests/config/parallel.config](tests/config/parallel.config)                               | Sets only `executor.cpus` and `executor.memory` per worker. Prevents independent local executors from each assuming the entire host is available.                                                                                                                                                                 |
| [.github/workflows/linting.yml](.github/workflows/linting.yml)                             | Adds a separate offline runner-regression job for Python 3.11 and 3.15. The existing distributed nf-test workflow/matrix is unchanged.                                                                                                                                                                            |
| [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md#testing)                                       | Documents selection, dependencies, budgets, command-prefix support, reports, exit codes, locking, interruption, and separate snapshot maintenance.                                                                                                                                                                |

The runner defaults to the `pipeline` tag; `--all` selects the entire configured
suite. Serial discovery and shard planning must prove complete, disjoint test
coverage before workers start. Each worker has independent work, temporary and
Java temporary directories, logs, CSV, and TAP. A checkout lock prevents two
runner invocations from corrupting nf-test's generated files.

Success requires matching planned/executed identities and counts across CSV,
logs, and TAP, zero worker exit codes, no failed/skipped/TODO cases, and unchanged
source/snapshot fingerprints. Malformed or incomplete reports cannot become a
pass. Worker failures do not terminate the remaining workers. There is no
runner-imposed computation time limit, automatic retry, or snapshot-update
option.

Resource budgets limit **local executor scheduling**, not task requests or tool
threads. Workflow inputs, comparison settings, internal DAGs, process resource
requests, resource limits, and process time limits are not changed by sharding.
Configuration comparison under Nextflow 26.04.6 confirmed equivalence without
budget variables after normalizing only six existing runtime timestamp fields;
with budget variables, only the two executor capacity entries were added.

Example full-suite invocation (no site-specific wrapper required):

```bash
python tests/run_nf_test.py --all --jobs 4 --profile docker
```

This command still uses the upstream reference fixtures. It is not a command to
run the local HG002 production analysis. Bare nf-test commands do not participate
in the runner's checkout lock and must not overlap it on the same checkout.

## 5. Validation results and limitations

### Historical full-suite validation before privacy cleanup

Environment: **nf-test 0.9.4 / Nextflow 26.04.6 / `test,docker`**.

- Complete configured nf-test suite: **87 passed, 0 failed, 0 skipped**; runner
  and launcher exit codes both 0. All four worker exit codes were 0.
- All eight pipeline workflows succeeded with no failed tasks: concordance 97;
  SVAnalyzer real/stub 72 each; germline small real/stub 161 each; somatic SNV
  real/stub 99 each; somatic SV 54.
- All **536 source/snapshot fingerprints** were identical before and after
  execution. Aggregate TAP and per-worker CSV/log/TAP identities were checked.
- The four workers had 22, 22, 22, and 21 cases. Each received 30 CPUs and 123 GiB;
  real Nextflow task-monitor logs confirmed the budgets were effective.
- Four pipeline cases overlapped for **1,722.617 seconds**. This was actual
  workflow execution, not merely a parallel dry-run.
- End-to-end runner time was **4,588.875 seconds (76 min 29 s)**, including about
  134 seconds of discovery/planning. A preceding serial run took 5,669.786 seconds;
  the apparent reduction was 19.06%. Network conditions were not controlled, so
  this is not a benchmark or a guaranteed speedup. Full-reference downloads
  remained a major bottleneck and their time was not subtracted.
- The complete local Python regression suite passed **63/63**, including the 16
  parallel-runner tests. Ruff, repository-pinned Prettier 3.9.10, CI YAML parsing,
  and `git diff --check` passed.

"Complete" follows the existing discovery rules in [nf-test.config](nf-test.config).
Its pre-existing exclusions for imported `modules/nf-core/**/tests/*` and
`subworkflows/nf-core/**/tests/*` remain in place. This result does not include
those excluded imported test suites, every possible runtime/profile combination,
or a newly executed full-genome production analysis.

### Follow-up local-reference confirmation

The reference check requested after full-suite acceptance also passed. This was
an additional reference-provenance check, not another complete upstream suite:

- All **16 parameter YAML files** (7 production and 9 small-region) select readable,
  existing local FASTA/FAI files. Basic FAI structure and sequence-offset checks
  passed for all three distinct reference pairs, including the 194-contig
  production FASTA. Shared reference files were read, not regenerated.
- **18/18 real Nextflow previews passed**: all 16 parameter sets under
  `local,docker`, plus the small and structural small-region sets under
  `local,test,docker`. Isolated parameter dumps preserved each YAML's exact FASTA
  and FAI and resolved `igenomes_ignore=true`, `igenomes_base=null`, and
  `custom_config_base=null`. No analysis task was submitted.
- The seven existing reference regressions passed again in **59.054 seconds**,
  covering explicit-reference priority, preset/dictionary resolution, and
  missing/omitted/null rejection.
- Thirty-two retained historical parameter dumps also recorded local reference
  paths with automatic iGenomes selection disabled. Together with existing
  staging symlinks, these corroborate reference provenance; they do not certify
  that every historical analysis completed successfully.
- Before and after these checks, the **536-file source/snapshot fingerprint
  matched the successful full-suite manifest exactly**. The follow-up changed no
  production code, test definition, upstream fixture, or snapshot.

### Known intermittent report-export failure

A preceding serial run finished with 85/87 passing. Germline small real and
somatic SNV real each lacked 39 MultiQC static plot files after a Kaleido export
timeout, although their workflows completed with no failed tasks. This happened
before parallel acceptance and was not hidden by removing assertions or
refreshing snapshots to omit plots.

In the final parallel run, both cases passed the original assertions and each
produced all 39 plots: 13 PNG, 13 SVG, and 13 PDF. This establishes success for
that run, **not** a root-cause fix for an intermittent MultiQC/Kaleido problem.
No MultiQC or hap.py source/image changes were made during this test maintenance.

### What was deliberately not changed

- Upstream complete-reference download fixtures, genome builds, input VCFs,
  truth sets, and comparison thresholds were not replaced to obtain a pass.
- `tests/.nftignore` and the existing nf-test discovery exclusions were not
  expanded; failed cases were not newly ignored or marked skipped.
- Schema validation was not disabled in the production path. The isolated
  validation-disabled regression checks that the custom safeguard still works.
- hap.py source and images were not patched or rebuilt as part of these repairs.
  Snapshots reflecting modern hap.py should not be confused with the earlier,
  separately completed hap.py integration.
- The final full run did not update assertions, snapshots, or source while
  executing. The reference-confirmation/documentation follow-up does not change
  production code, test definitions, fixtures, or snapshots.
- No commit or push was made, and the new GitHub Actions job has not been run
  remotely. Local success is not a claim that remote master CI is green.

## 6. Privacy cleanup and portable local configuration

A subsequent cleanup separates public templates from machine-specific inputs:

- The 16 HG002 parameter templates and seven samplesheets contain relative
  project paths or unset external-input fields, not private host locations.
- Actual configured inputs remain in a Git-ignored private directory. The HG002
  launcher defaults to `.local/hg002`, accepts `HG002_PARAMS_DIR`, and selects
  Nextflow through `PATH` or `NEXTFLOW_CMD`. Missing private parameters fail
  before launching Nextflow. The local profile still rejects missing references
  and disables implicit iGenomes replacement downloads.
- Input preparation and reference audits require explicit input arguments.
  small-region generators read and write private parameters rather than overwriting
  tracked templates. Importing preparation code does not start data preparation.
- The nf-test runner exposes a generic `--command-prefix` argv wrapper. No
  deployment-specific command, endpoint, or shell evaluation is embedded.
- Original inputs, published outputs, images, migration materials, raw reports,
  logs, fingerprints, and private configuration remain local and Git-ignored.
  Only verified reproducible caches are eligible for deletion; targets needed
  by retained output symlinks are preserved. Removed task caches cannot support
  the corresponding historical `-resume` operations.

The 87/87 upstream acceptance, 63/63 local regressions, and 536 unchanged file
fingerprints above are **historical pre-cleanup results**. This cleanup
intentionally changes launchers, local tests, templates, and documentation; the
current tree is not claimed to match that old fingerprint manifest. Its local
regressions and representative reference previews are checked separately; the
complete upstream download-based suite is not rerun for this cleanup.

### Validation of the portable configuration changes

The preceding portability-stage local regression run passed **80/80**, with no failures or skipped
cases (83.029 seconds). This includes 13 HG002 launcher tests, 16 parallel-runner
CLI tests, eight private-configuration tests, and five provenance/template tests.
The latter exercise the collector entry point with checkout-relative CSV paths,
relative and external private directories, and verify all 16 public output
locations against the existing audit convention. Relative paths use the checkout
root; external paths remain absolute only in the ignored provenance output.
All 16 configured private parameter sets preserved their original scientific
settings and readable inputs. Three representative real Nextflow previews
(production, small small-region, and SV small-region) preserved the original local FASTA/FAI,
disabled iGenomes replacement, and submitted no analysis tasks. The nine
previously reviewed snapshots were unchanged. These checks do not replace a new
complete upstream nf-test run.

Input preparation is separate from reuse of retained inputs: a changed script
SHA-256 does not authorize overwriting an older manifest or regenerating valid
retained data. Public output templates retain the relative root expected by the
audit scripts. Historical task-cache and local candidate-image descriptions are
explicitly labeled as historical rather than current deployment instructions.

## 7. Retained evidence and distribution boundary

Original baseline reports, targeted and full-suite CSV/TAP/logs, shard manifests,
reference-preview reports, parameter dumps, and integrity audits are retained as
private local evidence, not shipped as repository documentation or linked to
machine-specific run directories. The supported upstream entry point remains
`tests/run_nf_test.py`. Local HG002 usage and results remain in the
Git-ignored `resources/hg002_benchmarking/README.md` and `RESULTS.md`; these
local-only guides are not distributed.

Git ignore rules prevent accidental addition of untracked local assets. They do
not hide tracked content or erase previous commits. This cleanup sanitizes the
current deliverable tree, does not rewrite Git history, and does not commit or
push changes. Existing private-path content in older commits requires a
separate history/publication decision before distributing that history.

## 8. Formal scripts and small-region migration

All supported HG002 utilities now live in
[scripts/hg002_benchmarking/](scripts/hg002_benchmarking/); no compatibility
launcher is left in the resource tree. The four generators are
`make_small_region_inputs.py`, `make_small_region_sv_inputs.py`,
`make_small_region_stratified_inputs.py`, and
`make_small_region_reordering_fixture.py`. Public YAML/CSV templates remain in
`resources/hg002_benchmarking/`; effective machine configuration defaults to the
ignored `.local/hg002/` or an explicit `HG002_PARAMS_DIR`.

The nine modes listed in section 1 are the only supported small-region names.
`small_region_small_reordering_fixture` is a synthetic three-record ordering
regression, not a real HG002 accuracy result. Nested and official-stratified
small-variant modes reuse `small_region_small` inputs. Structural modes use their
own CSV/VCF basenames and the shared `small_region_sv.bed`.
`small_region_sv_refine` and `small_region_sv_bench` remain scientifically distinct.
Audit scopes are `small_region_stratified` (only the official-stratified
small-region mode), `reordering_fixture`, `sv`, and `all`; production-only
collector/report CLIs still accept only the seven production modes.

The migration moved 42 input files without rebuilding VCFs or indexes: 32 also
changed basename and ten changed only their parent directory. Eighteen public
and private parameter YAMLs, nine outer output-mode directories, and 52 outer
log/state filenames were renamed. At the migration checkpoint, SHA-256
verification preserved all 2,208 checked files byte for byte, including payloads,
indexes, original output contents, logs, run-name values, history, audit JSON,
and manifests. After real QA, the 2,207 files other than history still have
unchanged SHA-256 values. History preserves its original 159,731-byte prefix
exactly and only appends this round's QA records; the entire post-QA history is
not claimed to be byte-identical. Scientific non-path fields in 32 YAMLs and
non-path columns in 21 CSVs were checked separately.
Historical embedded paths and UUIDs retain their original meaning; the move
does not recreate deleted task caches or establish resumability. New private
migration evidence records the old/new path map without changing old manifests.

Legacy local image-build materials and GIAB stratification data are retained
locally and ignored rather than deleted; they are not part of the current
distribution or supported test entry points. Eleven previously tracked build
files were removed only from Git's index; the physical files and their SHA-256
values are unchanged. Neither resource scope had any physical deletion. This
does not erase older commits, and no commit or push was performed. The historical extraction manifest
remains unchanged at SHA-256
`1ac02aa09b6dfddc8cd92e31e3b75d642fc7b28ae5a422abb31c562750759ab7`.
Its existence is not an installation check. All 16 effective private parameter
sets currently have empty missing-input lists, including official-stratified
modes, but this static check is not a new workflow acceptance. Other checkouts
must install and validate their inputs explicitly. Missing required
stratifications fail before Nextflow starts; there is no automatic download,
parameter clearing, or unstratified fallback. Newly prepared resources use new
destination and manifest paths rather than overwriting historical evidence.

Current Docker HAPPY/PREPY tasks use
`ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha`, a version tag pin, not a digest pin.
The HG002 override no longer replaces them with the historical combined image;
other tool images are unchanged. Historical manifests are not rewritten to claim
that this image produced older metrics. Preparation-source SHA changes do not
authorize regeneration of retained inputs.

No HG002 scoring analysis tasks or complete upstream download-based suite were
run for this migration. Real initialization previews and configuration parsing
were checked without analysis tasks. The earlier 87/87 and 80/80 totals remain
historical; the final coordinated acceptance below is based on new evidence,
not inferred from renamed directories or old success logs.

### Real single-sided stratification rejection checks

Two real Nextflow initialization checks retained only `stratification_bed` or
only `stratification_tsv`, respectively. Both exited with status 1 and reported
`Please specify --stratification_bed and --stratification_tsv together`, with
zero analysis tasks submitted. These checks establish rejection of single-sided
stratification parameters; they are not a complete scoring run, a scientific
stratification validation, or proof of missing-BED-file handling. The final
complete local regression total below comes from the coordinated rerun, not an
earlier intermediate run.

### Final coordinated acceptance (2026-11-04)

- The final complete `tests/local` run passed **112/112** in **91.225 seconds**,
  with `OK`, exit status 0, and zero failures, errors, or skipped tests. The
  standard-library-only runner regressions separately passed **17/17**. The
  outside-checkout working-directory case with a relative `HG002_PARAMS_DIR`
  was repaired and included in the final rerun.
- **3/3 real offline previews** passed: `small_pass`, `small_region_small`, and
  `small_region_sv_bench`. The configured local FASTA/FAI were unchanged,
  iGenomes replacement was disabled, and zero analysis tasks were submitted.
- **4/4 real Docker configuration parses** passed for `docker`, `test,docker`,
  `local,docker`, and `local,test,docker`. HAPPY/PREPY resolved to the configured
  GHCR version tag; zero analysis tasks were submitted.
- **2/2 real single-sided stratification checks** rejected the invalid inputs
  as described above, with zero analysis tasks submitted.
- All **79 snapshots** remained unchanged during this round, and checks of
  **617 delivered files** passed. This is not a rerun of the historical 87/87
  upstream download-based suite or a new HG002 scoring acceptance.
- Source, configuration, and data were frozen before this final documentation
  update. Original scientific results and immutable audit evidence were not
  rewritten.
