---
title: Contributing
markdownPlugin: checklist
---

# `nf-core/variantbenchmarking`: Contributing guidelines

Hi there!
Thanks for taking an interest in improving nf-core/variantbenchmarking.

This page describes the recommended nf-core way to contribute to both nf-core/variantbenchmarking and nf-core pipelines in general, including:

- [General contribution guidelines](#general-contribution-guidelines): common procedures or guides across all nf-core pipelines.
- [Pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines): procedures or guides specific to the development conventions of nf-core/variantbenchmarking.

> [!NOTE]
> If you need help using or modifying nf-core/variantbenchmarking, ask on the nf-core Slack [#variantbenchmarking](https://nfcore.slack.com/channels/variantbenchmarking) channel ([join our Slack here](https://nf-co.re/join/slack)).

## General contribution guidelines

### Contribution quick start

To contribute code to any nf-core pipeline:

- [ ] Ensure you have Nextflow, nf-core tools, and nf-test installed. See the [nf-core/tools repository](https://github.com/nf-core/tools) for instructions.
- [ ] Check whether a GitHub [issue](https://github.com/nf-core/variantbenchmarking/issues) about your idea already exists. If an issue does not exist, create one so that others are aware you are working on it.
- [ ] [Fork](https://help.github.com/en/github/getting-started-with-github/fork-a-repo) the [nf-core/variantbenchmarking repository](https://github.com/nf-core/variantbenchmarking) to your GitHub account.
- [ ] Create a branch on your forked repository and make your changes following [pipeline conventions](#pipeline-contribution-conventions) (if applicable).
- [ ] To fix major bugs, name your branch `patch` and follow the [patch release](#patch-release) process.
- [ ] Update relevant documentation within the `docs/` folder, use nf-core/tools to update `nextflow_schema.json`, and update `CITATIONS.md`.
- [ ] Run and/or update tests. See [Testing](#testing) for more information.
- [ ] [Lint](#lint-tests) your code with nf-core/tools.
- [ ] Submit a pull request (PR) against the `dev` branch and request a review.

If you are not used to this workflow with Git, see the [GitHub documentation](https://help.github.com/en/github/collaborating-with-issues-and-pull-requests) or [Git resources](https://try.github.io/) for more information.

## Use of AI and LLMs

The nf-core stance on the use of AI and LLMs is that humans are still ultimately responsible for their submitted code, regardless of the tools they use.

If you’re using AI tools, try to stick by these guidelines:

- Keep PRs as small and focused as possible
- Avoid any unnecessary changes, such as moving or refactoring code (unless that is the explicit intention of the PR)
- Review all generated code yourself before opening a PR, and ensure that you understand it
- Engage with the community review process and expect to make revisions

For more detail, see the [blog post](https://nf-co.re/blog/2026/statement-on-ai) for a statement from the nf-core/core team.

### Getting help

For further information and help, see the [nf-core/variantbenchmarking documentation](https://nf-co.re/variantbenchmarking/usage) or ask on the nf-core [#variantbenchmarking](https://nfcore.slack.com/channels/variantbenchmarking) Slack channel ([join our Slack here](https://nf-co.re/join/slack)).

### GitHub Codespaces

You can contribute to nf-core/variantbenchmarking without installing a local development environment on your machine by using [GitHub Codespaces](https://github.com/codespaces).

[GitHub Codespaces](https://github.com/codespaces) is an online developer environment that runs in your browser, complete with VS Code and a terminal.
Most nf-core repositories include a devcontainer configuration, which creates a GitHub Codespaces environment specifically for Nextflow development.
The environment includes pre-installed nf-core tools, Nextflow, and a few other helpful utilities via a Docker container.

To get started, open the repository in [Codespaces](https://github.com/nf-core/variantbenchmarking/codespaces).

### Testing

Use the repository test runner for local parallel validation. It uses nf-test's native
shards without changing workflow inputs, parameters, assertions, or snapshots. New
pipeline tests are included automatically when they have the `pipeline` tag.

Requirements: Linux, Python 3.11 or newer (standard library only), Git, nf-test,
Nextflow, and the selected container runtime. The report adapter is tested against
nf-test 0.9.4; unsupported report formats fail explicitly. Executables are resolved
from `PATH`, or select nf-test with `--nf-test /path/to/nf-test`. The runner does not
install tools or pin a personal environment. Set `NXF_VER` to select Nextflow; actual
versions are recorded in the manifest.

```bash
# All pipeline-tagged tests, including real and stub cases
python tests/run_nf_test.py --jobs 4 --profile docker

# All repository tests discovered by nf-test.config
python tests/run_nf_test.py --all --jobs 4 --profile docker

# A file or directory; no implicit pipeline tag when paths are supplied
python tests/run_nf_test.py tests/germline_small.nf.test --jobs 2

# An explicit tag overrides the default pipeline selection
python tests/run_nf_test.py --tag structural --jobs 2

# Inspect and validate the complete shard plan without executing workflows
python tests/run_nf_test.py --plan-only --jobs 4

# The same execution and reporting contract, without cross-test concurrency
python tests/run_nf_test.py --jobs 1
```

Paths are relative to the checkout, not the shell's current directory. `--all` is
mutually exclusive with paths and tags. Repeated `--tag` options use nf-test's tag
semantics. Existing exclusions in `nf-test.config` remain authoritative. The runner
never assumes a fixed file list or test count. If fewer tests than workers are
selected, the effective worker count is reduced.

#### Resource and execution configuration

By default, the runner reserves 25% of visible CPUs and available memory, then
splits the remaining budget equally among active workers. CPU affinity and cgroup
v2 limits are respected. Override the **total** budget when sharing a host:

```bash
python tests/run_nf_test.py --all --jobs 4 --cpus 32 --memory-gb 120

# Optional site-provided execution wrapper
python tests/run_nf_test.py --jobs 4 --command-prefix 'execution-wrapper'
```

`--memory-gb` is in GiB. Every worker receives a local executor CPU/memory capacity
through `NFT_PARALLEL_CPUS` and `NFT_PARALLEL_MEMORY`. These limit scheduling only;
process CPU/memory requests, thread counts, resource limits, and time limits do not
change. Without these variables, direct nf-test execution is unchanged. Worker
capacity must accommodate the selected tests' largest task: the current test
profile allows tasks up to 4 CPUs and 15 GB. Reduce `--jobs` or choose a suitable
total budget on smaller machines. Actual task requests above worker capacity are
reported as failures, never silently reduced. These are scheduling budgets, not
kernel memory limits; leave headroom for JVMs, container overhead, and other users.

The command prefix applies to nf-test and its descendants, including discovery and
plugin setup. It is parsed as arguments, not evaluated by a shell. No command prefix is
imposed on other environments. Existing environment settings such as `NXF_VER`
and Java options are preserved; each worker gets its own Java temporary directory.

#### Reports, failures, and interruption

Each invocation creates a unique `.nf-test/parallel/<run-id>/` directory, or a new
checkout-local directory supplied with `--output-dir`. Existing output is never
overwritten. Work and temporary files stay under that run directory, not `/tmp`.

- `manifest.json`: source SHA-256 fingerprints, revision, tool versions, selection,
  test identities, shard assignments, commands, and resource budgets.
- `discovery/` and `plan-N/`: serial dry-run CSV/TAP/logs proving shard coverage is
  complete and disjoint; these are **not** successful workflow executions.
- `shard-N/`: isolated work, temporary files, stdout, nf-test log, raw CSV and TAP.
- `summary.json`: overall status, counts, diagnostics, timings, and original worker
  exit codes. `test.tap` is the aggregate execution report, absent in plan-only mode.

A worker failure does not stop other workers. Success requires every planned test
exactly once, consistent CSV/log/TAP identities and counts, no failures or skipped/
TODO tests, all worker exits zero, and unchanged source/snapshots. A missing,
truncated, or malformed report cannot become a pass. Exit codes:

| Code          | Meaning                                                                         |
| ------------- | ------------------------------------------------------------------------------- |
| `0`           | All tests passed, or a valid plan was produced with `--plan-only`               |
| `1`           | Test, execution-report, or source-integrity failure                             |
| `2`           | Invalid configuration, missing dependency, locked checkout, or failed discovery |
| `130` / `143` | Interrupted by SIGINT / SIGTERM                                                 |

The runner holds a checkout-local lock. Do not run overlapping bare `nf-test`
commands against the same checkout: those commands do not participate in this
lock and can overwrite nf-test's generated scripts. SIGINT/SIGTERM stops only
runner-owned process groups, retains evidence, and records an interrupted result.
There is no runner-imposed computation time limit and no automatic retry or
snapshot refresh. Keep the run directory for diagnosis; remove only your own
completed run directories once their evidence is no longer needed.

Parallel and serial modes use identical tests and assertions. Independent tests
run concurrently; each workflow's internal DAG is unchanged. A mismatch can still
expose pre-existing nondeterministic output or tool/runtime failures and must be
investigated rather than hidden by refreshing snapshots.

#### Runner regression tests and snapshot maintenance

The runner's offline CLI regression suite uses controlled fake executables and
needs no Nextflow, Docker, network access, or third-party Python packages. CI runs
it on every pull request:

```bash
python -m unittest discover -s tests/local -p test_parallel_nf_test_runner.py -v
```

Maintain assertions in the relevant `.nf.test` files when adding functionality.
The parallel runner deliberately provides no snapshot-update flags. Review real
output differences first, then update only the intended test with a separate,
non-overlapping nf-test command, and rerun validation without updates:

```bash
nf-test test tests/germline_small.nf.test --profile=+docker --updateSnapshot
python tests/run_nf_test.py tests/germline_small.nf.test --jobs 2
```

When you create a pull request with changes, GitHub Actions will run automatic tests.
Pull requests are typically reviewed when these tests are passing.

Two types of tests are typically run:

#### Lint tests

nf-core has a [set of guidelines](https://nf-co.re/docs/specifications/overview) which all pipelines must follow.
To enforce these, run linting with nf-core/tools:

```bash
nf-core pipelines lint <pipeline_directory>
```

If you encounter failures or warnings, follow the linked documentation printed to screen.
For more information about linting tests, see [nf-core/tools API documentation](https://nf-co.re/docs/nf-core-tools/api_reference/latest/pipeline_lint_tests/actions_awsfulltest).

#### Pipeline tests

Each nf-core pipeline should be set up with a minimal set of test data.
GitHub Actions runs the pipeline on this data to ensure it runs through and exits successfully.
If there are any failures then the automated tests fail.
These tests are run with the latest available version of Nextflow and the minimum required version specified in the pipeline code.

### Patch release

> [!WARNING]
> Only in the unlikely event of a release that contains a critical bug.

- [ ] Create a new branch `patch` on your fork based on `upstream/main` or `upstream/master`.
- [ ] Fix the bug and use nf-core/tools to bump the version to the next semantic version, for example, `1.2.3` → `1.2.4`.
- [ ] Open a Pull Request from `patch` directly to `main`/`master` with the changes.

### Pipeline contribution conventions

nf-core semi-standardises how you write code and other contributions to make the nf-core/variantbenchmarking code and processing logic more understandable for new contributors and to ensure quality.

#### Add a new pipeline step

To contribute a new step to the pipeline, follow the general nf-core coding procedure.
Please also refer to the [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines):

- [ ] Define the corresponding [input channel](#channel-naming-schemes) into your new process from the expected previous process channel.
- [ ] Install a module with nf-core/tools, or write a local module (see [default processes resource requirements](#default-processes-resource-requirements)), and add it to the target `<workflow>.nf`.
- [ ] Define the output channel if needed. Mix the version output channel into `ch_versions` and relevant files into `ch_multiqc`.
- [ ] Add new or updated parameters to `nextflow.config` with a [default value](#default-parameter-values).
- [ ] Add new or updated parameters and relevant help text to `nextflow_schema.json` with [nf-core/tools](#default-parameter-values).
- [ ] Add validation for relevant parameters to the pipeline utilisation section of `utils_nfcore_\_pipeline/main.nf` subworkflow.
- [ ] Perform local tests to validate that the new code works as expected.
  - [ ] If applicable, add a new test in the `tests` directory.
- [ ] Update `usage.md`, `output.md`, and `citation.md` as appropriate.
- [ ] [Lint](#lint-tests) the code with nf-core/tools.
- [ ] Update any diagrams or pipeline images as necessary.
- [ ] Update MultiQC config `assets/multiqc_config.yml` so relevant suffixes, file name cleanup, and module plots are in the appropriate order.
- [ ] If applicable, create a [MultiQC](https://seqera.io/multiqc/) module.
- [ ] Add a description of the output files and, if relevant, images from the MultiQC report to `docs/output.md`.

To update the minimum required Nextflow version, see the [Nextflow version bumping](#nextflow-version-bumping) section below. For more information about pipeline contributions, see [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines).

#### Channel naming schemes

Use the following naming schemes for channels to make the channel flow easier to understand:

- Initial process channel: `ch_output_from_<process>`
- Intermediate and terminal channels: `ch_<previousprocess>_for_<nextprocess>`

#### Default parameter values

Parameters should be initialised and defined with default values within the `params` scope in `nextflow.config`.
They should also be documented in the pipeline JSON schema.

To update `nextflow_schema.json`, run:

```bash
nf-core pipelines schema build
```

The schema builder interface that loads in your browser should automatically update the defaults in the parameter documentation.

#### Default processes resource requirements

If you write a local module, specify a default set of resource requirements for the process.

Sensible defaults for process resource requirements (CPUs, memory, time) should be defined in `conf/base.config`.
Specify these with generic `withLabel:` selectors, so they can be shared across multiple processes and steps of the pipeline.

nf-core provides a set of standard labels that you should follow where possible, as seen in the [nf-core pipeline template](https://github.com/nf-core/tools/blob/main/nf_core/pipeline-template/conf/base.config).
These labels define resource defaults for single-core processes, modules that require a GPU, and different levels of multi-core configurations with increasing memory requirements.

Values assigned within these labels can be dynamically passed to a tool using the `${task.cpus}` and `${task.memory}` Nextflow variables in the `script:` block of a module (see an example in the [modules repository](https://github.com/nf-core/modules/blob/bd1b6a40f55933d94b8c9ca94ec8c1ea0eaf4b82/modules/nf-core/samtools/bam2fq/main.nf#L30)).

#### Nextflow version bumping

If you use a new feature from core Nextflow, bump the minimum required Nextflow version in the pipeline with:

```bash
nf-core pipelines bump-version --nextflow . <min_nf_version>
```

#### Images and figures guidelines

If you update images or graphics, follow the nf-core [style guidelines](https://nf-co.re/docs/community/brand/workflow-schematics).

## Pipeline specific contribution guidelines

### HG002 local utilities and resource ownership

Supported HG002 utilities live in [`scripts/hg002_benchmarking/`](../scripts/hg002_benchmarking/), not inside the resource tree. Portable YAML/CSV templates stay under [`resources/hg002_benchmarking/`](../resources/hg002_benchmarking/). The local-only `README.md` and `RESULTS.md` in that directory are Git-ignored and are not distributed. Keep external inputs in the ignored private parameter directory (`.local/hg002/` by default, or `HG002_PARAMS_DIR`), and do not write host-specific paths into public templates.

Use the documented `small_region_*` mode names and `small_region/` input directory. Preserve the scientific distinction between real small-region data, nested stratification fixtures, and the synthetic `small_region_small_reordering_fixture`. SV refinement and ordinary bench remain separate modes. There are no old-name aliases. Audit scopes `small_region_stratified` and `reordering_fixture` are deliberately narrow, not aliases for all small-region modes.

Never regenerate retained payloads or indexes just because preparation-source signatures changed. Move VCF/TBI pairs together; preserve scientific settings, original output contents, history/run-name values, raw logs, and immutable audit manifests. Record new path mappings in new private migration evidence. Deleted task caches are not reconstructable from published results and do not establish resumability.

Local legacy build materials and GIAB stratification data are retained but excluded from distribution by Git ignore rules. Ignore alone does not untrack an existing file or erase Git history. A historical extraction manifest is not an installation check: validate the actual TSV and every referenced BED, fail on missing inputs, and do not auto-download or silently disable stratifications. New installations use a new destination and manifest path. Docker HAPPY/PREPY use the configured version-tagged GHCR image; do not restore an HG002-specific legacy container override.

For current local tests use the repository's existing `tests/local/` entry points; upstream nf-test fixtures remain separate and may download full references. Historical acceptance totals in the worklog and [English test-maintenance guide](../test_modified.md) must not be relabeled as a new run.
