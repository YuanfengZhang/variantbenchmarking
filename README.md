<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-variantbenchmarking_logo_dark.png">
    <img alt="nf-core/variantbenchmarking" src="docs/images/nf-core-variantbenchmarking_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/variantbenchmarking)
[![GitHub Actions CI Status](https://github.com/nf-core/variantbenchmarking/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/variantbenchmarking/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/variantbenchmarking/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/variantbenchmarking/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/variantbenchmarking/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.14916661-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.14916661)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.1-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.1)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/variantbenchmarking)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23variantbenchmarking-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/variantbenchmarking)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

![HiRSE Code Promo Badge](https://img.shields.io/badge/Promo-8db427?label=HiRSE&labelColor=005aa0&link=https%3A%2F%2Fgo.fzj.de%2FCodePromo)

## Introduction

**nf-core/variantbenchmarking** is designed to evaluate and validate the accuracy of variant calling methods in genomic research. Initially, the pipeline is tuned well for available gold standard truth sets (for example, Genome in a Bottle and SEQC2 samples) but it can be used to compare any two variant calling results. The workflow provides benchmarking tools for small variants including SNVs and INDELs, Structural Variants (SVs) and Copy Number Variations (CNVs) for germline and somatic analysis.

The pipeline is built using [Nextflow](https://www.nextflow.io), a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker/Singularity containers making installation trivial and results highly reproducible. The [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html) implementation of this pipeline uses one container per process which makes it much easier to maintain and update software dependencies. Where possible, these processes have been submitted to and installed from [nf-core/modules](https://github.com/nf-core/modules) in order to make them available to all nf-core pipelines, and to everyone within the Nextflow community!

> [!IMPORTANT]
> This fork provides a local-reference entry point. Run the checked-out repository with `nextflow run .`,
> supply your own FASTA and FAI files, and use `-profile local,docker` to disable iGenomes reference lookup
> and remote institutional configuration. Start with the [local-file quick start](#usage) below;
> the upstream nf-core website does not document this fork's local-reference setup.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/variantbenchmarking.svg">
  <img alt="nf-core/variantbenchmarking metro map" src="docs/images/variantbenchmarking.svg">
</picture>

The workflow involves several key processes to ensure reliable and reproducible results as follows:

### Standardization and normalization of test (query/comparison) variants:

This initial step ensures consistent formatting and alignment of variants in test and truth VCF files for accurate comparison.

- Subsample if input vcf is multisample ([bcftools view](https://samtools.github.io/bcftools/bcftools.html#view))
- Homogenization of multi-allelic variants, MNPs and SVs to BND (including imprecise paired breakends and single breakends) ([variant-extractor](https://github.com/EUCANCan/variant-extractor))
- Reformatting VCF files from different SV callers ([svync](https://github.com/nvnieuwk/svync))
- Standardize SV variants to BND ([SVTK standardize](https://github.com/broadinstitute/gatk-sv/blob/main/src/svtk/scripts/svtk))
- Decompose SVs to BND [rtgtools svdecompose](https://cn.animalgenome.org/bioinfo/resources/manuals/RTGOperationsManual.pdf)
- Rename sample names ([bcftools reheader](https://samtools.github.io/bcftools/bcftools.html#reheader))
- Splitting multi-allelic variants([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
- Deduplication of variants ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
- Left aligning of variants ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
- Split SNVs and indels if the given test VCF contains both. This is only applicable for somatic analysis ([bcftools view](https://samtools.github.io/bcftools/bcftools.html#view))

### Standardization and normalization of truth (baseline) variants:

- Decompose SVs to BND [rtgtools svdecompose](https://cn.animalgenome.org/bioinfo/resources/manuals/RTGOperationsManual.pdf)
- Rename sample names ([bcftools reheader](https://samtools.github.io/bcftools/bcftools.html#reheader))
- Splitting multi-allelic variants ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
- Deduplication of variants ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
- Left aligning of variants([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))

### Ensemble (majority rule) approch to prepare truth variants:

When a "Gold Standard" (a high-confidence, validated set of variants) is not available, you can create a Proxy Ground Truth by looking for agreement between different tools. This is Majority Rule approach assumes that if multiple independent variant callers identify the same mutation, it is more likely to be a real biological variant rather than a technical error from a single pipeline. Only variants found by at least the minimum number of callers specified in your threshold are kept as the "truth" for the final benchmark.

If the `--ensemble/truth` threshold is set higher than 0, the pipeline performs the following steps:

- Merge small (SNVs and INDELs) using ([bcftools merge](https://samtools.github.io/bcftools/bcftools.html#merge))
- Merge Structural Variants using ([SURVIVOR merge](https://github.com/fritzsedlazeck/SURVIVOR/wiki))
- Consensus filtering the variants according to `--ensemble/truth`.

### Filtering options:

Applying filtering on the process of benchmarking itself might makes it impossible to compare different benchmarking strategies. Therefore, for whom like to compare benchmarking methods this subworkflow aims to provide filtering options for variants.

- Filtration of contigs ([bcftools view](https://samtools.github.io/bcftools/bcftools.html#view))
- Include or exclude SNVs and INDELs ([bcftools filter](https://samtools.github.io/bcftools/bcftools.html#filter))
- Size and quality filtering for SVs ([SURVIVOR filter](https://github.com/fritzsedlazeck/SURVIVOR/wiki))

### Liftover of vcfs:

This sub-workflow provides option to convert genome coordinates of truth VCF and test VCFs and high confidence BED file to a new assembly. Golden standard truth files are build upon specific reference genomes which makes the necessity of lifting over depending on the test VCF in query. Lifting over one or more test VCFs is also possible.

- Create sequence dictionary for the reference ([picard CreateSequenceDictionary](https://gatk.broadinstitute.org/hc/en-us/articles/360037068312-CreateSequenceDictionary-Picard)). This file can be saved and reused.
- Lifting over VCFs ([picard LiftoverVcf](https://gatk.broadinstitute.org/hc/en-us/articles/360037060932-LiftoverVcf-Picard))
- Lifting over high confidence coordinates ([UCSC liftover](http://hgdownload.cse.ucsc.edu/admin/exe))

### Statistical inference of input test and truth variants:

This step provides insights into the distribution of variants before benchmarking by extracting variant statistics:.

- SNVs, INDELs and complex variants ([bcftools stats](https://samtools.github.io/bcftools/bcftools.html#stats))
- SVs by type ([SURVIVOR stats](https://github.com/fritzsedlazeck/SURVIVOR/wiki))

### Benchmarking of variants:

Actual benchmarking of variants are split between SVs and small variants:

Available methods for germline and somatic _structural variant (SV)_ benchmarking are:

- Truvari ([truvari bench](https://github.com/acenglish/truvari/wiki/bench))
- SVanalyzer ([svanalyzer benchmark](https://github.com/nhansen/SVanalyzer/blob/master/docs/svbenchmark.rst))
- RTGtools (only for BND) ([rtg bndeval](https://realtimegenomics.com/products/rtg-tools))

> [!NOTE]
> Please note that there is no somatic specific tool for SV benchmarking in this pipeline.

Available methods for germline and somatic _CNVs (copy number variations)_ are:

- Truvari ([truvari bench](https://github.com/acenglish/truvari/wiki/bench))
- Wittyer ([witty.er](https://github.com/Illumina/witty.er/tree/master))
- RTG tools ([rtg cnveval](https://realtimegenomics.com/products/rtg-tools))
- Intersection ([bedtools intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html))

> [!NOTE]
> Please note that there is no somatic specific tool for CNV benchmarking in this pipeline.

> [!NOTE]
> Wittyer does not support BND type of variants. It is recommended to either exclude (filter) them out or convert them to other types before analysis.

Available methods for *small variants: SNVs and INDEL*s:

- Germline variant benchmarking using ([rtg vcfeval](https://realtimegenomics.com/products/rtg-tools))
- Germline variant benchmarking using ([hap.py](https://github.com/Illumina/hap.py/blob/master/doc/happy.md))
- Somatic variant benchmarking using ([rtg vcfeval --squash-ploidy](https://realtimegenomics.com/products/rtg-tools))
- Somatic variant benchmarking using ([som.py](https://github.com/Illumina/hap.py/tree/master?tab=readme-ov-file#sompy))
- Somatic or germline variant benchmarking using ([aardvark compare](https://github.com/PacificBiosciences/aardvark/blob/main/docs/compare.md))

> [!NOTE]
> Please note that using happ.py and som.py with rtgtools as comparison engine is also possible. Check conf/tests/test_ga4gh.config as an example.

### Intersection of benchmark regions:

Intersecting test and truth BED regions produces benchmark metrics. Intersection analysis is especially recommended for _CNV benchmarking_ where result reports may variate per tool.

- Convert SV or CNV VCF file to BED file, if no regions file is provided for test case using ([SVTK vcf2bed](https://github.com/broadinstitute/gatk-sv/blob/main/src/svtk/scripts/svtk))
- Convert VCF file to BED file, if no regions file is provided for test case using ([Bedops convert2bed](https://bedops.readthedocs.io/en/latest/content/reference/file-management/conversion/convert2bed.html#convert2bed))
- Intersect the regions and gether benchmarking statistics using ([bedtools intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html))

### Concordance analysis between test VCFs:

- Concordance analysis enables comparison of test VCFs with each other and it can be coupled to benchmarking analysis ([GATK4 concordance](https://gatk.broadinstitute.org/hc/en-us/articles/360040509811-Concordance))

### Comparison of benchmarking results per TP, FP and FN files

It is essential to compare benchmarking results in order to infer uniquely or commonly seen TPs, FPs and FNs.

- Merging TP, FP and FN results for happy, rtgtools, aardvark and sompy ([bcftools merge](https://samtools.github.io/bcftools/bcftools.html#merge))
- Merging TP, FP and FN results for Truvari and SVanalyzer ([SURVIVOR merge](https://github.com/fritzsedlazeck/SURVIVOR/wiki))
- Conversion of VCF files to CSV to infer common and unique variants per caller (python script)

### Reporting of benchmark results

The generation of comprehensive report that consolidates all benchmarking results.

- Merging summary statistics per benchmarking tool (python script)
- Plotting benchmark metrics per benchmarking tool (python scripts)
- Create visual HTML report for the integration of NCBENCH ([datavzrd](https://datavzrd.github.io/docs/index.html))
- Apply _MultiQC_ to visualize results

## Usage

### 1. Prepare local input files

Run the commands below from the root of **this checkout**. Nextflow and Docker must be installed.
The paths are portable examples: replace them with your own files, not a genome preset name.

```text
data/
  reference/
    GRCh38.fa
    GRCh38.fa.fai
  query/
    HG002.deepvariant.vcf.gz
    HG002.gatk.vcf.gz
  truth/
    HG002.small.vcf.gz
    HG002.high_confidence.bed
```

Use an uncompressed reference FASTA and its matching `.fai`. If the index does not exist, create it
once with `samtools faidx data/reference/GRCh38.fa` before starting the pipeline. Both FASTA and FAI
must exist; this entry point does not download a replacement reference or create a missing FAI.
The reference, query VCFs, truth VCF, and BED must use the same assembly and contig names
(for example, do not mix `chr1` and `1`).

Create `samplesheet.csv` with one row per query VCF:

```csv
id,test_vcf,caller
HG002_deepvariant,data/query/HG002.deepvariant.vcf.gz,deepvariant
HG002_gatk,data/query/HG002.gatk.vcf.gz,gatk
```

The truth VCF and confident-region BED are supplied separately using `--truth_vcf` and `--regions_bed`.
`--truth_id` identifies the truth dataset; it is not a selector for a sample in a multi-sample truth VCF.
See the [detailed input requirements](docs/usage.md) and [truth-set guidance](docs/truth.md).

### 2. Run small-variant benchmarking with local references

```bash
nextflow run . \
  -profile local,docker \
  -c conf/modern_happy.config \
  --input samplesheet.csv \
  --outdir results/local_small \
  --fasta data/reference/GRCh38.fa \
  --fai data/reference/GRCh38.fa.fai \
  --igenomes_ignore \
  --analysis germline \
  --variant_type small \
  --method happy,rtgtools \
  --truth_id HG002 \
  --truth_vcf data/truth/HG002.small.vcf.gz \
  --regions_bed data/truth/HG002.high_confidence.bed
```

- `--fasta` is the local reference file; `--fai` is its existing FASTA index.
- **Do not put a file path in `--genome`.** Values such as `GRCh37` and `GRCh38` are iGenomes lookup keys,
  not filenames. Omit `--genome` for this local-file command, or use `genome: null` in a parameter YAML.
- The `local` profile loads [conf/local.config](conf/local.config), sets `igenomes_ignore = true`,
  and clears `igenomes_base` and `custom_config_base`. The explicit `--igenomes_ignore` above
  makes the reference-source choice visible in the command.
- [conf/modern_happy.config](conf/modern_happy.config) pins HAPPY/PREPY to
  `ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha`. The `docker` profile already loads this configuration;
  the explicit `-c` above reapplies the same pin and is optional unless another configuration overrides it.
- `--variant_type small` and `--method happy,rtgtools` explicitly select the small-variant comparison;
  structural variants require the corresponding `structural` variant type and method.

### 3. Reuse the same settings in a parameter file

Save the following as `local.params.yaml`:

```yaml
input: samplesheet.csv
outdir: results/local_small
analysis: germline
variant_type: small
method: happy,rtgtools
truth_id: HG002
truth_vcf: data/truth/HG002.small.vcf.gz
regions_bed: data/truth/HG002.high_confidence.bed
fasta: data/reference/GRCh38.fa
fai: data/reference/GRCh38.fa.fai
genome: null
igenomes_ignore: true
custom_config_base: null
```

```bash
nextflow run . \
  -profile local,docker \
  -c conf/modern_happy.config \
  -params-file local.params.yaml
```

Use CLI parameters or `-params-file` for data paths and analysis settings. Use `-c` for execution and
process configuration, such as the container override shown above.

### Reference preparation, network access, and other entry points

Local reference files do **not** mean the entire workflow is automatically offline. Missing FASTA/FAI
files fail validation. Other required reference products, such as the RTG SDF for small-variant
comparison or a sequence dictionary for liftover, can still be generated from your local FASTA;
existing products can be supplied with `--sdf` and `--dictionary`.
Nextflow plugins, container images, and report assets may require separate preparation or network
access. `-preview` checks initialization without running the comparison tasks; it is not an accuracy
benchmark or a guarantee that all later dependencies are available.

Do not replace `nextflow run .` with `nextflow run nf-core/variantbenchmarking` when following this
fork's instructions: that selects the upstream project rather than this checkout. The upstream
`test` profile and [upstream test cases](docs/testcases.md) retain their original reference downloads;
they are separate from the local-reference entry point.

For structural variants, optional filters, local HG002 templates, and additional reference settings,
see the [usage documentation included in this repository](docs/usage.md). Portable HG002 YAML/CSV
templates are under [resources/hg002_benchmarking/](resources/hg002_benchmarking/); scripts are under
[scripts/hg002_benchmarking/](scripts/hg002_benchmarking/). Local data and private parameter files are
not distributed. The [upstream parameter documentation](https://nf-co.re/variantbenchmarking/parameters)
remains useful for general options, but the local-reference instructions above take precedence for this fork.

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/variantbenchmarking/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/variantbenchmarking/output).

This pipeline outputs benchmarking results per method besides to the inferred and compared statistics.

The summary reports can also be explored in interactive dashboards with [Depictio](https://depictio.github.io/depictio-docs/latest/); see the [usage documentation](https://nf-co.re/variantbenchmarking/usage#interactive-dashboards-with-depictio) for how to import them.

## Credits

nf-core/variantbenchmarking was originally written by Kübra Narcı ([@kubranarci](https://github.com/kubranarci)) as a part of benchmarking studies in German Human Genome Phenome Archieve Project ([GHGA](https://www.ghga.de/)).

We thank the following people for their extensive assistance in the development of this pipeline:

- Nicolas Vannieuwkerke ([@nvnienwk](https://github.com/nvnieuwk))
- Maxime Garcia ([@maxulysse](https://github.com/maxulysse))
- Georgia Kesisoglou ([@georgiakes](https://github.com/georgiakes))
- Sameesh Kher ([@khersameesh24](https://github.com/khersameesh24))
- Florian Heyl ([@heylf](https://github.com/heyl))
- Krešimir Beštak ([@kbestak](https://github.com/kbestak))
- Ata Jadidahari ([@AtaJadidAhari](https://github.com/AtaJadidAhari))
- Elad Herz ([@EladH1](https://github.com/EladH1))
- Victor Didier Perez ([@VictorDidier](https://github.com/VictorDidier))

## Acknowledgements

<a href="https://www.ghga.de/">
  <img src="docs/images/GHGA_short_Logo_orange.png" alt="GHGA" width="200"/>
</a>

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#variantbenchmarking` channel](https://nfcore.slack.com/channels/variantbenchmarking) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

If you use nf-core/variantbenchmarking for your analysis, please cite it using the following doi: [110.5281/zenodo.14916661](https://doi.org/10.5281/zenodo.14916661)

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
