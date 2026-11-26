# nf-core/variantbenchmarking: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarizes results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Preprocesses ](#preprocesses)
- [Liftover of truth sets](#liftover)
- [Input vcf statistics](#stats)
- [Benchmarking](#benchmarks)
  - [Truvari](#truvari)
  - [SVanalyzer](#svanalyzer)
  - [Wittyer](#wittyer)
  - [RTG-tools](#rtgtools)
  - [Happy](#happy)
  - [Sompy](#sompy)
  - [Aardvark](#aardvark)
  - [Intersect](#intersect)
- [Traceable benchmark VCFs](#traceable-benchmark-vcfs)
- [Summary statistics](#summary)
  - [Comparison of benchmarking results](#comparisons)
  - [Merged summary benchmark statistics](#tables)
  - [Plots](#plots)
  - [datavzrd HTML reports](#datavzrd)
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Preprocesses

<details markdown="1">
<summary>Output files</summary>

- `preprocess/`
  - `*.vcf.gz`: The standardized and normalized VCF files

</details>

Outputs from standardization, normalization and filtration processes saved. When any of `--sv_standardization`, `--preprocesses` or filtration applied to the input set of variants, the processed outputs will be saved into this directory.

### Liftover of truth sets

<details markdown="1">
<summary>Output files</summary>

- ## `liftover/`

- `preproces/liftover/`
  - `*.vcf.gz`: Lifted over variants
  - `*.bed`: Lifted over regions

</details>

If liftover applied to the truth set, the lifted over golden set variants (vcf.gz) and high confidence bed file saved here.

### Input VCF statistics

<details markdown="1">
<summary>Output files</summary>

- `stats/`
  - `bcftools/`
    - '\*.bcftools_stats.txt'
  - `survivor/`
    - '\*.stats'

</details>

bcftools stats applied into all variant types while survivor stats is only available for structural variants.

### Benchmarking

<details markdown="1">
<summary>Output files</summary>

-`benchmarks/`

- `truvari/`
  - `*.fn.vcf.gz` : False negative calls from comparison
  - `*.fn.vcf.gz.tbi` : False negative calls from comparison - index file
  - `*.fp.vcf.gz`: False positive calls from comparison
  - `*.fp.vcf.gz.tbi`: False positive calls from comparison - index file
  - `*.tp-comp.vcf.gz`: True positive calls from the comparison VCF
  - `*.tp-comp.vcf.gz.tbi`: True positive calls from the comparison VCF - index file
  - `*.tp-base.vcf.gz`: True positive calls form the base VCF
  - `*.tp-base.vcf.gz.tbi`: True positive calls form the base VCF - index file
  - `*.summary.json`: Json output of performance stats
- `svanalyzer/`
  - `*.distances`: Distances for comparisons
  - `*.falsenegatives.vcf.gz` : False negative calls from comparison
  - `*.falsepositives.vcf.gz`: False positive calls from comparison
  - `*.log`: Log of the run
  - `*.report`: Output report of performance stats
- `wittyer/`
  - `*.vcf.gz`: Calls from comparison
  - `*.vcf.gz.tbi`: Calls from comparison - index file
  - `*.json`: Json output of performance stats
- `rtgtools/`
  - `*.vcf.gz`: Calls from comparison
  - `*.vcf.gz.tbi`: Calls from comparison - index file
  - `*.fn.vcf.gz` : Contains variants from the baseline VCF which were not correctly called
  - `*.fn.vcf.gz.tbi` : Contains variants from the baseline VCF which were not correctly called - index file
  - `*.fp.vcf.gz`: Contains variants from the calls VCF which do not agree with baseline variants
  - `*.fp.vcf.gz.tbi`: Contains variants from the calls VCF which do not agree with baseline variants - index file
  - `*.tp.vcf.gz`: Contains those variants from the calls VCF which agree with variants in the baseline VCF
  - `*.tp.vcf.gz.tbi`: Contains those variants from the calls VCF which agree with variants in the baseline VCF - index file
  - `*.tp-baseline.vcf.gz`: Contains those variants from the baseline VCF which agree with variants in the calls VCF
  - `*.tp-baseline.vcf.gz.tbi`: Contains those variants from the baseline VCF which agree with variants in the calls VCF - index file
  - `*.non_snp_roc.tsv.gz`: Contains ROC data derived from those variants which were not represented as SNPs
  - `*.phasing.txt`: Contains phasing information
  - `*.snp_roc.tsv.gz`: Contains ROC data derived from only those variants which were represented as SNPs
  - `*.summary.txt`: Output summary of performance stats
  - `*.weighted_roc.tsv.gz`: Contains ROC data derived from all analyzed call variants, regardless of their representation
- `happy/`
  - `*.extended.csv`: Extended statistics
  - `*.metrics.json.gz`: JSON file containing all computed metrics and tables
  - `*.roc.all.csv.gz`: All precision / recall data points that were calculated
  - `*.roc.Locations.INDEL.csv.gz`: ROC for ALL indels only.
  - `*roc.Locations.INDEL.PASS.csv.gz`: ROC for PASSing indels only.
  - `*roc.Locations.SNP.csv.gz`: ROC for ALL SNPs only.
  - `*roc.Locations.SNP.PASS.csv.gz`: ROC for PASSing SNPs only.
  - `*.runinfo.json`: Log of the run
  - `*.summary.csv`: Output summary of performance stats
  - `*.vcf.gz`: Calls from comparison
  - `*.vcf.gz.tbi`: Calls from comparison - index file
- `sompy/`
  - `*.features.csv`: Calls from comparison
  - `*.metrics.json`: JSON file containing all computed metrics and tables
  - `*.stats.csv`: Output summary of performance stats
- `aardvark/`
  - `*.cli_settings.json`: JSON file for used parameters
  - `*truth.vcf.gz`: Labelled Calls from Truth
  - `*query.vcf.gz`: Labelled Calls from Query
  - `*.summary.tsv`: Output summary of performance stats

</details>

Benchmark results are created separately for each test vcf and for each method used.

### Summary statistics

<details markdown="1">
<summary>Output files</summary>

- `summary/`
  - `comparisons/`
    - `variant_type/`
      - `*.FN.csv`: Summarizes and compares variants from the baseline VCF of rtgtools which were not correctly called
      - `*FP.csv`: Summarizes and compares variants from the calls VCF of rtgtools which do not agree with baseline variant
      - `*.TP_base.csv`: Summarizes and compares variants from the baseline VCF of rtgtools which were correctly called
      - `*.TP_comp.csv`: Summarizes and compares variants from the calls VCF of rtgtools which do agree with baseline variant
  - `plots/`
    - `variant_type/`
      - `analysis_tool/`
        - `variant_metrics_*.html`: Interactive plots with on precision, recall and F1 per base
        - `upset_*.html`: Upset plots comparing your True Positives against False Positives and False Negatives to visualize intersection overlaps.
        - `*_lenght.FN.html`: Variant length distribution histogram specifically for False Negative calls.
        - `*_lenght.FP.html`: Variant length distribution histogram specifically for False Positive calls.
        - `*_lenght.TP_base.html`: Variant length distribution histogram specifically for True Positive baseline calls.
        - `*_lenght.TP_comp.html`: Variant length distribution histogram specifically for True Positive comparison calls.
  - `tables/`
    - `variant_type/`
      - `analysis_tool.variant_type.summary.csv`: Summary of performance stats from callers
  - `reports/`
    - `happy/`
      - `happy_report.html`: Standalone interactive HTML report generated with [ga4gh-happy-report](https://github.com/bag-cnag/ga4gh-happy-report) from the stratified hap.py `*.roc.all.csv.gz` results of all test VCFs (germline small variants only)

- ## `datavzrd/`

</details>
<summary>Output files</summary>

- `summary/`
  - `datavzrd/`
    - benchmark_tool
      - `static` : all static files necessary for datavzrd visualization
      - `test` : all data and plots necessary for datavzrd visualization
      - `index.html`: HTML file to open in the browser for datavzrd spesific tables and visualizations.

### References

<details markdown="1">
<summary>Output files</summary>

- `references/`
  - `dictionary`
    - `*.dict`: Dictionary file is the output of PICARD CREATESEQUENCEDICTIONARY. This file can be saved and reused further.
  - `sdf`
    - `*.sdf`: Sdf file is the output of RTGTOOLS FORMAT. This file can be saved and reused further.

</details>

Reusable reference files are saved in this directory.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Traceable benchmark VCFs

`<variant_type>/trace/` contains one pair of indexed VCFs per evaluated tool, across all queries. RTG `cnveval` produces category BEDs and is excluded. `<session-uuid>.<tool>.vcf.gz` groups native benchmark alleles; `.normed.vcf.gz` contains their normalized representations where verified. Both retain the original decisions. The unit of evidence is a member of `INFO/BENCH_OBS`, **not a VCF row**. A shared allele can have different outcomes in different comparisons. Neither absence nor a missing label implies a false negative.

Native decision files are published byte-for-byte under `trace/<session-uuid>/native/` with names `<query>-<caller>-<tool[_engine]>-vs_<truth>-<kind>-<YYYYMMDD>.<native extension>`, for example `HG004-pbsv-Truvari-vs_HG002-query_FP-20261125.vcf.gz`. The merged VCF references that basename; `traceInput.relative_path` locates the published file. Existing native indexes are published alongside their renamed evidence. CSV evidence remains CSV. Tool identity is separate from the caller; hap.py engine comes from its actual runinfo, not its configured default.

The UTC naming date is established once per session UUID and stored in `trace/<session-uuid>/run.json` plus the launch directory's `.nextflow/trace-runs/` registry. Resume reuses it, including across calendar days or task-cache cleanup. For old runs this is the first naming date, not a claim about the benchmark execution date. Preserve this metadata when moving outputs. Metadata tokens use percent-encoding for unsafe characters; INFO adds its own escaping layer. Conflicting names or existing native files with different bytes fail rather than overwrite.

Original/evaluated references are readable logical keys containing role, comparison, side, callset and original basename. Their `traceInput` URI/SHA mapping points to external inputs; they are not copies in the native evidence directory and portability of those external URIs is not guaranteed.

Each member has 13 pipe-separated fields, in order: comparison ID, query ID, baseline ID, side, callset ID, caller, native status, status, native evidence filename, one-based native record ordinal, one-based ALT index, source ID, and decision scope. Split members on commas, then fields on pipes **before** percent-decoding individual fields. A `record`-scope label on a multiallelic call is not an independently scored ALT. Schema v2 uses readable filenames as references; SHA-256 remains in the header and audit for integrity only. Schema v1 used SHA-256 in this position.

`INFO/BENCH_ORIGIN` also aligns positionally with `BENCH_OBS`. Its seven fields are mapping status, original file reference, original record ordinal, original ALT index, original record ID, original sample names, and evaluated record key. Ordinals and ALT indices are one-based. Split before percent-decoding; the evaluated record key and sample-name list have an additional escaping layer. The evaluated key contains an evaluated file reference, record ordinal, ALT index, record ID and sample names. Dots denote unavailable fields.

`EXACT_REPRESENTATION` requires the complete allele representation (including END and structural attributes) to match uniquely in both evaluated and original inputs. It does **not** establish transformation lineage or biological equivalence. `UNRESOLVED_NATIVE_REPRESENTATION`, `UNRESOLVED_EVALUATED_MAPPING` and `UNRESOLVED_ORIGINAL_MAPPING` retain observations without claiming an original-record attribution. In particular, som.py CSV evidence lacks sufficient native-record identity for this exact-VCF lookup. No nearest-position matching is used. The original sample list records file membership, not inferred sample attribution in multisample inputs.

Percent-encoded JSON `##traceInput` header entries and `.audit.json` identify original laboratory inputs, evaluated callsets and native benchmark files by URI and SHA-256. Original inputs are captured before preprocessing. Concordance follows the actual pair's callset IDs, not a global baseline. The audit includes provenance-status counts. Both output layers are checked against the joint multiset of `(BENCH_OBS, BENCH_ORIGIN)`, preserving duplicates.

`INFO/ALLELE_DETAIL` preserves symbolic/BND structural identity as percent-escaped fields: END, SVTYPE, SVLEN, SVINSSEQ, SEQ, STRANDS, CHR2, END2 and CT. Insufficiently specified symbolic alleles append their source identity to avoid false merging. Split on pipes before decoding. Tuple-valued native fields retain their tuple representation. This field remains present when normalization falls back to the native symbolic allele.

`INFO/NORM_STATUS` aligns positionally with `BENCH_OBS`. `RAW` denotes the unnormalized output. `VERIFIED_EQUIVALENT` means a unique equivalent representation was found on the same side of the comparison. `NO_UNIQUE_MAPPING` and `UNSUPPORTED_ALLELE` retain the native allele and decision. Normalization uses hap.py `pre.py` for small variants and Truvari `phab` for eligible structural variants. PHAB defaults to MAFFT, splits buffered connected regions into batches of at most 100, and uses a version-guarded Truvari 5.4.0 region-start anchor correction. Alignment failures and reference mismatches fail the task rather than silently falling back. It does not rescore variants. Compare the multiset of observations, not VCF row counts.

Example: retrieve per-observation FP and FN evidence from an indexed interval:

```bash
bcftools query -r chr1:1000000-3000000 -f '%CHROM\t%POS\t%INFO/BENCH_OBS\n' "$vcf" |
  awk -F '\t' '{n=split($3,m,","); for(i=1;i<=n;i++){split(m[i],f,"[|]"); if(f[8]=="FP" || f[8]=="FN") print $1,$2,f[2],f[4],f[8],f[9],f[10],f[11]}}'
```

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
