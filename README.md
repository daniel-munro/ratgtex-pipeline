# RatGTEx Pipeline

This is the code used to process data for the [RatGTEx Portal](https://ratgtex.org). It is built on [Snakemake](https://snakemake.github.io/), a Python-based framework for reproducible data analysis. Since things might not work the first time with a new dataset, it makes it easy to process data iteratively. You can run part of the pipeline on a subset of the data, and then run it on the full dataset without regenerating existing files.

The main steps of the pipeline are:

1. Align RNA-Seq reads using [STAR](https://github.com/alexdobin/STAR).
2. Check for and fix sample mixups.
3. Quantify RNA phenotypes using [Pantry](https://github.com/PejLab/Pantry).
4. Map cis-eQTLs and trans-eQTLs using [tensorQTL](https://github.com/broadinstitute/tensorqtl) in various modes. Some of these are built into the Pantry Pheast module, while others are run in the main RatGTEx snakemake pipeline.
5. Compute TWAS weights for all RNA phenotypes using the Pantry Pheast module. These are used for the Rat TWAS Hub.
6. Calculate cis-eQTL effect size (allelic fold change) using [aFC.py](https://github.com/secastel/aFC).

## Setup

### Software environment

RatGTEx orchestration requires Python with PyYAML and Snakemake with the Slurm executor plugin. Alignment/QC and supplementary QTL rules also use the tools invoked in `steps/` (including STAR, samtools, bcftools, PLINK, GATK, pandas, pysam, NumPy, fastparquet, bgzip, and tabix). Use your installed scientific software environment for those rules. Pantry supplies its own environment specifications; see its documentation for phenotyping and Pheast dependencies.

For `qtl_extra`, launch Snakemake from the RatGTEx environment with `use-conda: true` in the profile (or `--use-conda`). Snakemake runs `tensorqtl_cis_nominal` and `tensorqtl_trans` in the existing `pheast` Conda environment, which needs tensorQTL and a pandas Parquet engine such as PyArrow. Significant-pair extraction, expression assembly, and aFC use the launch environment.

### Other software

To get `aFC.py`:

```
cd tools
git clone git@github.com:secastel/aFC.git
```

### Snakemake profile

When you run snakemake, you specify a profile that determines how steps get run. Here is the config file I use on a computing cluster with slurm scheduling:

`~/.config/snakemake/slurm/config.yaml`:

```yaml
executor: slurm
default-resources:
  runtime: "4h"
  mem_mb: 8000
  slurm_account: "our-account"
  slurm_partition: "our-cpu-partition"
  slurm_extra: "'--mail-type=FAIL --mail-user=my@email.address'"
set-resources:
  # `tasks_per_gpu: 0` prevents the error `srun: fatal: SLURM_TRES_PER_TASK is mutually exclusive with --ntasks-per-gpu and SLURM_NTASKS_PER_GPU`
  tensorqtl_cis:
    slurm_partition: "our-gpu-partition"
    gres: "gpu:1"
    tasks_per_gpu: 0
  tensorqtl_cis_independent:
    slurm_partition: "our-gpu-partition"
    gres: "gpu:1"
    tasks_per_gpu: 0
  tensorqtl_trans:
    slurm_partition: "our-gpu-partition"
    gres: "gpu:1"
    tasks_per_gpu: 0
  tensorqtl_cis_nominal:
    slurm_partition: "our-gpu-partition"
    gres: "gpu:1"
    tasks_per_gpu: 0
use-conda: true
latency-wait: 60
```

This uses the `snakemake-executor-plugin-slurm` Snakemake plugin. The `tensorqtl` steps should be run on GPU for reasonable runtime, so they are specified by name here to override the default resources. Adjust as needed for your cluster. Additional resources are specified within some of the snakemake rules, which are passed to slurm when those jobs are submitted. Alternatively, you can run snakemake on an interactive node.

### Configuration

`config/config.yaml` defines source **datasets**, analysis **tissues**, the shared genotype panel, modalities, reference files, and Pantry settings.

- A **dataset** is a tissue-specific sequencing collection from a source study, such as NAcc1.
- A **tissue** is the tissue-level analysis assembled from one or more datasets, such as NAcc from NAcc1–4 or Brain from Brain alone.
- The **genotype panel** is the shared round 11.3 PGEN fileset selected by `genotypes.panel`. Its indexed VCF serves alignment, QC, and aFC; tissue PLINK files serve Pantry.

The `tissues` mapping explicitly connects each tissue to its constituent datasets.

```yaml
version: "v5"
default_stage: align
tissues:
  IL: [IL]
  NAcc: [NAcc1, NAcc2, NAcc3, NAcc4]
datasets:
  IL:
    read_length: 100
    fastq_path: "fastq/IL_LHb_NAcc_OFC_PL"
    paired_end: false
  # Define each NAcc source dataset here too.
```

Only datasets referenced by `tissues` are selected. `modalities` defines each phenotype's Pantry producer and grouping. With `cross_modality: true`, Pheast uses the combined BED for grouped cis-QTL mapping and the individual modalities for TWAS.

`pantry.source` identifies the installed Pantry v2 checkout whose workflows the runner invokes. `pantry.phenotyping` and `pantry.pheast` supply settings for generated project configs; `pantry.merge_products` declares the reusable sample-level products for each producer. Optional producer settings can be supplied under `pantry.phenotyping.modality_groups.<producer>`; output file lists are generated from `modalities`.

The checked-in configuration selects v5 and round 11.3 genotypes for all datasets. Source genotypes and metadata live in `geno/`, and the genome FASTA, its companion index and dictionary, and source GTF live in `ref/`. The workflow writes release-specific genotype and reference products under `v5/geno/` and `v5/ref/`. Prepare the v5 dataset sample lists and FASTQ maps before setup. Paths in the main config are relative to the RatGTEx repository; generated Pantry configs use absolute input paths.

The release configuration lives in `config/`. The release directory groups working files by stage.

```text
v5/
    samples/                     # rat_ids-<name>.txt and fastq_map-<name>.txt
    star_out/<dataset>/           # genotype-aware BAMs, indexes, STAR logs
    qc/<dataset>/                 # quality and identity results
    qc/reports/                   # release-wide reports
    geno/                         # release panel, VCFs, LD reference, and tissue PLINK filesets
    ref/                          # generated indexes and annotation products
    pantry/                       # manifests, phenotyping/, and pheast/
    qtl_extra/<tissue>/            # supplementary QTL and aFC outputs
```

`config/` contains the authoritative processing configuration and generated ID lists.

```text
config/
    config.yaml       # Authoritative processing configuration
    tissue_info.tsv   # Tissue names, anatomical categories, and colors
    datasets.txt      # Generated list of selected source datasets
    tissues.txt       # Generated list of tissue-level analyses
```

### Dataset-specific input files

#### FASTQ files

The RNA-seq FASTQ files can be single-read or paired-end. There can be more than one file or file pair per sample, and all will be used.

#### `{version}/samples/fastq_map-{dataset}.txt`

A tab-delimited file with no header containing the paths to each FASTQ file and the rat IDs they correspond to. Or, for paired-end reads, each row contains the first FASTQ path, second FASTQ path, and rat ID per file pair.

- If multiple files map to the same ID, i.e. the ID appears in multiple rows, reads from those files will be aligned into one BAM file.
- You can use the `fastq_path` parameter in `config/config.yaml` to specify the encompassing directory as an absolute or relative path. That way the FASTQ map can just contain the remainder of the path to each file (including any subdirectories as necessary).
- Any listed files whose rat IDs are not in `{version}/samples/rat_ids-{dataset}.txt` will be ignored.
- If a dataset includes a mix of single-end and paired-end samples, omit `paired_end` from the dataset config so the pipeline infers pairing per row.

#### `{version}/samples/rat_ids-{dataset}.txt`

A file listing the rat IDs for the dataset, one per line. This list determines which samples are included in the processing.

## Running

Start by supplying `{version}/samples/rat_ids-{dataset}.txt` and `{version}/samples/fastq_map-{dataset}.txt` for every selected **source dataset**. For existing datasets, copy these from `samples/rat_ids_current/rat_ids-{dataset}.txt` and `samples/fastq_map_current/fastq_map-{dataset}.txt`. The current list/map files are the source of the derived sample tracking tables, not outputs generated from those tables. New datasets require list/map inputs derived from their sequencing metadata. For a tissue containing a single source dataset, those files also serve as the tissue's files.

Then proceed in the order below. General setup assembles **combined-tissue** lists/maps (e.g. NAcc from NAcc1–4); alignment uses the source-dataset inputs. Pantry projects are created after identity review.

| Step | Stage or manual action | Result / prerequisite |
| ---- | ---------------------- | --------------------- |
| 1 | `setup` | Assemble combined-tissue sample lists/maps and export `config/datasets.txt` and `tissues.txt`. Reads the manually supplied source files. |
| 2 | `genotypes` | Prepare the shared round 11.3 PGEN panel, indexed consumer VCF, allele table, tissue BED/BIM/FAM files, and TWAS LD reference. |
| 3 | `align` | Align source datasets using individual genotype VCFs and generate the sample-quality report. |
| 4 | Manual depth review, then `identity_qc` | Apply reviewed depth exclusions before comparing RNA and genotype identities. |
| 5 | Manual identity review | Apply exclusions and relabeling, then rerun affected setup, genotypes, alignment, and QC. |
| 6 | `pantry_setup` | Generate manifests and link reviewed source BAMs and indexes. |
| 7 | `pantry_sources` | Build per-sample products for the constituent datasets of merged tissues and their unnormalized expression for sex concordance. |
| 8 | `pantry_merge_setup` | Link completed source products into the combined tissues. |
| 9 | `pantry_tissues` | Build tissue phenotypes, shared LeafCutter clusters, and cross-modality BEDs. |
| 10 | `pheast` | Run cis-QTL mapping and TWAS per tissue with its filtered PLINK fileset. |
| 11 | `qtl_extra` | Generate significant pairs, aFC, and trans-QTL results after Pheast QTL. |

From the RatGTEx repository:

```shell
python scripts/run_stage.py setup
python scripts/run_stage.py genotypes -n
python scripts/run_stage.py align -n
# Review sample quality before identity QC.
python scripts/run_stage.py identity_qc -n
# Review identities and repeat affected earlier steps.
python scripts/run_stage.py pantry_setup
conda activate pantry
python scripts/run_stage.py pantry_sources -n
# Run pantry_sources through completion before creating the tissue links.
python scripts/run_stage.py pantry_merge_setup
python scripts/run_stage.py pantry_tissues -n
conda activate pheast
python scripts/run_stage.py pheast -n
# Activate the RatGTEx environment for its supplementary analyses.
python scripts/run_stage.py qtl_extra -n
```

Processing stages default to `--profile slurm --jobs 10`. Remove `-n` to run a validated stage. For `setup`, `pantry_setup`, and `pantry_merge_setup`, `-n` previews the action without writing files. `--plan` prints commands without invoking Snakemake. Run the stages in order.

### Running one tissue or dataset

Keep the full `tissues` configuration and request specific output paths from the RatGTEx repository root. Commenting out tissues also changes the sample union used to build the shared genotype panel, which can trigger a panel rebuild and downstream processing. For alignment, QC, and supplementary QTL, select individual outputs with Snakemake. For Pantry, use the stage runner’s `--tissue` option.

For example, test alignment and identity QC on BLA:

```shell
snakemake v5/qc/BLA/BLA.star_stats.tsv --profile slurm -j10 -n
snakemake v5/qc/BLA/rna_to_geno_summary.tsv --profile slurm -j10 -n
```

Run the alignment command first, removing `-n` after reviewing the dry run. It produces coordinate-sorted BAMs, BAM indexes, and STAR statistics. Then run identity QC and review the results before proceeding to Pantry. Missing individual-sample VCFs are extracted from the shared panel as needed.

Alignment and identity QC use **source dataset names**: for NAcc, request NAcc1, NAcc2, NAcc3, and NAcc4 separately. Genotype hardcalls and downstream tissue analyses use **analysis tissue names**, such as NAcc.

Other individual output targets include:

```shell
# Tissue BED/BIM/FAM genotype files
snakemake v5/geno/Brain/geno.bed --profile slurm -j10 -n

# Cross-modality phenotypes after Pantry phenotyping
python scripts/run_stage.py pantry_tissues --tissue Brain -n

# One supplementary QTL output after Pheast QTL mapping
snakemake v5/qtl_extra/Brain/Brain.expression.cis_qtl_signif.txt.gz --profile slurm -j10 -n
```

The last command requests one output from `qtl_extra`. The aggregate stage also generates aFC and trans-QTL outputs. These targets consume existing Pantry products and do not launch Pantry. Pantry's `--tissue` option uses the shared manifests prepared by `pantry_setup`.

TensorQTL writes nominal cis pairs only for chromosomes represented in the selected phenotype BED. After mapping, `tensorqtl_cis_nominal` writes zero-row Parquet files for autosomes absent from the BED index so the significant-pair step can read all 20 partitions. Missing outputs for chromosomes with phenotypes still fail the rule.

Snakemake builds missing or outdated dependencies for each requested output. To resume processing all configured datasets later, use `python scripts/run_stage.py align` (or the corresponding stage). Without a target, Snakemake uses `default_stage`, initially `align`.

### Sample-quality review after alignment

The `align` stage generates the plots and tables in `v5/qc/reports/sample_quality/`.

Review the plots and tables and exclude samples with **fewer than 1,000,000 uniquely mapped reads/read pairs** (STAR's `Uniquely mapped reads number`). Record exclusions in `samples/removed.tsv` as `low_unique_mapping_depth`, and remove their IDs from `samples/rat_ids_current/rat_ids-{dataset}.txt` and `{version}/samples/rat_ids-{dataset}.txt`.

Preserve the release-local list's timestamp to reuse existing genotypes during identity QC (RMTg example):

```shell
cp -p v5/samples/rat_ids-RMTg.txt v5/qc/reports/sample_quality/RMTg.rat_ids.before_quality_filter.txt
# Record exclusions and edit both sample lists.
touch -r v5/qc/reports/sample_quality/RMTg.rat_ids.before_quality_filter.txt v5/samples/rat_ids-RMTg.txt
python scripts/run_stage.py identity_qc -n
python scripts/run_stage.py identity_qc
```

After identity review, `touch` each edited release-local list before running `setup` and `genotypes` for the final membership. Retain reports, BAMs, and logs for provenance.

### Identity review before Pantry setup

Review `v5/qc/reports/identity_qc/issues.tsv`, generated by `identity_qc`. It combines mismatches, missing similarities, zero usable variant counts, and tied top matches across configured datasets, retaining each summary's scores and variant count plus the top-versus-next similarity gap. Positive gaps have no automatic ambiguity cutoff. For unresolved samples, add rows to [`reports/identity_qc/samples_to_check.tsv`](reports/identity_qc/samples_to_check.tsv), with columns `tissue` (source dataset) and `sample_id`. This single list covers both previously unknown samples and new mismatches; it includes one optional positive control first. The separate workflow aligns every listed sample without individual genotypes, counts alleles, and searches all-rat genotypes:

```shell
snakemake -s reports/identity_qc/Snakefile --profile slurm -j10 -n
snakemake -s reports/identity_qc/Snakefile --profile slurm -j10
```

Results and exploratory BAMs stay under `{version}/qc/reports/identity_qc/genotype_free/{dataset}/`, separate from valid tissue BAMs. After reviewing matches, unneeded exploratory BAMs and indexes can be deleted while retaining counts and summaries. See the [identity-search instructions](reports/identity_qc/README.md).

Record relabeling/removal decisions, update the current rat-ID lists and FASTQ maps and their release-local copies, then regenerate the derived sample tracking tables. Run `setup` to refresh combined-tissue files, then `genotypes` to refresh genotype inputs. Delete BAMs for changed identities and regenerate alignments and dependent outputs. Genotype-aware alignment makes rebuilding these BAMs necessary. Repeat identity QC before `pantry_setup`.

The unexpected-identity search uses an exon-only VCF containing all original round 11.3 samples. To prepare that shared reference separately:

```shell
snakemake v5/geno/ratgtex_v5_round11_3.all_rats_exons.vcf.gz \
    v5/geno/ratgtex_v5_round11_3.all_rats_exons.snps.txt --profile slurm -j10 -n
```

### Pantry project and tissue assembly

`pantry_setup` generates `v5/pantry/project.yml` for tissue phenotyping and Pheast, and `v5/pantry/phenotyping.sources.yml` for the source pass. The source pass lists the constituent sequencing datasets and targets the sample-level products needed for merging and the unnormalized expression BEDs used by sex QC. Both phenotyping passes invoke Pantry v2 from `pantry.source` and share reference intermediates.

RNA editing uses the same GRCr8 site reference (`ref/rat_brain.GRCr8.bed`) in all tissues. Setup links the original reviewed STAR BAMs under `intermediate/star_out/` for pileup. For merged tissues the source pass quantifies editing per rat and the merge stage links these counts. Pantry applies coverage and editing-support filters across each analysis tissue, including all its source datasets.

Each retained site is a separate phenotype, grouped by gene for cis-QTL mapping. The tissue output directory includes `RNA_editing.site_to_phenotype.tsv` and `RNA_editing.site_qc.tsv`. The latter records tissue-specific genotype-like flags for review. RNA editing also contributes to the cross-modality BED. Finish phenotyping all tissues before running Pheast because it validates all configured BEDs at startup.

After the source pass succeeds, `pantry_merge_setup` uses the configured cohort membership to link abundances, counts, junctions, editing levels, and BAMs into each combined tissue. The tissue pass assembles and normalizes the tissue matrices and runs joint LeafCutter discovery across analysis tissues. For example, `NAcc` contributes its junction files through the links from NAcc1–4. MAJIQ builds one splice graph per analysis tissue.

To process NAcc and Brain, select them with repeated `--tissue` arguments:

```shell
python scripts/run_stage.py pantry_setup --tissue NAcc --tissue Brain
python scripts/run_stage.py pantry_sources --tissue NAcc --tissue Brain -n
# Complete source phenotyping before linking.
python scripts/run_stage.py pantry_merge_setup --tissue NAcc --tissue Brain
python scripts/run_stage.py pantry_tissues --tissue NAcc --tissue Brain -n
```

All tissue selections use the same `project.yml` and `phenotyping.sources.yml`. With `--tissue`, setup links BAMs for the selected tissues and their source datasets, and the processing stages request outputs for those selections. You can change the selection between invocations once the needed links are in place. Splicing targets use the release-wide LeafCutter group, so Snakemake can schedule junction extraction for other tissues as a shared dependency. Prepare the corresponding BAM and merge links if those junctions still need to be built. Omit `--tissue` to request the full release.

When migrating older Pantry results, archive the old phenotype BEDs and Pheast results before rebuilding them with v2 phenotype IDs. Keep the sample-level intermediates for reuse.

The `pheast` stage requests cis-QTL and TWAS outputs for the selected tissues in one Snakemake invocation. The Slurm profile assigns GPU resources to TensorQTL mapping rules and uses the CPU partition for TWAS. Ready jobs from both analyses can run concurrently within the shared `--jobs` limit. Use `pheast_qtl` or `pheast_twas` to request one analysis.

Pheast fits TWAS weights directly from each tissue’s `pheast.geno_prefix`. The tissue PLINK files retain biallelic variants with MAF ≥ 1% and MAC ≥ 2 in that tissue.

For association testing, `genotypes` builds the FUSION LD reference from all rats in the shared release panel. It retains biallelic hardcalls with MAC ≥ 2 regardless of cohort-wide MAF. Both allele counts can only increase when adding rats to a tissue cohort, so the reference includes every tissue variant. Use the `v5/geno/<panel>.LDREF/RatGTEx_v5.chr` prefix for FUSION. Weight fitting can run independently of LD reference generation.

After Pantry expression phenotyping finishes, run sex concordance from the RatGTEx root:

```shell
snakemake --profile slurm -n -p v5/qc/Eye/Eye.sex_concordance.txt
```

Remove `-n` to generate the report. This reads `v5/pantry/phenotyping/Eye/output/unnorm/expression.bed` and predicts sex using the frozen Xist + Y logistic model in `config/sex_concordance_model.json`, comparing predictions against `geno/genotyping_log.csv`. Features are log1p(Xist TPM) and log1p(the chrY TPM sum after capping each Y gene at 5 TPM), standardized using the saved training means and scales. Male probability at least 0.5 predicts male. Each source dataset uses its evaluated held-out model, trained without that dataset or any of its rats. The model is frozen: routine QC does not retrain or use current metadata as predictors. Unknown dataset names fail until a reviewed model is supplied. Reports retain unlabeled samples, exclude them from concordance counts, and include marker values and male probabilities. The old `tpm_cutoff` and `max_tpm` config overrides no longer control prediction; the frozen model defines preprocessing and threshold.

The [v5 model review](reports/sex_concordance/README.md) documents validation and model export. Direct invocation requires `--dataset Eye` (or the appropriate source dataset); `--model` defaults to `config/sex_concordance_model.json`.

### Workflow checks

```shell
python -m unittest discover -s tests -v
```

These checks exercise setup isolation, sample identity handling, config generation, and stage dispatch. Use Snakemake dry runs to validate the actual selected data and dependencies.

## Help

Email me or file an issue on this GitHub repository if anything isn't working, and I'll be happy to fix it.
