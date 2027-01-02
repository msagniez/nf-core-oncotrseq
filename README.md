<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-oncotrseq_logo_dark.png">
    <img alt="nf-core/oncotrseq" src="docs/images/nf-core-oncotrseq_logo_light.png">
  </picture>
</h1>

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A524.04.2-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.3.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.3.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with apptainer](https://img.shields.io/badge/run%20with-apptainer-1d355c.svg?labelColor=000000)](https://apptainer.org/)

## Introduction

**oncotrseq** classifies leukemias and detects gene fusions from Oxford Nanopore RNA sequencing (cDNA or direct RNA). It starts from FASTQ files, aligned BAM files or transcript quantification files, and makes one HTML report per sample. It can also repeat the whole analysis on the reads of the first hours of sequencing, to show how early a result is available.

> [!WARNING]
> This pipeline is for research use only. It is under development (version 1.0.0dev) and is not validated for clinical use.

```mermaid
flowchart LR
    FQ[FASTQ] --> MAP["Alignment<br/>minimap2"]
    MAP --> DS["Downsampling by<br/>sequencing time (optional)"]
    DS --> BAM[Aligned reads]
    UBAM["BAM<br/>--skip_mapping"] -.-> DS
    BAM --> QC["Alignment statistics<br/>cramino"]
    BAM --> QUANT["Quantification<br/>oarfish"]
    BAM --> FUS["Fusion detection<br/>FUSILLI, JAFFAL,<br/>FusionSeeker, LongGF,<br/>CTAT-LR-fusion, Stellerator"]
    QUANT --> CLASS["Classification<br/>MnM, ALLcatchR,<br/>MD-ALL, SIGNATURE"]
    UQ["Quantification files<br/>--skip_quantif"] -.-> CLASS
    CLASS -.-> IMMUNE["Cell composition or<br/>immune infiltration<br/>(optional)"]
    FUS --> ANNOT["Annotation and figures<br/>Mitelman, AGFusion, FIGENO"]
    QC --> REPORT[HTML report]
    CLASS --> REPORT
    ANNOT --> REPORT
    IMMUNE -.-> REPORT
```

1. **Alignment** to the genome ([minimap2](https://github.com/lh3/minimap2), [samtools](https://github.com/samtools/samtools)), with statistics ([seqkit](https://bioinf.shenwei.me/seqkit/), [cramino](https://github.com/wdecoster/cramino)).
2. **Downsampling** (optional): keep the reads of the first hours of sequencing ([ontime](https://github.com/mbhall88/ontime)).
3. **Quantification** of the transcripts ([oarfish](https://github.com/COMBINE-lab/oarfish)), then of the genes ([tximport](https://bioconductor.org/packages/tximport)).
4. **Classification** ([MnM](https://github.com/princessmaximacenter/MnM), [ALLcatchR](https://github.com/ThomasBeder/ALLCatchR), [MD-ALL](https://github.com/gu-lab20/MD-ALL), SIGNATURE).
5. **Fusion detection** ([FUSILLI](https://github.com/jwanglab/fusilli), [JAFFAL](https://github.com/Oshlack/JAFFA), [FusionSeeker](https://github.com/Maggi-Chen/FusionSeeker), [LongGF](https://github.com/WGLab/LongGF), [CTAT-LR-fusion](https://github.com/TrinityCTAT/CTAT-LR-fusion), [Stellerator](https://github.com/chusj-pigu/stellerator)). JAFFAL aligns the reads itself, the others use the alignment above.
6. **Fusion annotation** ([Mitelman database](https://mitelmandatabase.isb-cgc.org), [AGFusion](https://github.com/murphycj/AGFusion)) and figures ([FIGENO](https://github.com/CompEpigen/figeno)).
7. **Cell composition** of leukemias, or **immune infiltration** of solid and brain tumours ([quanTIseq](https://bioconductor.org/packages/quantiseqr), [MCP-counter](https://github.com/ebecht/MCPcounter)). Optional.
8. **Report** for each sample ([Quarto](https://quarto.org)).

## Installation

You need [Nextflow](https://www.nextflow.io/docs/latest/install.html) (24.04.2 or later) and [Docker](https://www.docker.com/) or [Apptainer](https://apptainer.org/). The tools themselves come in containers.

Most modules are git submodules, so clone the repository with them:

```bash
git clone --recurse-submodules https://github.com/msagniez/nf-core-oncotrseq.git
```

To update an existing copy:

```bash
git pull
git submodule update --init --recursive
```

## Usage

### 1. Prepare the samplesheet

`samplesheet.csv`:

```csv
sample,biotype,tumor_type,input,ref_genome,ref_rna,gtf
Sample1,cdna,cascade,/data/Sample1.fastq.gz,/refs/hg38.fa,/refs/gencode.v49.transcripts.fa,/refs/gencode.v49.annotation.gtf
Sample2,drna,all,/data/Sample2.fastq.gz,/refs/hg38.fa,/refs/gencode.v49.transcripts.fa,/refs/gencode.v49.annotation.gtf
```

| Column       | Required | Description                                                                                                                                                                                             |
| ------------ | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`     | Yes      | Name of the sample, without spaces. There is one report per sample.                                                                                                                                     |
| `biotype`    | Yes      | `cdna` or `drna` (direct RNA).                                                                                                                                                                          |
| `tumor_type` | Yes      | `cascade`, `all`, `aml`, `solid`, `brain` or `other`: which classifiers are run, see [Classification](#classification), and which [immune profiling](#immune-profiling) is done.                        |
| `input`      | Yes      | FASTQ file (`.fastq` or `.fq`, can be gzipped), or directory of FASTQ files of the sample. With `--skip_mapping`, a BAM file or a directory of BAM files. With `--skip_quantif`, a quantification file. |
| `ref_genome` | Yes\*    | Genome (FASTA) used for the alignment.                                                                                                                                                                  |
| `ref_rna`    | Yes      | Transcriptome (FASTA).                                                                                                                                                                                  |
| `gtf`        | Yes      | Annotation (GTF), with the same chromosome names as the genome.                                                                                                                                         |
| `timepoint`  | No       | Only with `--skip_quantif`: timepoint of the quantification file, such as `1h`. Several rows can then have the same sample.                                                                             |
| `quantifier` | No       | Only with `--skip_quantif`: tool that made the file, `oarfish` (default), `salmon`, `sailfish`, `kallisto`, `rsem` or `stringtie`.                                                                      |

\* `ref_genome` can be left empty if `--ref_dir` is given: the genome set with `--genome` (default: `GRCh38`) is then looked for in that directory. It is not needed with `--skip_quantif`.

> [!IMPORTANT]
> Use hg38 (GRCh38) to get all the results. With hs1 (CHM13), FUSILLI, AGFusion and FIGENO are not available. With hg19, JAFFAL is not available either, unless you give its reference files with `--jaffal_refs`. With both, CTAT-LR-fusion aligns the reads again to hg38: its breakpoints are then on hg38.

### 2. Run the pipeline

```bash
nextflow run nf-core-oncotrseq/main.nf \
    -with-docker \
    --input samplesheet.csv \
    --outdir results \
    --max_cpus 16 \
    --max_memory 32.GB \
    --max_time 24.h
```

- Replace `-with-docker` with `-with-apptainer` to use Apptainer. The profiles `mpgi_local`, `narval`, `nibi` and `rorqual` (`-profile <name>`) set Apptainer and the resources of these computers, and need neither option.
- `--max_cpus`, `--max_memory` and `--max_time` limit each task. The defaults (4 CPUs, 16 GB, 4 hours) are too low for a full genome: the alignment and JAFFAL each need about 20 GB of memory. Set them according to your computer. `--minimap2_extra_args "-K 50M"` lowers the memory of the alignment.
- Add `-resume` to continue a run that stopped.

> [!NOTE]
> The first run downloads the reference files of CTAT-LR-fusion (7.7 GB to download, 28 GB on the disk), JAFFAL (5 GB per genome), AGFusion (3.4 GB) and the Mitelman database. The one of CTAT-LR-fusion is the longest: use `--ctat_genome_lib` if you already have it, or `--skip_ctat_lr_fusion`. They are kept in `--reference_cache_dir` (default: the `assets/` directory of the pipeline), so they are only downloaded once. Choose another directory if you can't write in the one of the pipeline.

### Test the pipeline

[`test_data/`](test_data) has small synthetic FASTQ files that go through all the steps. Set the paths of your reference files in [`test_data/samplesheet.csv`](test_data/samplesheet.csv), then run from the directory of the pipeline:

```bash
nextflow run . -profile test_data --print_references
```

See [`test_data/README.md`](test_data/README.md) for the expected results. The optional --print_references prints the path location to mandatory downloaded references ; you can then input these directories for subsequent runs using the --reference_cache_dir option.

### Start from a later step

| Option           | `input` column                                  | Steps run                                            |
| ---------------- | ----------------------------------------------- | ---------------------------------------------------- |
| (none)           | FASTQ file, or directory of FASTQ files         | All                                                  |
| `--skip_mapping` | Aligned BAM, or directory of BAM files to merge | All except the alignment                             |
| `--skip_quantif` | Transcript quantification file                  | Classification and report. Fusions are not detected. |

With `--skip_mapping`, `ref_genome` must be the genome to which the reads were aligned.

### Results by sequencing time

`--downsamp` repeats the analysis with the reads of the first hours of sequencing. `FULL` keeps all the reads:

```bash
--downsamp 1h,6h,24h,FULL
```

Only whole hours are accepted. Each sample is aligned once, with the reads of its longest timepoint: the alignments of the other timepoints are taken from it. The reads must have their start time: in the header of the FASTQ files, or in the `st` tag of the BAM files. BAM files made by this pipeline keep this tag if the FASTQ files had it. The report has one tab or section per timepoint.

## Classification

The `tumor_type` column of the samplesheet sets the classifiers that are run:

| `tumor_type` | Classifiers                                                                                                                                                                                         |
| ------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `cascade`    | MnM first, then according to the lineage it predicts: the ALL classifiers for B-ALL and T-ALL, and nothing more for the others. All the classifiers are run if the score of MnM is lower than 0.82. |
| `all`        | MnM and all the ALL classifiers. The results of every model are reported, whatever the lineage.                                                                                                     |
| `aml`        | MnM only, as no AML classifier is available yet.                                                                                                                                                    |
| `solid`      | MnM only.                                                                                                                                                                                           |
| `brain`      | MnM only.                                                                                                                                                                                           |
| `other`      | MnM only.                                                                                                                                                                                           |

The ALL classifiers are ALLcatchR (lineage, B-ALL, T-ALL and BCR-ABL1), MD-ALL and SIGNATURE. In `cascade` mode, the lineage given by ALLcatchR also sets which of its results are reported, and MD-ALL is not run for T-ALL.

The report marks a result as `PASS` if its score is higher than or equal to the cut-off of the model:

| Model                      | Cut-off |
| -------------------------- | ------- |
| MnM, lineage               | 0.82    |
| MnM, subtype               | 0.72    |
| ALLcatchR, lineage         | 0.7     |
| ALLcatchR, B-ALL and T-ALL | 0.5     |
| ALLcatchR, BCR-ABL1        | 0.55    |
| MD-ALL, PhenoGraph and SVM | 0.5     |
| SIGNATURE                  | 0.8     |

> [!NOTE]
> The SIGNATURE models are private and are not provided. SIGNATURE is only run if you have them and give their directory with `--signature_models`.

## Fusion detection

| Tool           | Looks for                                                                                                          | Skip with               |
| -------------- | ------------------------------------------------------------------------------------------------------------------ | ----------------------- |
| FUSILLI        | Known B-ALL fusions, or any pair of the genes given with `--fusilli_list`. hg38 only.                              |                         |
| JAFFAL         | Any fusion, with a confidence level.                                                                               | `--skip_jaffal`         |
| FusionSeeker   | Any fusion.                                                                                                        | `--skip_fusionseeker`   |
| LongGF         | Fusions between protein-coding, immunoglobulin and T-cell receptor genes.                                          | `--skip_longgf`         |
| CTAT-LR-fusion | Any fusion. Only gives those that pass its filters, such as the known artefacts and the fusions of normal tissues. | `--skip_ctat_lr_fusion` |
| Stellerator    | The fusions of a list (`--stellerator_list`).                                                                      | `--skip_stellerator`    |

- **Report:** each tool has its own tab. Only the fusions with at least 3 supporting reads are shown (`--fusion_min_reads`). The files of each tool are not filtered with this threshold.
- **Fusion summary:** if at least 2 tools are run, another tab has the fusions reported by at least 2 of them (same genes), the reads of each tool (0 if it has not found the fusion), whether they found the same breakpoints (within 20 bases), and the figures already made for the other tabs. FUSILLI and Stellerator only look for some fusions, so 0 can also mean that they have not looked for it. A tool that could not analyse a sample is left out, and the report says so.
- **Annotation:** the fusions are looked for in the Mitelman database. For the tools that give breakpoints (all except FUSILLI), AGFusion predicts the fusion protein and FIGENO draws the reads. A predicted protein is not evidence that the protein exists.
- **Figures:** they are made for the first 3 fusions of each tool and timepoint (`--fusion_max_figures`, 0 for none).
- **Gene order:** FusionSeeker, LongGF and Stellerator don't say which gene is 5' and which is 3'. The pipeline finds the order from the supporting reads.
- **Stellerator:** its default list is [`assets/stellerator/fusion-list.txt`](assets/stellerator/fusion-list.txt). Each line has two genes, in any order, and optionally the tolerance of the breakpoints in bases. The report counts the reads of both strands together, and finds the breakpoints from the supporting reads: they can differ from the VCF of Stellerator, which is published as it is. The chromosomes of the BAM files must be named `chr1`, `chr2`...
- **CTAT-LR-fusion:** it uses the alignments of the workflow, or the BAM files given with `--skip_mapping`, if they were made with the genome of its library (chromosomes with the same names and lengths) and have supplementary alignments. Otherwise, it aligns the reads again from the FASTQ files. The report says which of the two was done.

> [!IMPORTANT]
> JAFFAL reports whether a fusion is in COSMIC, which needs a licence for clinical reports. Use `--hide_cosmic` to leave these results out.

## Immune profiling

`--immune_profiling` adds a section to the report: the cell composition of leukemias, or the immune infiltration of solid and brain tumours. Both are estimated from the gene expression. It is off by default, and also works with `--skip_mapping` and `--skip_quantif`.

The `tumor_type` column of the samplesheet sets what is done:

| `tumor_type`       | Analysis                                                                                                                                                                    |
| ------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `all`, `aml`       | Cell composition.                                                                                                                                                           |
| `solid`, `brain`   | Immune infiltration. For `brain`, macrophages are named macrophages/microglia, as they have the same markers.                                                               |
| `cascade`, `other` | According to the tumour type found by MnM ([list](assets/mnm_tumor_types.tsv)). If its score is lower than 0.82, both are done, with a warning. Lymphomas are not analysed. |

### Cell composition

The sample is described as a mixture of the normal cells of the bone marrow, with the model of [BayesPrism](https://github.com/Danko-Lab/BayesPrism) and a reference made from [BoneMarrowMap](https://github.com/andygxzeng/BoneMarrowMap). The report gives the percentage of 16 cell types.

If ALLcatchR was run, the percentage of blasts that it predicts is also given, with its B-ALL or T-ALL model according to the lineage that it finds (both if it is unclassified). It is only made for ALL, and can't show that a sample has few or no blasts: with Nanopore reads of healthy blood cells, without any blast, it gave 56 to 75%.

> [!IMPORTANT]
> Leukemic cells are counted with the normal cells that they resemble most: this is **not a percentage of blasts**. T-ALL blasts are mostly counted as T cells, and can't be told apart from the normal ones. Populations below about 15% can be false, and neutrophils are often underestimated. The results have not been validated with flow cytometry. The report has a warning if fewer than 30,000 reads are assigned to genes (`--composition_min_reads`).

### Immune infiltration

| Method      | Result                                                                                                                                                    |
| ----------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| quanTIseq   | Percentage of 10 types of immune cells among all the cells.                                                                                               |
| MCP-counter | Mean expression of the markers of 10 populations, with fibroblasts and endothelial cells. Only compare the same population between samples or timepoints. |

Leukemias and lymphomas can't be analysed this way: their malignant cells are immune cells, and would be counted as infiltration.

> [!IMPORTANT]
> Both methods were made for short reads and have not been validated with Nanopore reads. The report has a warning if fewer than 1 million reads are assigned to genes (`--immune_min_reads`), as is often the case for the first hours of sequencing.

## Main parameters

| Parameter                        | Default         | Description                                                                      |
| -------------------------------- | --------------- | -------------------------------------------------------------------------------- |
| `--input`                        |                 | Samplesheet (required).                                                          |
| `--outdir`                       |                 | Directory of the results (required).                                             |
| `--ref_dir`                      |                 | Directory in which reference files are looked for by name.                       |
| `--genome`                       | `GRCh38`        | Genome looked for in `--ref_dir` if `ref_genome` is empty.                       |
| `--reference_cache_dir`          | `assets/`       | Where the downloaded reference files are kept.                                   |
| `--print_references`             | `false`         | Print the location of all the reference files at the end of the run.             |
| `--skip_mapping`                 | `false`         | Start from BAM files.                                                            |
| `--skip_quantif`                 | `false`         | Start from quantification files.                                                 |
| `--downsamp`                     |                 | Timepoints, such as `1h,6h,FULL`.                                                |
| `--minimap2_extra_args`          |                 | Options added to the minimap2 command.                                           |
| `--mdall_mode`                   | `both`          | Models of MD-ALL: `both`, `phenograph` or `svm`.                                 |
| `--mdall_phenograph_features_ns` | `100,1000,1058` | Numbers of genes used by the PhenoGraph models of MD-ALL.                        |
| `--signature_models`             |                 | Directory of the SIGNATURE models.                                               |
| `--immune_profiling`             | `false`         | Estimate the cell composition of leukemias, or infiltration of other tumours.    |
| `--composition_min_reads`        | `30000`         | The report has a warning on the cell composition below this number of reads.     |
| `--immune_min_reads`             | `1000000`       | The report has a warning on the infiltration below this number of reads.         |
| `--fusion_min_reads`             | `3`             | Minimum number of supporting reads of the fusions in the report.                 |
| `--fusion_max_figures`           | `3`             | Number of fusions with figures, for each tool and timepoint.                     |
| `--fusilli_list`                 |                 | BED file (hg38) of the genes FUSILLI looks for: chromosome, start, end, gene.    |
| `--stellerator_list`             | See above       | Fusions Stellerator looks for: gene, partner, tolerance in bases (optional).     |
| `--jaffal_refs`                  |                 | Directory of the JAFFA reference files, instead of downloading them.             |
| `--ctat_genome_lib`              |                 | Directory of a CTAT genome library, instead of downloading it.                   |
| `--agfusion_refs`                |                 | Directory of the AGFusion reference files, instead of downloading them.          |
| `--mitelman_db`                  |                 | Archive of the Mitelman database (`mitelman_db.zip`), instead of downloading it. |
| `--skip_agfusion`                | `false`         | Do not predict the fusion proteins.                                              |
| `--skip_figeno`                  | `false`         | Do not draw the reads of the fusions.                                            |
| `--skip_mitelman`                | `false`         | Do not look for the fusions in the Mitelman database.                            |
| `--hide_cosmic`                  | `false`         | Do not use nor publish the COSMIC results of JAFFAL.                             |

All the parameters are in [`conf/params.config`](conf/params.config). They can also be given in a file with `-params-file`, but not in a configuration file given with `-c`.

## Output

```text
<outdir>/
├── reports/
│   ├── <sample>.html                          Report: open this file first
│   ├── classifiers/
│   │   ├── summary/                           Table and plot of all the classifiers
│   │   └── mnm/ allcatchr/ mdall/ signature/  Results of each classifier
│   ├── fusion_detection/
│   │   ├── <sample>_annotated-fusions.tsv     Fusions of all the tools, with their annotation
│   │   ├── agfusion/                          Sequences, domains and figures of the predicted proteins, for all the tools
│   │   └── fusilli/ jaffal/ fusionseeker/ longgf/ ctat_lr_fusion/ stellerator/
│   │       ├── <sample>_figeno/               Figures of the reads, in full size (not for FUSILLI)
│   │       └── ...                            Results of the tool, with an html page of the reads for CTAT-LR-fusion
│   ├── cell_composition/                      Cell types of the leukemias (--immune_profiling)
│   ├── immune_infiltration/                   Immune cells of the other tumours (--immune_profiling)
│   ├── cramino/                               Statistics of the alignments
│   └── seqkit/                                Statistics of the FASTQ files
├── alignments/                                Sorted BAM files and their index
├── quantification/                            Transcript quantification of oarfish
├── program_outputs/                           Other files, such as the gene quantification
└── pipeline_info/                             Time, memory and parameters of the run
```

The report has the alignment statistics, the classification, the fusions, the cell composition or immune infiltration if asked for, and the versions of the tools.

## Support

Please open an [issue](https://github.com/msagniez/nf-core-oncotrseq/issues) for questions, problems or suggestions. To contribute, see the [contributing guidelines](.github/CONTRIBUTING.md).

Most modules and their containers are in [msagniez/modules_containers](https://github.com/msagniez/modules_containers) and [chusj-pigu/wf-modules](https://github.com/chusj-pigu/wf-modules), with one branch per tool.

## Credits

oncotrseq was written by [msagniez](https://github.com/msagniez). It is built with the [nf-core](https://nf-co.re) template.

## Citations and licences

If you use this pipeline, please cite the tools it runs: see [`CITATIONS.md`](CITATIONS.md).

The code of the pipeline is under the [MIT licence](LICENSE). Each tool and database has its own licence. Check them before any use other than research, in particular those of MD-ALL (no licence is given by its authors) and COSMIC.

This pipeline uses code and infrastructure of the nf-core community, under the MIT licence:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
