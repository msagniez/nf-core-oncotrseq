# Synthetic test data

Two small samples of synthetic Nanopore reads (5.4 MB) that go through all the steps of the pipeline, from FASTQ files to the report.

## Run

1. Set the paths of your reference files in [`samplesheet.csv`](samplesheet.csv): genome (hg38), transcriptome and annotation (GENCODE 49). They are now those of the dev container (`/workspaces/test_data/ref_test`).
2. From the directory of the pipeline:

```bash
nextflow run . -profile test_data
```

The results are in `test_results/` (`--outdir` to change it). The profile uses Apptainer, `--downsamp 1h,FULL`, and up to 22 GB of memory for the alignment to the genome.

The location of all the reference files is printed at the end of the run, including those that the pipeline downloads to `--reference_cache_dir` (default: [`assets/`](../assets) of the pipeline). If you already have the CTAT genome library (28 GB) elsewhere, add `--ctat_genome_lib <directory>`: it would otherwise be downloaded again.

## Samples

| Sample      | Input                      | `biotype` | `tumor_type` | Expression profile | Fusions                                     |
| ----------- | -------------------------- | --------- | ------------ | ------------------ | ------------------------------------------- |
| `BALL_cdna` | One FASTQ file             | `cdna`    | `all`        | BCR::ABL1 B-ALL    | BCR::ABL1 (e1a2), ETV6::RUNX1 (e5e3)        |
| `TALL_drna` | Directory of 2 FASTQ files | `drna`    | `cascade`    | T-ALL              | SET::NUP214 (e7e18), PICALM::MLLT10 (e19e4) |

The reads are fragments of GENCODE 49 transcripts with about 2.5% of errors, in proportions that follow the average expression of the patients of each type. No read comes from a patient. The sequencing times cover 3 hours, with a third of the reads in the first one.

## Expected results

Each fusion was simulated with 24 reads, 8 of them in the first hour. The tools count 22 to 24 (7 or 8 in the first hour):

| Tool           | `BALL_cdna`            | `TALL_drna`                                                               |
| -------------- | ---------------------- | ------------------------------------------------------------------------- |
| FUSILLI        | BCR::ABL1, ETV6::RUNX1 | None: it only looks for B-ALL fusions                                     |
| JAFFAL         | BCR::ABL1, ETV6::RUNX1 | PICALM::MLLT10                                                            |
| FusionSeeker   | BCR::ABL1, ETV6::RUNX1 | SET::NUP214, and PICALM::MLLT10 with another breakpoint and no gene order |
| LongGF         | BCR::ABL1, ETV6::RUNX1 | SET::NUP214, PICALM::MLLT10                                               |
| CTAT-LR-fusion | BCR::ABL1, ETV6::RUNX1 | SET::NUP214, PICALM::MLLT10                                               |
| Stellerator    | BCR::ABL1, ETV6::RUNX1 | SET::NUP214, PICALM::MLLT10                                               |

MnM and ALLcatchR give the right lineage (B-ALL and T-ALL). With so few reads, the scores of MnM are below its cut-off, and the subtypes are not reliable: these data show that the pipeline runs, not how accurate the classifiers are.

## Not tested

- SIGNATURE, unless you add `--signature_models <directory>`.
- The steps used only with BAM files (`--skip_mapping`) or quantification files (`--skip_quantif`).

## Source

The expression profiles are averages of the reference samples of the [M&M models](https://doi.org/10.5281/zenodo.14167359) (CC BY 4.0).
