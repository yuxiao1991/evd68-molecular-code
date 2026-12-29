# EV-D68 molecular analysis code

This repository contains the analysis code used for Table S6 coverage and Figure 3 in the revised manuscript.

Local paths and laboratory sample IDs have been replaced with placeholders in angle brackets. Replace those placeholders before running the scripts.

## Scripts

| Script | Role |
| --- | --- |
| `scripts/compute_table_s6_coverage.py` | Table S6 genome and VP1 coverage for 48 specimens |
| `scripts/remap_sh19.py` | SH19 remapping and 4x N-masked consensus calling |
| `scripts/run_evd68_phylogeny.py` | Figure 3 consensus, alignment, IQ-TREE and intermediate rectangular plot |
| `scripts/plot_figure3_rectangular.R` | Intermediate rectangular maximum-likelihood tree drawing script |
| `scripts/date_figure3_timetree.py` | Time-calibrate the maximum-likelihood tree and draw Figure 3 |
| `scripts/plot_figure3_timetree.R` | Rectangular time-tree Figure 3 drawing script |

## Software

See `software_versions.md`. The versions listed there are the versions used on the analysis machine.

## Inputs not included

The following files are not in this repository:

- company BAM files
- FASTQ reads
- consensus FASTA files
- background genome FASTA files
- laboratory sample IDs

`data/sample_manifest.csv` lists the 48 paper IDs, mapping references, genome lengths and VP1 coordinates used for Table S6.  
`data/reference_metadata.csv` lists the 65 background genomes used in Figure 3.  
`data/tip_dates.csv` lists the sampling dates used for time calibration.  
`data/tip_date_sources.csv` records the source of each tip date.

## Placeholders

- `<SAMTOOLS_1.23.1>`
- `<BOWTIE2_BUILD_2.5.5>`
- `<BOWTIE2_ALIGN_2.5.5>`
- `<MAFFT_7.526>`
- `<IQTREE_3.0.1>`
- `<TREETIME_0.12.1>`
- `<RSCRIPT_4.3.1>`
- `<COMPANY_BAM_ROOT>`
- `<BACKGROUND_REFERENCE_FASTA_DIR>`
- `<SH19_PRIMER_TRIMMED_READ_DIR>`
- `<SH19_REFERENCE_FASTA_DIR>`
- `<SH*_LAB_SAMPLE_ID>`

## Table S6 coverage

```text
samtools depth -aa -s -q 0 SAMPLE.sort.bam
```

Coverage is the percentage of mapping-reference positions with depth at least 1x, 4x, 5x or 10x. Overlapping paired reads are counted once. Mean depth in Table S6 came from the earlier quality assessment and is not recalculated by this script.

## Figure 3

1. Call 4x N-masked consensus sequences. Depth below 4 is written as N. No reference fill or imputation.
2. SH19 uses the MH341716.1 remapped consensus from `scripts/remap_sh19.py`.
3. Align 7 study sequences and 65 background genomes with MAFFT 7.526: `--auto --thread -1 --adjustdirectionaccurately`.
4. Remove terminal alignment columns with gap fraction >= 0.50.
5. Infer a tree with IQ-TREE 3.0.1: `-m MFP -B 1000 --alrt 1000 -T AUTO -o AY426531.1`.
6. Draw an intermediate rectangular maximum-likelihood tree with R 4.3.1, rooted on AY426531.1.
7. Time-calibrate that tree with TreeTime 0.12.1, keeping the Fermon root. Study specimens are dated by collection month. Background genomes use GenBank collection dates. AY426531.1 has no GenBank collection date and is dated to 1962.
8. Draw the submitted rectangular time tree with collection year on the x-axis. Study samples are labeled with paper ID and collection month. Genome coverage is reported in Table S6 and is not annotated on Figure 3. Node labels remain the SH-aLRT and ultrafast bootstrap values from the maximum-likelihood tree.

## Run order

```text
python scripts/compute_table_s6_coverage.py
python scripts/remap_sh19.py
python scripts/run_evd68_phylogeny.py
python scripts/date_figure3_timetree.py
```
