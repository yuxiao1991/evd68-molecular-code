# Software versions used on the analysis machine

These are the versions actually used for the revised Table S6 coverage calculation and Figure 3 analysis.

| Step | Software | Version |
| --- | --- | --- |
| Table S6 coverage | samtools / htslib | 1.23.1 |
| SH19 remapping | Bowtie2 | 2.5.5 |
| SH19 remapping and consensus | samtools / htslib | 1.23.1 |
| Pipeline control and consensus calling | Python | 3.10.19 |
| Multiple alignment | MAFFT | 7.526 |
| Maximum-likelihood tree | IQ-TREE | 3.0.1 for Windows 64-bit, built 5 May 2025 |
| Time calibration | TreeTime (`phylo-treetime`) | 0.12.1 |
| Figure plotting | R | 4.3.1 |
| Figure plotting | ape | 5.8.1 |
| Figure plotting | ggplot2 | 3.5.2 |
| Figure plotting | ggtree | 3.10.1 |

IQ-TREE ModelFinder selected TIM+F+R3. The completed run recorded random seed 891677.

Company library preparation and upstream read processing were not rerun for this revision analysis. Those company software versions are outside this code repository.
