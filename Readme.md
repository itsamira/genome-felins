This repository provides the workflow & analyses scripts used to produce results presented in 
- Chapter VI of [my Phd thesis, 2021](https://theses.hal.science/tel-03615694/)
- Comparative genomics of captive vs. wild cheetahs and Asiatic lions: New Genomic resources and inference of homozygosity, 
*Conservation Genetics Resources*, [2026, under review].

## Repository structure
```
genome-felins/
├── Scripts/     # Analysis pipeline, numbered in run order
├── docs/documentation.md        # Step-by-step workflow execution and parameter choices
├── LICENSE      # GPL-3.0
└── Readme.md
```
## Software requirements
### R environment including these packages to process genomic data
- [pegas](https://cran.r-project.org/package=pegas) (≥ 1.0) — _Paradis, E. (2010). pegas: an R package for population genetics with an integrated--modular approach. In Bioinformatics (Vol. 26, pp. 419–420)_.
- [ape](https://CRAN.R-project.org/package=ape) (≥ 5.0) — _Paradis, E., & Schliep, K. (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. Bioinformatics, 35(3), 526–528._
- [psmcr](https://github.com/emmanuelparadis/psmcr) — _Paradis, E. (2019) (psmcr: Pairwise Sequentially Markovian Coalescent With R_
- [vcfR](https://CRAN.R-project.org/package=vcfR) (≥ 1.0); _Knaus, B. J., & Grünwald, N. J. (2017). vcfr: a package to manipulate and visualize variant call format data in R. Molecular Ecology Resources, 17(1), 44–53._

### Command-line tools
- [bwa](https://github.com/lh3/bwa) v0.7.17 — _Li, H., & Durbin, R. (2009). Fast and accurate short read alignment with Burrows–Wheeler transform. Bioinformatics, 25(14), 1754–1760._
- [samtools](https://www.htslib.org/) v1.11 — _Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008._
- [bcftools](https://samtools.github.io/bcftools/) v1.9 — _Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008._
- [freebayes](https://github.com/freebayes/freebayes) v1.3 — _Garrison, E., & Marth, G. (2012). Haplotype-based variant detection from short-read sequencing. arXiv:1207.3907._
- [bgzip](https://www.htslib.org/doc/bgzip.html) / [tabix](https://www.htslib.org/doc/tabix.html) — _Li, H. (2011). Tabix: fast retrieval of sequence features from generic TAB-delimited files. Bioinformatics, 27(5), 718–719._
- [vcftools](https://vcftools.github.io/index.html) — _Danecek, P., et al. (2011). The variant call format and VCFtools. Bioinformatics, 27(15), 2156–2158._

## Citation
If you use these scripts, please cite us:

```bibtex
@article{[key],
  title   = {Comparative genomics of captive vs. wild cheetahs and Asiatic lions: New genomic resources and inference of homozygosity},
  author  = {Amira Azizan, Khalid Belkhir, Baptiste Chenet, Elise Gueret, Camille Martinand-Mari, Laurie Virolle, Emmanuel Paradis}
}
```
