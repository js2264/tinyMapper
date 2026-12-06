# Citing tinymapper

To cite the software itself, name its version (`tinymapper --version`) and
its repository, <https://github.com/js2264/tinyMapper>.

GitHub's *Cite this repository* button gives the citation in APA and BibTeX,
from `CITATION.cff`.

## The programs it runs

tinymapper's results are those of the programs it runs: cite the ones your
runs used, and their versions, which the run's log gives.

| Program | Modes | Reference |
|---|---|---|
| bwa-mem2 | ChIP-seq, ATAC-seq, MNase-seq, shotgun | Vasimuddin, Misra, Li and Aluru (2019), IPDPS, [doi:10.1109/IPDPS.2019.00041](https://doi.org/10.1109/IPDPS.2019.00041) |
| STAR | RNA-seq | Dobin *et al.* (2013), *Bioinformatics*, [doi:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635) |
| samtools | all | Danecek *et al.* (2021), *GigaScience*, [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) |
| deepTools | all but Hi-C | Ramírez *et al.* (2016), *Nucleic Acids Research*, [doi:10.1093/nar/gkw257](https://doi.org/10.1093/nar/gkw257) |
| MACS3 | ChIP-seq, ATAC-seq | Zhang *et al.* (2008), *Genome Biology*, [doi:10.1186/gb-2008-9-9-r137](https://doi.org/10.1186/gb-2008-9-9-r137) |
| hicstuff | Hi-C | Matthey-Doret *et al.*, [doi:10.5281/zenodo.4066363](https://doi.org/10.5281/zenodo.4066363) |
| cooler | Hi-C | Abdennur and Mirny (2020), *Bioinformatics*, [doi:10.1093/bioinformatics/btz540](https://doi.org/10.1093/bioinformatics/btz540) |
| bowtie2 | Hi-C, with `--mapping iterative` | Langmead and Salzberg (2012), *Nature Methods*, [doi:10.1038/nmeth.1923](https://doi.org/10.1038/nmeth.1923) |
| MultiQC | the table of many runs | Ewels *et al.* (2016), *Bioinformatics*, [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) |

## Acknowledgments

- A. Cournac, A. Bignaud & F. Girard for tests.
- H. Bordelet for sharing her mapping scripts and configuration.
- L. Meneu for suggestions of improvements in documentation and raising bugs.
