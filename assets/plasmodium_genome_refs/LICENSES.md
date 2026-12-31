# Licenses and terms of use

This tree combines our own work with data from other groups. The two are under different terms.

**Our own work is licensed CC BY 4.0** (<https://creativecommons.org/licenses/by/4.0/>): the choice and curation of
genomes, the masks, the k-mer sets and species database, the HMMs, the tables and the documentation. Use it for
anything, as long as you credit it by citing this record's DOI.

**Data from other groups stays under its own terms**, listed below. The CC BY 4.0 license of this record does not
replace them, and it gives no rights in that data beyond what its source gives. Files that combine both, such as the
filter genomes, contain sequence under its source's terms. `genome_sources.tsv` lists the source and accession of every
genome, and the `references.bib` files have the publications to cite.

Terms were checked at each source on 2026-12-31.

| source | in this tree | terms |
|---|---|---|
| VEuPathDB / PlasmoDB | 18 *Plasmodium* genomes and their annotations, and the *Plasmodium* sequence of the filter and separation genomes | Use, including commercial use, is allowed with credit to VEuPathDB and the original authors. Do not redistribute it as a competing product or a mirror of VEuPathDB. <https://plasmodb.org/plasmo/app/static-content/data_license.html> |
| NCBI (GenBank and RefSeq) | human genomes and annotations, the bacterial and mycoplasma genomes; GenBank also holds Poc221 and Pow222 | NCBI places no restrictions on use or distribution. Submitters may hold rights of their own. <https://www.ncbi.nlm.nih.gov/home/about/policies/> |
| T2T Consortium | T2T-CHM13v2.0 | CC0, with a request to cite the consortium. <https://github.com/marbl/CHM13> |
| Higgins et al. 2024 | Poc221 and Pow222 genomes and annotations | The authors' GitHub repository states no license. The assemblies are public in GenBank (GCA_060229945.1, GCA_060229965.1) and the paper is CC BY 4.0. <https://doi.org/10.1038/s41598-024-54382-5> |
| GENCODE release 49 | human transcripts in `rnaseq_resources/` | EMBL-EBI terms of use: no added restrictions, attribution expected. <https://www.ebi.ac.uk/about/terms-of-use> |
| Ensembl Protists release 62 | Pf3D7 transcripts in `rnaseq_resources/` | No restrictions on use. <https://www.ensembl.org/info/about/legal/disclaimer.html> |
| Malaria Cell Atlas, `pf-ch10x-set3` | `rnaseq_resources/single_cell_seurat.rds` | The download page states no license. The authors' deposit of the study's data is CC BY 4.0, <https://doi.org/10.5281/zenodo.7965702>. Changes: NF54 cells only, normalized and clustered; see `rnaseq_resources/PROVENANCE.md`. |
| MalariaGEN *P. falciparum* Genetic Crosses 1.0 | the crosses' files in `wgs_resources/pf_vqsr_resources/` | CC BY 4.0, <https://doi.org/10.5281/zenodo.18760865>. Changes: the `.pass.vcf.gz` files keep only the variants that passed the filters. |
| Jacob et al. 2014, through `bguo068/snp_call_nf` | `wgs_resources/pf_vqsr_resources/jacob2014_chip_sites.vcf.gz` | MIT, notice below. Changes: compressed and indexed. |
| Rask et al. 2010 | the var domain definitions and sequences the var HMMs were built with | CC BY 4.0, <https://doi.org/10.1371/journal.pcbi.1000933> |

This work used data from VEuPathDB. Its files were downloaded before November 2026. The assembly date of a genome, where
VEuPathDB gives one, is in its FASTA headers (`version=`).

SILVA and BBMap's adapter sequences were used while building or testing these files, but neither is included.

## MIT license of `bguo068/snp_call_nf`

    MIT License

    Copyright (c) 2023 Bing Guo

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.
