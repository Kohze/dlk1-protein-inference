# Can peptide measurements distinguish mouse DLK1 splice products that differ at the ACVR2B interface?

Robin Gounder and Samuel Schmidt

[Read the paper](article.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25255506) · [Immutable release](https://github.com/Kohze/dlk1-protein-inference/releases/tag/preprint-2026-12-29-dlk1) · [LaTeX and coverage analysis](research/revision2/)

A peptide spanning a receptor contact can identify mouse DLK1 while leaving open which splice product carries that contact. We mapped 19 contact positions shared by both copies of the human DLK1–ACVR2B complex onto ten mouse coding models. At a 4.5 Å cutoff, the unexcised model retained all 19 positions, five C-donor models retained 18 and four D-donor models retained 15. All ten retained the seven closest contacts at 3.5 Å. The six peptides detected during adipogenesis occurred in every model. Even complete measurement of the 99 conventional tryptic sequences represented in the search database would leave three products with different junctions indistinguishable. Under calibrated yields, adding any one of six omitted C042 peptides to those 99 measurements would resolve all three class totals. Starting from the six observed peptides required at least five additional membership patterns. In constructed examples with identical pooled coverage, the ability to distinguish all ten products in a sample depended on which peptides occurred together. A targeted screen of deposited spectra found no convincing evidence for the missing junctions. The retained sequences define candidate contact patterns, leaving their effects on binding affinity open.

## Reading the evidence

- Figure 2 identifies the distinctions lost in the database search.
- Figure 3 separates the three contact classes from the ten splice products.
- Supplementary Figure S2 on page 17 shows why observations pooled across samples can overstate the information available in each sample. The examples assume full reference coverage and calibrated responses.

## Reproduction

[Study guide](research/README.md) · [Data and methods](research/source_data/) · [Figures](research/figures/) · [Checksums](research/SHA256SUMS.txt)

The release contains the paper, its editable LaTeX source, the inputs for the sample-level checks and SHA-256 checksums. The manuscript is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original terms apply to third-party material as described in the paper.
