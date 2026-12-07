# Pleiotropic and Distributed Neuropsychiatric Effects of Neurodevelopmental Copy Number Variants in the All of Us Biobank

Anne Marie Wells, Lucas S. Wang, Feiyang Zhao, Sudha Seshadri, Jose Cavazos, and Agustin Ruiz

This repository accompanies the manuscript describing recurrent neurodevelopmental copy number variant (ND-CNV) associations with 62 EHR-derived neuropsychiatric phenotypes in 71,992 participants in the *All of Us* Research Program. The primary analysis uses 96 autosomal interval assignments representing 51 unique regions, with reciprocal overlap of at least 30% in both directions. The study evaluates phenotype-level associations, global permutation-based directional enrichment, and complementary robustness and domain-level analyses. No individual phenotype association survived FDR correction.

![Conceptual framework: heterogeneous genomic perturbations may affect overlapping networks and correlated neuropsychiatric domains.](figures/conceptual_framework.png)

## Contents

- `analysis/`: original Legacy Workbench analysis and Workbench 2.0 reconstruction and validation notebooks.
- `reference_resources/`: frozen genomic interval inputs and phenotype dictionary/mappings.
- `secondary_analyses/`: gnomAD-SV benchmarking, exploratory annotation enrichment, permutation analysis, and historical padded sensitivity code.
- `supplemental_tables/`: final publication-facing numerical source data and curated reference resources.
- `figures/`: approved main and supplemental artwork.
- `figure_code/`: archived final plotting workflows; see limitations below.
- `docs/`: replication instructions, software notes and file provenance.

## Reproduction

See [Workbench replication instructions](docs/WORKBENCH.md). Authorized researchers may clone this repository into an approved *All of Us* workspace. Individual-level data and controlled intermediate datasets are not distributed here. The public notebooks are code-only derivatives of the original notebooks; execution outputs and workspace-specific identifiers have been removed. Configure your own authorized resources before execution. This public package has not been rerun end to end in a new Workbench environment.

The final plotting code is retained for transparency. Some scripts expect the original archive layout or frozen intermediate input files that are not distributed here. The supplemental workbooks provide the publication-facing source data, not a drop-in replacement for every original analysis export. Do not attempt to transfer participant-level data out of the Workbench to satisfy these dependencies. S3D and S6 preserve approved artwork. Figure 8 is schematic. The clinical annotation analysis is exploratory and does not establish shared molecular mechanisms.

## Data access

Access to participant-level CDRv8 data requires authorization through the [All of Us Researcher Workbench](https://researchallofus.org/). See the program's publication and dissemination policies. The original analysis used C2024Q3R4; the independent validation used the compatible CDRv8 resource C2024Q3R8 in Workbench 2.0.

## Citation

Wells AM, Wang LS, Zhao F, Seshadri S, Cavazos J, Ruiz A. *Pleiotropic and Distributed Neuropsychiatric Effects of Neurodevelopmental Copy Number Variants in the All of Us Biobank.* Manuscript. Please cite the corresponding preprint or journal publication when available.

This repository does not imply endorsement by the NIH or the *All of Us* Research Program.
