# ldbound v1.1.3

**When a missing genotype correlation matters for conditional association tests**

Can a missing study correlation change the conclusion for a particular target and partner? The screen command uses compatible same-sample marginal OLS summaries to identify which questions still require a correlation. Retain the reason for skipping a request if the equivalence margin could change.

- [Software, examples and tests](Reproducibility/ldbound_v1.1.3) · [MIT licence for the software](Reproducibility/ldbound_v1.1.3/LICENSE)
- [Versioned downloads](https://github.com/Zero00Zero00/ldbound/releases/tag/v1.1.3) · [Derived Source Data, replay scripts, wheel and Supplementary Information](https://github.com/Zero00Zero00/ldbound/releases/download/v1.1.3/ldbound-review.zip) · [Supplementary PDF](https://github.com/Zero00Zero00/ldbound/releases/download/v1.1.3/Supplementary-Information.pdf)
- [Reproduction instructions](review/README.md) · [Release checksums](review/SHA256SUMS.txt)

The tagged repository snapshot includes the same archive at review/ldbound-review.zip. Extract it into an empty directory. The current Source_Data and Reproducibility directories are **inside** that archive. The top-level historical Source_Data directory is retained for earlier analyses.

## Cite and verify

The [Zenodo v1.1.3 record](https://doi.org/10.5281/zenodo.25194567) archives the tagged repository. Extract review/ldbound-review.zip inside that snapshot for the study files.

A separate [Table 1 check](Reproducibility/verify_table1.py) added after archival prints the seven workflow rows directly from the 812 scored fit records. From this repository run the following command with the path to the extracted study files.

    python -B Reproducibility/verify_table1.py /path/to/extracted/archive

## Quick start from the repository

    python -m pip install Reproducibility/ldbound-1.1.3-py3-none-any.whl
    python -m ldbound screen -i Reproducibility/ldbound_v1.1.3/examples/marginals.json
    python -m ldbound screen -i Reproducibility/ldbound_v1.1.3/examples/bounds.json

## Previous release

### ldbound v1.1.2 and reproducibility files

ldbound uses discovery effect-allele frequencies to bound linkage disequilibrium for evaluations of conditional direction and reference-based fine-mapping.

### Software and analysis

- [ldbound software](Reproducibility/ldbound_v1.1.2) and its [MIT License](Reproducibility/ldbound_v1.1.2/LICENSE).
- [Reproducibility guide](Reproducibility/README.md), including software versions and provider access routes.
- [Source Data](Source_Data), including simulated truth and scored credible-set returns, derived candidate summaries, and the data used to generate the figures.

From the repository root, install Python with NumPy, Matplotlib and Pillow, then run:

    python Reproducibility/summarize_holdout.py
    python Reproducibility/build_figures.py

The first command reconstructs the seven ranking paths and matched-recall checks. The second creates editable vector figures and 600 dpi raster exports. Full refits require the archived runners and the provider-authorized inputs listed in the guide. The release includes derived summary data. Original provider association files, individual-level genotypes and donor mappings are not included. The MIT license applies to the ldbound software and tests.
