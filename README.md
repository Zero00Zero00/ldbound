# ldbound v1.1.2 and reproducibility files

ldbound uses discovery effect-allele frequencies to bound linkage disequilibrium for evaluations of conditional direction and reference-based fine-mapping.

## Software and analysis

- [ldbound software](Reproducibility/ldbound_v1.1.2) and its [MIT License](Reproducibility/ldbound_v1.1.2/LICENSE).
- [Reproducibility guide](Reproducibility/README.md), including software versions and provider access routes.
- [Source Data](Source_Data), including simulated truth and scored credible-set returns, derived candidate summaries, and the data used to generate the figures.

From the repository root, install Python with NumPy, Matplotlib and Pillow, then run:

    python Reproducibility/summarize_holdout.py
    python Reproducibility/build_figures.py

The first command reconstructs the seven ranking paths and matched-recall checks. The second creates editable vector figures and 600 dpi raster exports. Full refits require the archived runners and the provider-authorized inputs listed in the guide. The release includes derived summary data. Original provider association files, individual-level genotypes and donor mappings are not included. The MIT license applies to the ldbound software and tests.
