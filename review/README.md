# Using the review archive

Extract ldbound-review.zip before following these instructions. The SHA256SUMS.txt file here gives hashes for the GitHub release assets.

When a missing genotype correlation matters for conditional association tests

## Start with one pair

Use the root of this extracted archive as the working directory. On Python 3.10+ with NumPy and PyMuPDF installed, run

    python -m pip install --no-index --no-deps Reproducibility/ldbound-1.1.3-py3-none-any.whl
    python -m ldbound screen -i Reproducibility/ldbound_v1.1.3/examples/marginals.json
    python -m ldbound screen -i Reproducibility/ldbound_v1.1.3/examples/bounds.json
    python -B -m unittest discover -s Reproducibility/ldbound_v1.1.3/tests

The [software guide](../Reproducibility/ldbound_v1.1.3/README.md) explains the output. The software alone supports Python 3.9+ with NumPy. The replay was tested with Python 3.10.1, NumPy 2.2.6 and PyMuPDF 1.28.2.

## Check the archived evidence

    python -B Reproducibility/check_submission.py --public --pdf --replay

Keep the directory structure and original line endings. The command checks the SHA-256 manifest, the wheel against the source, the supplementary PDF and the vector boundaries in Fig. 2 and Supplementary Fig. S4. It reproduces twelve derived tables, checks the endpoint rule across cohorts and reconstructs the accounting for both rankings. No network connection or private editorial materials are needed. For a separate screen replay use python -B Reproducibility/src/prequery_audit.py --polynomial. Run all checks without Python optimisation.

## Trace a conclusion

- Supplementary Note S3 maps the figures to their evidence. See the PDF for typeset mathematics and the Markdown file for searchable tables.
- For Fig. 2, start with Source_Data/fig2_window_examples.tsv and fig2_window_counts.tsv. Join prequery_actions.tsv to prequery_matched.tsv by design, gene, pair and target. The actions contain two margins for each information level. Supplementary Tables S39a–e are on pages 44–54.
- Supplementary Fig. S6 (page 18) shows budget comparisons. Source_Data/budget_pilot contains the score and evaluation tables. Read the counts of conditional directions separately from the counts of distinct targets and genes. The S6 drawing script retains its original project directory Figures/Supplementary_Figure_S5_V1.0/src/budget_plate.py.
- For table-only figure reconstruction use python -B Reproducibility/rebuild_query_figures.py --tables-only. Full figure rendering uses additional author-side plotting inputs and graphics tools outside this archive.
- Supplementary Note S3 and Reproducibility/preregister/source_access_manifest.tsv give provider routes. Dates in protocols document the original analyses. Only derived or simulated results are supplied. Refitting individual-level models requires separate provider access, local path configuration and the original analysis environments. Archived home-directory prefixes are replaced with /path/to/workspace/. The public prequery audit verifies both the original recorded hash and the distributed hash for the path-adjusted v52_stage2_mage_confirm.py. The frozen lock and data tables are unchanged.
- The MIT licence covers ldbound and its tests. Provider terms continue to apply to upstream inputs. The software licence does not grant rights in the article or its supplementary material.
