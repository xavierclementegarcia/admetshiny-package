## Resubmission v1.1.0 

Dear CRAM maintainers, 

This is a resubmission of the admetshiny package with a new modifications and 
version change of admetshiny v1.0.1 to admetshiny v1.1.0


## New features

* **CLI and statistical logging:**
  * Added a console-based CLI displaying detailed statistical test logs (PERMANOVA, Wilcoxon, Kruskal-Wallis, Spearman and Pearson correlations, and ANOVA).
  * Added a CLI option to toggle statistical test output on or off.
  * Updated the automated reporting system to record the history of applied statistical tests in the CLI and include breakdowns for univariate group comparisons, correlation summaries (Pearson and Spearman), and PERMANOVA results.
* **Clustering and heatmaps:**
  * Replaced `hclust` dendrograms with `dendextend`, adding controls for cluster count (`k`), orientation (vertical or horizontal), branch width, label size, and color palette.
  * Integrated `pheatmap` in place of base R `heatmap` for cluster heatmaps.
  * Added distance metric selection for cluster heatmaps (`euclidean`, correlation `1 - Pearson`, `manhattan`, `minkowski`, `maximum`, and `canberra`).
  * Added cluster heatmap options for column labels, row annotations, row/column splitting into `N` groups, cell border and `NA` colors, font size, and column label angle.
* **Dimensionality reduction, plots, and data checks:**
  * Expanded PERMANOVA permutation options to `99`, `999`, and `9999` across PCA, t-SNE, UMAP, and parallel coordinate plots.
  * Added dynamic Y-axis updates when `WLOGP` or `LogP` columns are detected.
  * Added a color palette option to the custom histogram tool.
  * Added automatic detection and reporting of duplicate compounds via console notification or GUI.
  * Added the hexagonal package logo to the help manual.
  * Added `dunn.test` and `cli` as package dependencies.

## Bug fixes

* Fixed drug-likeness filtering when multiple `LogP` columns are present (for example, `WLOGP` alongside alternative `LogP` variants) so all relevant `LogP` columns are handled properly instead of only the first/generic match.
* Fixed CAS number lookup in the CDK & `webchem` module after upstream changes in `webchem`.

── R CMD check results ────────────────────── admetshiny 1.1.0 ────
Duration: 8m 4.6s

0 errors ✔ | 0 warnings ✔ | 0 notes ✔

Best regards, 

Xavier Clemente García Cevallos

