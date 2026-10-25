# admetshiny v1.0.1.

### Visualizations

- Added PERMANOVA statistics (R2, F, p-value) to PCA, t-SNE and UMAP plots via vegan::adonis2(), computed on the original distance matrix.

- Added cumUlative R2 to the PCA subtitle.

- Added Shapiro-Wilk normality test and descriptive statistics (n, mean, SD, median, IQR) to plotMW, plotTPSA and plotLogP subtitles.

- Added Kruskal-Wallis test to plotHistogramCustom and plotViolinsubtitles, Wilcoxon, test for the two-group colour support.

- Improved the cluster heatmap with a labelled colour key (key.title, key.xlab), finer colour breaks, and NA colour support.

- Fixed plotClusterHeatmap to handle NULL inputs from renderUI (method, palette, scale_data) with safe defaults.

- Increased report figure resolution from 150 to 300 dpi.

### Dark mode

- Fixed the report preview container showing invisible text in dark mode (white background with light text).

### PubChem / Webchem compatibility update

- Updated pc_prop() property names for webchem 2.0: CanonicalSMILES is now ConnectivitySMILES. IsomericSMILES is now SMILES. Added column rename for backwards compatibility.

### New dependencies

- Added vegan to Imports for PERMANOVA computation.

- Added importFrom for stats::as.hclust, stats::cophenetic, stats::rect.hclust, stats::kruskal.test, stats::quantile, stats::shapiro.test, stats::wilcox.test.

- Added importFrom for vegan::adonis2()
