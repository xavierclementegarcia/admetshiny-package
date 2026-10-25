# Admetshiny v1.0.0

**First CRAN release**

An open-source R package and Shiny application for the management, calculation, filtering, visualization and exploratory analysis of molecular descriptors and ADMET properties of small molecules.

### **Modules**

- **CDK & webchem**: Retrieve canonical SMILES from PubChem via compound names, CAS numbers, or InChIKeys, or enter SMILES manually. Calculate 9 physicochemical descriptors locally using the Chemistry Development Kit (CDK) through rcdk.

- **ADMET Master Manager**: Upload any CSV or Excel (.xlsx) ADMET dataset and manually map its columns to the application's 20-field standard schema. Missing descriptors are back-filled from SMILES via CDK when available.

### **Drug-likeness filters**

Five filters with thresholds from the original publications:

- **Lipinski** (1997): Rule of Five — MW ≤ 500, LogP ≤ 5, HBA ≤ 10, HBD ≤ 5

- **Veber** (2002): RB ≤ 10 AND (TPSA ≤ 140 OR HBA+HBD ≤ 12)

- **Ghose** (1999): MW 160–480, MR 40–130, LogP −0.4 to 5.6, atoms 20–70

- **Egan** (2000): TPSA ≤ 131.6, LogP ≤ 5.88

- **Muegge** (2001): MW 200–600, LogP −2 to 5, HBA ≤ 10, HBD ≤ 5, RB ≤ 15, TPSA ≤ 150, pharmacophore points ≥ 4

Each filter combines two layers of evidence: user-adjustable thresholds and a pre-computed "#violations" safety layer using the original publication thresholds.

### **BOILED-Egg model**

Dual polygon system based on Daina & Zoete (2016):

- **Official WLOGP polygons**: used when a WLOGP column is present (101 boundary points per ellipse from Data S3)

- **ALogP-trained polygons**: used when WLOGP is not available (CDK, ADMET Master), trained via Monte Carlo optimization with Metropolis criterion

### **P-glycoprotein substrate prediction**

Embedded Random Forest classifier (100 trees, max depth = 10) trained from 882 experimental compounds from Metrabase (J. Cheminformatics 2015, 7:21). Uses 9 CDK descriptors as features. Stored as pure R code — no external ML package required at runtime.

### **Visualizations (14 chart types)**

BOILED-Egg, MW/TPSA/LogP histograms, radar plot, Tanimoto/AGNES structural similarity, correlation heatmap, PCA, t-SNE, UMAP, parallel coordinates, violin plot, custom histogram, and cluster heatmap with dendrogram.

### **Additional features**

- Tanimoto/AGNES structural-similarity clustering using extended fingerprints

- Composite drug-likeness score (0–100) and additional literature metrics (Pfizer 3/75, GSK 4/400, Golden Triangle)

- Comprehensive HTML/PDF/Word report generation

- Dark mode, custom colour palettes, and high-resolution figure export (PNG, PDF, SVG, TIFF up to 1200 DPI)
