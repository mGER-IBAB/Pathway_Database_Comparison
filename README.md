# Pathway_Database_Comparison
# Pathway Database Comparison and Analysis

This repository contains scripts and input datasets for the comparative analysis of pathway-related information retrieved from 14 pathway databases. The analysis examines database representation across three query types—gene-based, pathway-name-based, and condition-based queries—and includes a separate temporal comparison of pathway-associated gene counts between 2022 and 2026.

The repository provides scripts for three-dimensional (3D) visualisation, statistical comparison using the Friedman test, and temporal comparison of pathway-associated gene representation.

## Study Overview

The analysis comprises the following components:

- **Pathway databases:** 14 pathway databases were included in the comparative analysis.
- **Gene-based queries:** 100 genes were queried across the pathway databases.
- **Pathway-name-based queries:** 50 pathway names were queried across the databases.
- **Condition-based queries:** 30 conditions were queried across the databases.
- **3D Graph Generation:** Three-dimensional bar plots were generated to vizualise the distribution of pathway-related query results across databases for each query type.
- **Friedman Statistical Test:** The Friedman test was used to compare database-level results across matched query units. Database rankings and paired post-hoc comparisons were also generated.
- **Temporal Comparison:** Pathway-associated gene counts were compared between 2022 and 2026 for four selected pathways across six pathway databases.

## Repository Structure

```text
pathway-database-comparison/
│
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── requirements.txt
│
├── 3D Graph Generation/
│   ├── 3D-Condition Graph.py
│   ├── 3D-Gene Graph.py
│   └── 3D-Pathway Graph.py
│
├── Friedman Statistical Test/
│   ├── Friedman-condition test.R
│   ├── Friedman-gene test.R
│   └── Friedman-pathway test.R
│
├── Temporal Comparison Representation/
│   └── temporal_pathway_comparison.R
│
├── Input_Data/
│   ├── 3D Graph Generation/
│   │   ├── Conditions.csv
│   │   ├── Genes.csv
│   │   └── Pathways.csv
│   │
│   ├── Friedman Statistical Test/
│   │   ├── Condition-values.csv
│   │   ├── Gene-values.csv
│   │   └── Pathway-values.csv
│   │
│   └── Temporal Comparison Representation/
│       └── Temporal_Pathway_Comparison_Data.csv
│
└── Results/
    ├── 3D Graph Generation/
    │   ├── 3D-Condition Graph.png
    │   ├── 3D-Gene Graph.png
    │   └── 3D-Pathway Graph.png
    │
    ├── Friedman Statistical Test/
    │   ├── Condition_Based/
    │   │   ├── Condition_Database_Friedman_Ranks.csv
    │   │   ├── Condition_Database_Ranking.csv
    │   │   ├── Condition_Database_Summary.csv
    │   │   └── Condition_Friedman_Test.csv
    │   │
    │   ├── Gene_Based/
    │   │   ├── Gene_Database_Friedman_Ranks.csv
    │   │   ├── Gene_Database_Ranking.csv
    │   │   ├── Gene_Database_Summary.csv
    │   │   └── Gene_Friedman_Test.csv
    │   │
    │   └── Pathway_Based/
    │       ├── Pathway_Database_Friedman_Ranks.csv
    │       ├── Pathway_Database_Ranking.csv
    │       ├── Pathway_Database_Summary.csv
    │       └── Pathway_Friedman_Test.csv
    │
    └── Temporal Comparison Representation/
        ├── Temporal_Pathway_Comparison.pdf
        ├── Temporal_Pathway_Comparison.png
        └── Temporal_Pathway_Comparison.tiff
```

## Analysis and Scripts

### 1. 3D Graph Generation

**Directory:** `3D Graph Generation/`

Three Python scripts are provided to generate 3D bar-plot visualisations of pathway database query results:

| Script | Input dataset | Analysis |
|---|---|---|
| `3D-Condition Graph.py` | `Conditions.csv` | Visualisation of results from 30 condition-based queries |
| `3D-Gene Graph.py` | `Genes.csv` | Visualisation of results from 100 gene-based queries |
| `3D-Pathway Graph.py` | `Pathways.csv` | Visualisation of results from 50 pathway-name-based queries |

The plots represent the number of pathway-related results retrieved from each database for the corresponding query. Each graph provides a comparative overview of database representation across the respective query set.

**Output:** Three-dimensional bar plots in PNG format.

### 2. Friedman Statistical Test

**Directory:** `Friedman Statistical Test/`

The Friedman test was used to compare the results obtained from the 14 pathway databases across the three query types.

Separate R scripts were used for each query category:

| Script | Input dataset | Analysis |
|---|---|---|
| `Friedman-condition test.R` | `Condition-values.csv` | Statistical comparison of condition-based query results |
| `Friedman-gene test.R` | `Gene-values.csv` | Statistical comparison of gene-based query results |
| `Friedman-pathway test.R` | `Pathway-values.csv` | Statistical comparison of pathway-name-based query results |

The statistical analysis includes:

- **Friedman test:** Evaluates differences in database-level results across matched query units.
- **Database ranking:** Provides a comparative ranking of pathway databases based on their results.
- **Paired post-hoc analysis:** Performs pairwise comparisons between databases following the omnibus test, where applicable.
- **Multiple-testing correction:** Benjamini–Hochberg adjustment is applied to post-hoc p-values, where implemented in the corresponding scripts.

The scripts generate the following output files:

| Output file | Description |
|---|---|
| `Friedman_Test.csv` | Results of the omnibus Friedman test |
| `Database_Ranking.csv` | Comparative ranking of databases |
| `Database_Summary.csv` | Summary statistics for database-level results |
| `*_Database_Friedman_Ranks.csv` | Query-wise database ranks |

Results are organised into separate directories for condition-based, gene-based, and pathway-based analyses.

### 3. Temporal Comparison of Pathway Database Representation

**Directory:** `Temporal Comparison Representation/`

**Script:** `temporal_pathway_comparison.R`

This script performs a descriptive temporal comparison of pathway-associated gene counts between 2022 and 2026.

The analysis includes four selected pathways represented across six pathway databases. The comparison examines changes in the number of pathway-associated genes reported by each database between the two time points.

The absolute change is calculated as:

`Change = Gene count (2026) − Gene count (2022)`

The resulting visualisation presents the gene counts for both years across the selected pathways and databases.

**Output formats:**
- PDF
- PNG
- TIFF

This analysis provides a descriptive assessment of changes in pathway representation over time and does not, by itself, test the statistical significance of temporal differences.

## Input Data

All input datasets are provided in the `Input_Data/` directory.

The input files are organised according to the corresponding analysis:

| Directory | Files | Purpose |
|---|---|---|
| `3D Graph Generation/` | `Conditions.csv`, `Genes.csv`, `Pathways.csv` | Input data for 3D visualisation |
| `Friedman Statistical Test/` | `Condition-values.csv`, `Gene-values.csv`, `Pathway-values.csv` | Input data for statistical comparison |
| `Temporal Comparison Representation/` | `Temporal_Pathway_Comparison_Data.csv` | Input data for temporal comparison |

The input datasets should retain the column names and data organisation expected by their respective scripts.

## Requirements

### Python

**Recommended version:** Python 3.9 or later.

The 3D graph-generation scripts require the following packages:

- NumPy
- Pandas
- Matplotlib

Install the Python dependencies from the repository root:

```bash
python -m pip install -r requirements.txt
```

### R

The statistical comparison and temporal comparison scripts require R.

Use the package dependencies specified in the respective R scripts. Install any missing packages before execution.

## How to Run

Run the scripts from the **repository root directory** to ensure that relative input and output paths resolve correctly.

### 1. Generate 3D graphs

```bash
python "3D Graph Generation/3D-Condition Graph.py"
```

```bash
python "3D Graph Generation/3D-Gene Graph.py"
```

```bash
python "3D Graph Generation/3D-Pathway Graph.py"
```

### 2. Perform Friedman statistical analysis

```bash
Rscript "Friedman Statistical Test/Friedman-condition test.R"
```

```bash
Rscript "Friedman Statistical Test/Friedman-gene test.R"
```

```bash
Rscript "Friedman Statistical Test/Friedman-pathway test.R"
```

### 3. Perform temporal comparison

```bash
Rscript "Temporal Comparison Representation/temporal_pathway_comparison.R"
```

**Note:** These commands assume that the scripts define their input and output paths internally. If command-line arguments are required by a script, provide those arguments as specified in its source code.

## Results

The `Results/` directory contains the outputs generated by the analysis scripts. Results are organised according to the corresponding analysis and query category to facilitate interpretation and reproducibility.

The repository includes:
- 3D visualisations of pathway database query results.
- Statistical summaries and database rankings from the Friedman analyses.
- Temporal comparison plots of pathway-associated gene counts between 2022 and 2026.

## Reproducibility

The scripts and input datasets are provided to support reproducibility of the analyses described in the associated study. For independent reproduction, users should retain the input data structure, use compatible software versions, and execute the scripts from the repository root.

Database versions, access dates, query definitions, and any database-specific filtering or preprocessing should be reported in the associated manuscript or supplementary methods.

## License

This project is distributed under the MIT License. See the `LICENSE` file for details. The copyright holder should be updated as appropriate before public release.

## Citation

If you use this repository in your research, please cite the associated publication and the repository version used. The `CITATION.cff` file provides citation metadata for the repository.
