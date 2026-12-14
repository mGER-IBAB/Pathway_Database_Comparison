
# ============================================================
# FRIEDMAN TEST
# 100 GENES x 14 DATABASES
# ============================================================
#
# INPUT:
#   Gene-values.csv
#
# ROWS:
#   Genes
#
# COLUMNS:
#   Gene Name + 14 databases
#
# STATISTICAL ANALYSIS:
#   1. Descriptive statistics
#   2. Friedman test
#   3. Kendall's W effect size
#   4. Friedman mean ranks
#   5. Database ranking
#
# ASSUMPTION:
#   Higher score = better database
#
# ============================================================


# ============================================================
# 1. CLEAR WORKSPACE
# ============================================================

rm(list = ls())


# ============================================================
# 2. SET INPUT FILE
# ============================================================

input_file <- "Gene-values.csv"


# ============================================================
# 3. READ CSV
# ============================================================

data <- read.csv(
  input_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# 4. INSPECT DATA
# ============================================================

cat("\n============================================================\n")
cat("DATA INFORMATION\n")
cat("============================================================\n\n")

cat("Number of genes:", nrow(data), "\n")
cat("Number of columns:", ncol(data), "\n\n")

cat("Column names:\n")
print(colnames(data))

cat("\nFirst 6 rows:\n")
print(head(data))


# ============================================================
# 5. CHECK EXPECTED DIMENSIONS
# ============================================================

if (nrow(data) != 100) {

  warning(
    "Expected 100 genes, but found ",
    nrow(data),
    " rows."
  )

}

if (ncol(data) != 15) {

  warning(
    "Expected 15 columns (1 gene column + 14 databases), ",
    "but found ",
    ncol(data),
    " columns."
  )

}


# ============================================================
# 6. IDENTIFY GENE COLUMN
# ============================================================

gene_column <- "Gene Name"

if (!gene_column %in% colnames(data)) {

  stop(
    "\nERROR: Column 'Gene Name' was not found.\n\n",
    "Please rename your gene column to 'Gene Name'."
  )

}


# ============================================================
# 7. IDENTIFY DATABASE COLUMNS
# ============================================================

database_columns <- setdiff(
  colnames(data),
  gene_column
)

cat("\n============================================================\n")
cat("DATABASE INFORMATION\n")
cat("============================================================\n\n")

cat(
  "Number of databases:",
  length(database_columns),
  "\n\n"
)

print(database_columns)

if (length(database_columns) != 14) {

  stop(
    "\nERROR: Expected exactly 14 database columns, but found ",
    length(database_columns),
    ".\n",
    "Please check the input CSV."
  )

}


# ============================================================
# 8. CHECK DUPLICATE GENES
# ============================================================

duplicate_genes <- duplicated(
  data[[gene_column]]
)

if (any(duplicate_genes)) {

  cat("\nWARNING: Duplicate gene names detected:\n\n")

  print(
    data[[gene_column]][duplicate_genes]
  )

} else {

  cat("\nNo duplicate gene names detected.\n")

}


# ============================================================
# 9. EXTRACT SCORE DATA
# ============================================================

score_data_raw <- data[
  ,
  database_columns,
  drop = FALSE
]


# ============================================================
# 10. CONVERT DATABASE COLUMNS TO NUMERIC
# ============================================================

score_data <- as.data.frame(

  lapply(
    score_data_raw,
    function(x) {

      suppressWarnings(
        as.numeric(
          as.character(x)
        )
      )

    }
  ),

  check.names = FALSE

)

# Preserve original database names

colnames(score_data) <- database_columns


# ============================================================
# 11. CHECK FOR NON-NUMERIC VALUES
# ============================================================

cat("\n============================================================\n")
cat("NUMERIC VALUE CHECK\n")
cat("============================================================\n\n")

for (db in database_columns) {

  original <- score_data_raw[[db]]

  converted <- score_data[[db]]

  problematic <- is.na(converted) &
    !is.na(original)

  if (any(problematic)) {

    cat(
      "WARNING:",
      sum(problematic),
      "non-numeric value(s) detected in",
      db,
      "\n"
    )

  }

}


# ============================================================
# 12. CHECK MISSING VALUES
# ============================================================

cat("\n============================================================\n")
cat("MISSING VALUES\n")
cat("============================================================\n\n")

missing_counts <- colSums(
  is.na(score_data)
)

print(missing_counts)

if (any(missing_counts > 0)) {

  cat(
    "\nWARNING: Missing values detected.\n",
    "Genes containing one or more missing values will be removed.\n"
  )

}


# ============================================================
# 13. REMOVE INCOMPLETE GENES
# ============================================================

complete_rows <- complete.cases(
  score_data
)

removed_genes <- data[[gene_column]][
  !complete_rows
]

if (length(removed_genes) > 0) {

  cat(
    "\nGenes removed because of missing/non-numeric values:",
    length(removed_genes),
    "\n\n"
  )

  print(removed_genes)

}

score_data <- score_data[
  complete_rows,
  ,
  drop = FALSE
]

data <- data[
  complete_rows,
  ,
  drop = FALSE
]

cat(
  "\nGenes used in analysis:",
  nrow(score_data),
  "\n"
)


# ============================================================
# 14. CHECK MINIMUM DATA REQUIREMENTS
# ============================================================

if (nrow(score_data) < 2) {

  stop(
    "\nERROR: Fewer than 2 complete genes remain.\n",
    "Friedman analysis cannot be performed."
  )

}

if (ncol(score_data) < 2) {

  stop(
    "\nERROR: At least two databases are required."
  )

}


# ============================================================
# 15. CREATE SCORE MATRIX
# ============================================================

score_matrix <- as.matrix(
  score_data
)


# ============================================================
# 16. DESCRIPTIVE STATISTICS
# ============================================================

cat("\n============================================================\n")
cat("DESCRIPTIVE STATISTICS\n")
cat("============================================================\n\n")

summary_table <- data.frame(

  Database = database_columns,

  N = sapply(
    score_data,
    function(x) sum(!is.na(x))
  ),

  Mean = sapply(
    score_data,
    mean,
    na.rm = TRUE
  ),

  SD = sapply(
    score_data,
    sd,
    na.rm = TRUE
  ),

  Median = sapply(
    score_data,
    median,
    na.rm = TRUE
  ),

  Min = sapply(
    score_data,
    min,
    na.rm = TRUE
  ),

  Max = sapply(
    score_data,
    max,
    na.rm = TRUE
  ),

  stringsAsFactors = FALSE

)

print(
  summary_table,
  row.names = FALSE
)


# ============================================================
# 17. FRIEDMAN TEST
# ============================================================

cat("\n============================================================\n")
cat("FRIEDMAN TEST\n")
cat("============================================================\n\n")

# Rows    = genes / blocks
# Columns = databases / treatments
#
# Each gene is treated as a matched block.

friedman_result <- friedman.test(
  score_matrix
)

print(friedman_result)


# Extract Friedman statistics

chi_square <- as.numeric(
  friedman_result$statistic
)

degrees_freedom <- as.numeric(
  friedman_result$parameter
)

p_value <- as.numeric(
  friedman_result$p.value
)


# ============================================================
# 18. KENDALL'S W
# ============================================================

# Kendall's W is the effect-size / concordance measure
# associated with the Friedman test.
#
# W = Chi-square / [N x (k - 1)]
#
# N = number of genes
# k = number of databases
#
# W ranges approximately from 0 to 1.

N <- nrow(score_matrix)

k <- ncol(score_matrix)

kendall_W <- chi_square / (
  N * (k - 1)
)

cat("\nChi-squared =", chi_square)
cat("\nDegrees of freedom =", degrees_freedom)
cat("\nP-value =", p_value)
cat("\nKendall's W =", kendall_W, "\n")


# ============================================================
# 19. FRIEDMAN TEST INTERPRETATION
# ============================================================

cat("\n============================================================\n")
cat("FRIEDMAN TEST INTERPRETATION\n")
cat("============================================================\n\n")

if (p_value < 0.05) {

  cat(
    "RESULT: Statistically significant.\n\n"
  )

  cat(
    "There is evidence that the database score distributions\n",
    "are not equivalent across the genes.\n"
  )

} else {

  cat(
    "RESULT: Not statistically significant.\n\n"
  )

  cat(
    "There is insufficient evidence to conclude that\n",
    "the database score distributions differ.\n"
  )

}


# ============================================================
# 20. CALCULATE FRIEDMAN RANKS
# ============================================================

# For each gene:
#
# Lowest score  = rank 1
# Highest score = rank 14
#
# Ties receive average ranks.
#
# Higher Friedman mean rank = better database.

cat("\n============================================================\n")
cat("CALCULATING FRIEDMAN RANKS\n")
cat("============================================================\n\n")

rank_matrix <- t(

  apply(
    score_matrix,
    1,
    function(x) {

      rank(
        x,
        ties.method = "average"
      )

    }
  )

)

colnames(rank_matrix) <- database_columns


# ============================================================
# 21. CALCULATE MEAN FRIEDMAN RANK
# ============================================================

mean_friedman_rank <- colMeans(
  rank_matrix
)


# ============================================================
# 22. CREATE DATABASE RANKING TABLE
# ============================================================

ranking_table <- data.frame(

  Database = database_columns,

  Mean_Score = colMeans(
    score_matrix
  ),

  Median_Score = apply(
    score_matrix,
    2,
    median
  ),

  SD = apply(
    score_matrix,
    2,
    sd
  ),

  Friedman_Mean_Rank =
    mean_friedman_rank,

  stringsAsFactors = FALSE

)


# ============================================================
# 23. SORT DATABASES BY FRIEDMAN MEAN RANK
# ============================================================

# Highest Friedman mean rank = Overall Rank 1
#
# This ranking is descriptive and does not indicate
# statistically significant pairwise differences.

ranking_table <- ranking_table[

  order(
    -ranking_table$Friedman_Mean_Rank
  ),

  ,
  drop = FALSE

]

ranking_table$Overall_Rank <- seq_len(
  nrow(ranking_table)
)

ranking_table <- ranking_table[

  ,
  c(
    "Overall_Rank",
    "Database",
    "Mean_Score",
    "Median_Score",
    "SD",
    "Friedman_Mean_Rank"
  ),

  drop = FALSE

]

cat("\n============================================================\n")
cat("DATABASE RANKING\n")
cat("============================================================\n\n")

print(
  ranking_table,
  row.names = FALSE
)


# ============================================================
# 24. CREATE GENE x DATABASE FRIEDMAN RANK TABLE
# ============================================================

rank_table <- as.data.frame(
  rank_matrix,
  check.names = FALSE
)

# Add gene names after filtering

rank_table$`Gene Name` <- data[[gene_column]]

# Put Gene Name first

rank_table <- rank_table[

  ,
  c(
    "Gene Name",
    database_columns
  ),

  drop = FALSE

]


# ============================================================
# 25. CREATE FRIEDMAN SUMMARY TABLE
# ============================================================

friedman_summary <- data.frame(

  Test = "Friedman test",

  Genes = N,

  Databases = k,

  Chi_Squared = chi_square,

  Degrees_of_Freedom =
    degrees_freedom,

  P_Value = p_value,

  Kendall_W = kendall_W,

  stringsAsFactors = FALSE

)


# ============================================================
# 26. CREATE OUTPUT DIRECTORY
# ============================================================

output_dir <- "Friedman_Gene_Results"

if (!dir.exists(output_dir)) {

  dir.create(
    output_dir,
    recursive = TRUE
  )

}


# ============================================================
# 27. SAVE FRIEDMAN RESULT
# ============================================================

write.csv(

  friedman_summary,

  file.path(
    output_dir,
    "Friedman_Test.csv"
  ),

  row.names = FALSE

)


# ============================================================
# 28. SAVE DATABASE SUMMARY
# ============================================================

write.csv(

  summary_table,

  file.path(
    output_dir,
    "Database_Summary.csv"
  ),

  row.names = FALSE

)


# ============================================================
# 29. SAVE DATABASE RANKING
# ============================================================

write.csv(

  ranking_table,

  file.path(
    output_dir,
    "Database_Ranking.csv"
  ),

  row.names = FALSE

)


# ============================================================
# 30. SAVE GENE x DATABASE FRIEDMAN RANKS
# ============================================================

write.csv(

  rank_table,

  file.path(
    output_dir,
    "Gene_Database_Friedman_Ranks.csv"
  ),

  row.names = FALSE

)


# ============================================================
# 31. SAVE REMOVED GENES
# ============================================================

if (length(removed_genes) > 0) {

  removed_gene_table <- data.frame(

    `Gene Name` = removed_genes,

    stringsAsFactors = FALSE

  )

  write.csv(

    removed_gene_table,

    file.path(
      output_dir,
      "Removed_Genes.csv"
    ),

    row.names = FALSE

  )

}


# ============================================================
# 32. FINAL CONSOLE SUMMARY
# ============================================================

cat("\n\n")
cat("============================================================\n")
cat("                    ANALYSIS COMPLETE\n")
cat("============================================================\n\n")

cat(
  "Genes analyzed:       ",
  N,
  "\n"
)

cat(
  "Databases analyzed:   ",
  k,
  "\n"
)

cat(
  "Friedman chi-square:  ",
  round(chi_square, 4),
  "\n"
)

cat(
  "Degrees of freedom:   ",
  degrees_freedom,
  "\n"
)

cat(
  "Friedman p-value:     ",
  format.pval(
    p_value,
    digits = 6
  ),
  "\n"
)

cat(
  "Kendall's W:          ",
  round(kendall_W, 6),
  "\n\n"
)

cat("DATABASE RANKING:\n\n")

print(
  ranking_table,
  row.names = FALSE
)

cat("\nResults saved to:\n")

cat(
  normalizePath(
    output_dir
  ),
  "\n\n"
)

cat("Output files:\n")
cat("  1. Friedman_Test.csv\n")
cat("  2. Database_Summary.csv\n")
cat("  3. Database_Ranking.csv\n")
cat("  4. Gene_Database_Friedman_Ranks.csv\n")
cat("  5. Removed_Genes.csv (if applicable)\n")

cat("\n============================================================\n")
