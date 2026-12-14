
# ============================================================
# FRIEDMAN TEST
# 50 PATHWAYS x 14 DATABASES
# ============================================================
#
# INPUT:
#   Pathway-values.csv
#
# ROWS:
#   Pathways
#
# COLUMNS:
#   1 pathway-name column
#   14 database columns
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
# OUTPUT DIRECTORY:
#   Friedman_Pathway_Results
#
# ============================================================


# ============================================================
# 1. CLEAR WORKSPACE
# ============================================================

rm(list = ls())


# ============================================================
# 2. SET INPUT FILE
# ============================================================

input_file <- "Pathway-values.csv"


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

cat(
  "Number of pathways:",
  nrow(data),
  "\n"
)

cat(
  "Number of columns:",
  ncol(data),
  "\n\n"
)

cat("Column names:\n")
print(colnames(data))

cat("\nFirst 5 pathways:\n")
print(head(data, 5))


# ============================================================
# 5. CHECK EXPECTED DIMENSIONS
# ============================================================

if (nrow(data) != 50) {

  warning(
    "Expected 50 pathways, but found ",
    nrow(data),
    " rows."
  )

}

if (ncol(data) != 15) {

  warning(
    "Expected 15 columns ",
    "(1 pathway column + 14 databases), ",
    "but found ",
    ncol(data),
    " columns."
  )

}


# ============================================================
# 6. IDENTIFY PATHWAY COLUMN
# ============================================================

pathway_column <- "Pathway"

if (!pathway_column %in% colnames(data)) {

  stop(
    "\nERROR: 'Pathway' column was not found.\n\n",
    "Please rename your pathway-name column to 'Pathway'."
  )

}


# ============================================================
# 7. IDENTIFY DATABASE COLUMNS
# ============================================================

database_columns <- setdiff(
  colnames(data),
  pathway_column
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
# 8. CHECK DUPLICATE PATHWAYS
# ============================================================

duplicate_pathways <- duplicated(
  data[[pathway_column]]
)

if (any(duplicate_pathways)) {

  cat(
    "\nWARNING: Duplicate pathway names detected:\n\n"
  )

  print(
    data[[pathway_column]][duplicate_pathways]
  )

} else {

  cat(
    "\nNo duplicate pathway names detected.\n"
  )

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

score_data <- score_data_raw

non_numeric_counts <- sapply(
  score_data_raw,
  function(x) {

    converted <- suppressWarnings(
      as.numeric(
        as.character(x)
      )
    )

    sum(
      is.na(converted) &
        !is.na(x) &
        trimws(as.character(x)) != ""
    )

  }
)

cat("\n============================================================\n")
cat("NON-NUMERIC VALUE CHECK\n")
cat("============================================================\n\n")

print(non_numeric_counts)

if (any(non_numeric_counts > 0)) {

  cat(
    "\nWARNING: Non-numeric values were detected.\n"
  )

  cat(
    "These values will be converted to NA.\n"
  )

}

score_data[] <- lapply(
  score_data_raw,
  function(x) {

    suppressWarnings(
      as.numeric(
        as.character(x)
      )
    )

  }
)

colnames(score_data) <- database_columns


# ============================================================
# 11. CHECK MISSING VALUES
# ============================================================

cat("\n============================================================\n")
cat("MISSING VALUES\n")
cat("============================================================\n\n")

missing_counts <- colSums(
  is.na(score_data)
)

print(missing_counts)


# Identify pathways with missing values before removal

missing_rows <- !complete.cases(
  score_data
)

removed_pathways <- data.frame()

if (any(missing_rows)) {

  cat(
    "\nWARNING: Missing values detected.\n"
  )

  cat(
    "Pathways containing missing values will be removed\n",
    "from the Friedman analysis.\n\n"
  )

  removed_pathways <- data.frame(

    Pathway = data[[pathway_column]][missing_rows],

    Missing_Databases = apply(
      score_data[missing_rows, , drop = FALSE],
      1,
      function(x) {

        paste(
          database_columns[is.na(x)],
          collapse = ", "
        )

      }
    ),

    stringsAsFactors = FALSE

  )

}


# ============================================================
# 12. REMOVE INCOMPLETE PATHWAYS
# ============================================================

complete_rows <- complete.cases(
  score_data
)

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
  "\nPathways used in analysis:",
  nrow(score_data),
  "\n"
)


# ============================================================
# 13. CHECK MINIMUM DATA REQUIREMENTS
# ============================================================

if (nrow(score_data) < 2) {

  stop(
    "\nERROR: Fewer than 2 complete pathways remain.\n",
    "Friedman test cannot be performed."
  )

}

if (ncol(score_data) < 2) {

  stop(
    "\nERROR: At least two databases are required."
  )

}


# ============================================================
# 14. DESCRIPTIVE STATISTICS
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
# 15. CREATE SCORE MATRIX
# ============================================================

score_matrix <- as.matrix(
  score_data
)


# ============================================================
# 16. FRIEDMAN TEST
# ============================================================

cat("\n============================================================\n")
cat("FRIEDMAN TEST\n")
cat("============================================================\n\n")

# Rows    = pathways / blocks
# Columns = databases / treatments
#
# Each pathway is treated as a matched block.

friedman_result <- friedman.test(
  score_matrix
)

print(friedman_result)


# Extract statistics

chi_square <- as.numeric(
  friedman_result$statistic
)

degrees_freedom <- as.numeric(
  friedman_result$parameter
)

p_value <- as.numeric(
  friedman_result$p.value
)

cat(
  "\nChi-squared:",
  chi_square,
  "\n"
)

cat(
  "Degrees of freedom:",
  degrees_freedom,
  "\n"
)

cat(
  "P-value:",
  format.pval(
    p_value,
    digits = 6
  ),
  "\n"
)


# ============================================================
# 17. KENDALL'S W EFFECT SIZE
# ============================================================

# Kendall's W measures the effect size / concordance
# associated with the Friedman test.
#
# W = Chi-square / [N x (k - 1)]
#
# N = number of pathways
# k = number of databases

N <- nrow(score_matrix)

k <- ncol(score_matrix)

kendall_W <- chi_square / (
  N * (k - 1)
)

cat(
  "\nKendall's W:",
  round(kendall_W, 6),
  "\n"
)


# ============================================================
# 18. FRIEDMAN TEST INTERPRETATION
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
    "are not equivalent across the pathways.\n"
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
# 19. CALCULATE FRIEDMAN RANKS
# ============================================================

# For each pathway:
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
# 20. CALCULATE MEAN FRIEDMAN RANK
# ============================================================

mean_friedman_rank <- colMeans(
  rank_matrix
)


# ============================================================
# 21. CREATE DATABASE RANKING TABLE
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
# 22. SORT DATABASES BY FRIEDMAN MEAN RANK
# ============================================================

# Higher score = better database.
#
# Therefore:
# Higher Friedman mean rank = better database.
#
# This ranking is descriptive and does not establish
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
# 23. CREATE PATHWAY x DATABASE FRIEDMAN RANK TABLE
# ============================================================

rank_table <- as.data.frame(
  rank_matrix,
  check.names = FALSE
)

rank_table$Pathway <- data[[pathway_column]]

rank_table <- rank_table[
  ,
  c(
    "Pathway",
    database_columns
  ),
  drop = FALSE
]


# ============================================================
# 24. CREATE FRIEDMAN SUMMARY TABLE
# ============================================================

friedman_summary <- data.frame(

  Test = "Friedman test",

  Number_of_Pathways = N,

  Number_of_Databases = k,

  Chi_Squared = chi_square,

  Degrees_of_Freedom = degrees_freedom,

  P_Value = p_value,

  Kendall_W = kendall_W,

  stringsAsFactors = FALSE

)


# ============================================================
# 25. CREATE OUTPUT DIRECTORY
# ============================================================

output_dir <- "Friedman_Pathway_Results"

if (!dir.exists(output_dir)) {

  dir.create(
    output_dir,
    recursive = TRUE
  )

}


# ============================================================
# 26. SAVE FRIEDMAN TEST RESULTS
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
# 27. SAVE DATABASE SUMMARY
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
# 28. SAVE DATABASE RANKING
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
# 29. SAVE PATHWAY x DATABASE FRIEDMAN RANKS
# ============================================================

write.csv(

  rank_table,

  file.path(
    output_dir,
    "Pathway_Database_Friedman_Ranks.csv"
  ),

  row.names = FALSE

)


# ============================================================
# 30. SAVE REMOVED PATHWAYS
# ============================================================

if (nrow(removed_pathways) > 0) {

  write.csv(

    removed_pathways,

    file.path(
      output_dir,
      "Removed_Pathways.csv"
    ),

    row.names = FALSE

  )

}


# ============================================================
# 31. FINAL CONSOLE SUMMARY
# ============================================================

cat("\n\n")
cat("============================================================\n")
cat("                 ANALYSIS COMPLETE\n")
cat("============================================================\n\n")

cat(
  "Pathways analyzed:      ",
  N,
  "\n"
)

cat(
  "Databases analyzed:     ",
  k,
  "\n"
)

cat(
  "Friedman chi-square:    ",
  round(chi_square, 6),
  "\n"
)

cat(
  "Degrees of freedom:     ",
  degrees_freedom,
  "\n"
)

cat(
  "Friedman p-value:       ",
  format.pval(
    p_value,
    digits = 6
  ),
  "\n"
)

cat(
  "Kendall's W:            ",
  round(kendall_W, 6),
  "\n\n"
)

cat(
  "Complete pathways used:",
  N,
  "\n"
)

cat(
  "Pathways removed:       ",
  nrow(removed_pathways),
  "\n\n"
)

cat("DATABASE RANKING:\n\n")

print(
  ranking_table,
  row.names = FALSE
)

cat("\nResults saved to:\n")

cat(
  normalizePath(output_dir),
  "\n\n"
)

cat("Output files:\n")
cat("  1. Friedman_Test.csv\n")
cat("  2. Database_Summary.csv\n")
cat("  3. Database_Ranking.csv\n")
cat("  4. Pathway_Database_Friedman_Ranks.csv\n")
cat("  5. Removed_Pathways.csv (if applicable)\n")

cat("\n============================================================\n")
