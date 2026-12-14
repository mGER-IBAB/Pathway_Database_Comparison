# TEMPORAL COMPARISON OF PATHWAY-ASSOCIATED GENE COUNTS
# Comparison: 2022 vs 2026
# ============================================================

# Install packages if required
packages <- c("ggplot2", "patchwork")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(ggplot2)
library(patchwork)

# ------------------------------------------------------------
# 1. INPUT DATA
# ------------------------------------------------------------

data_wide <- read.csv("Input_Data/Script3/Temporal_Pathway_Comparison_Data.csv", stringsAsFactors = FALSE, check.names = FALSE)

# ------------------------------------------------------------
# 2. DATABASE POSITIONING
# ------------------------------------------------------------

database_order <- c(
  "PANTHER",
  "Reactome",
  "PathDIP",
  "Pathway Commons",
  "KEGG",
  "ConsensusPathDB"
)

data_wide$y <- 7 - match(
  data_wide$Database,
  database_order
)

# Calculate changes
data_wide$Change <- data_wide$Year2026 -
                    data_wide$Year2022

# ------------------------------------------------------------
# 3. CONVERT DATA TO LONG FORMAT
# ------------------------------------------------------------

data_long <- rbind(

  data.frame(
    Pathway = data_wide$Pathway,
    Database = data_wide$Database,
    y = data_wide$y,
    Year = "2022",
    Count = data_wide$Year2022
  ),

  data.frame(
    Pathway = data_wide$Pathway,
    Database = data_wide$Database,
    y = data_wide$y,
    Year = "2026",
    Count = data_wide$Year2026
  )

)

data_long$Year <- factor(
  data_long$Year,
  levels = c("2022", "2026")
)

# ------------------------------------------------------------
# 4. COLOUR AND SHAPE SETTINGS
# ------------------------------------------------------------

year_colors <- c(
  "2022" = "#3776AB",
  "2026" = "#D98236"
)

year_shapes <- c(
  "2022" = 16,
  "2026" = 18
)

# ------------------------------------------------------------
# 5. FUNCTION TO GENERATE INDIVIDUAL PANELS
# ------------------------------------------------------------

make_pathway_plot <- function(
    pathway_name,
    xmin,
    xmax,
    xbreaks
) {

  # Select pathway data
  plot_data <- subset(
    data_long,
    Pathway == pathway_name
  )

  segment_data <- subset(
    data_wide,
    Pathway == pathway_name
  )

  # Position numerical labels above/below points
  plot_data$label_y <- ifelse(
    plot_data$Year == "2022",
    plot_data$y + 0.19,
    plot_data$y - 0.19
  )

  # Generate plot
  p <- ggplot() +

    # Connecting lines between years
    geom_segment(
      data = segment_data,
      aes(
        x = Year2022,
        xend = Year2026,
        y = y,
        yend = y
      ),
      color = "grey75",
      linewidth = 0.55
    ) +

    # Data points
    geom_point(
      data = plot_data,
      aes(
        x = Count,
        y = y,
        color = Year,
        shape = Year
      ),
      size = 2.8
    ) +

    # Numerical labels
    geom_text(
      data = plot_data,
      aes(
        x = Count,
        y = label_y,
        label = Count
      ),
      color = "black",
      size = 3.0,
      fontface = "bold",
      vjust = 0.5
    ) +

    # Colours
    scale_color_manual(
      values = year_colors,
      name = NULL
    ) +

    # Shapes
    scale_shape_manual(
      values = year_shapes,
      name = NULL
    ) +

    # X-axis
    scale_x_continuous(
      limits = c(xmin, xmax),
      breaks = xbreaks,
      expand = expansion(mult = c(0, 0))
    ) +

    # Y-axis
    scale_y_continuous(
      breaks = 1:6,
      labels = database_order,
      limits = c(0.5, 6.5),
      expand = expansion(mult = c(0, 0))
    ) +

    # Titles and axis labels
    labs(
      title = pathway_name,
      x = "Number of pathway-associated genes",
      y = NULL
    ) +

    # Theme
    theme_classic(
      base_size = 10
    ) +

    theme(

      plot.title = element_text(
        size = 12,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 12)
      ),

      axis.title.x = element_text(
        size = 10,
        color = "black",
        margin = margin(t = 6)
      ),

      axis.text.x = element_text(
        size = 9,
        color = "black"
      ),

      axis.text.y = element_text(
        size = 8.5,
        color = "black"
      ),

      axis.ticks.y = element_blank(),

      axis.line = element_line(
        color = "black",
        linewidth = 0.4
      ),

      panel.grid.major.x = element_line(
        color = "grey90",
        linewidth = 0.35
      ),

      panel.grid.minor.x = element_blank(),

      panel.grid.major.y = element_blank(),

      legend.position = "bottom",

      legend.text = element_text(
        size = 9
      ),

      legend.key.width = unit(0.8, "cm"),

      plot.margin = margin(
        t = 8,
        r = 12,
        b = 8,
        l = 8
      )
    )

  return(p)
}

# ------------------------------------------------------------
# 6. GENERATE FOUR PANELS
# ------------------------------------------------------------

p1 <- make_pathway_plot(
  pathway_name = "mTOR",
  xmin = -60,
  xmax = 450,
  xbreaks = seq(0, 400, 100)
)

p2 <- make_pathway_plot(
  pathway_name = "MAPK",
  xmin = -100,
  xmax = 950,
  xbreaks = seq(0, 800, 200)
)

p3 <- make_pathway_plot(
  pathway_name = "DNA double-strand break response",
  xmin = -25,
  xmax = 180,
  xbreaks = seq(-25, 175, 25)
)

p4 <- make_pathway_plot(
  pathway_name = "Toll-like receptor",
  xmin = -100,
  xmax = 850,
  xbreaks = seq(0, 800, 200)
)

# ------------------------------------------------------------
# 7. COMBINE THE FOUR PANELS
# ------------------------------------------------------------

final_plot <- (
  (p1 | p2) /
  (p3 | p4)
) +

  plot_layout(
    guides = "collect"
  ) +

  plot_annotation(
    title = "Temporal comparison of pathway-associated gene counts",
    theme = theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 10)
      )
    )
  ) &

  theme(
    legend.position = "bottom"
  )

# Display figure
print(final_plot)

# ------------------------------------------------------------
dir.create("Results/Script3", recursive = TRUE, showWarnings = FALSE)

# 8. SAVE FIGURE
# ------------------------------------------------------------

# High-resolution TIFF (recommended for manuscript submission)
ggsave(
  filename = "Results/Script3/Temporal_Pathway_Comparison.tiff",
  plot = final_plot,
  width = 12,
  height = 9,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# High-resolution PNG
ggsave(
  filename = "Results/Script3/Temporal_Pathway_Comparison.png",
  plot = final_plot,
  width = 12,
  height = 9,
  units = "in",
  dpi = 600,
  bg = "white"
)

# PDF (vector format)
ggsave(
  filename = "Results/Script3/Temporal_Pathway_Comparison.pdf",
  plot = final_plot,
  width = 12,
  height = 9,
  units = "in",
  bg = "white"
)

# ------------------------------------------------------------
# 9. EXPORT DATA WITH CALCULATED CHANGES
# ------------------------------------------------------------

write.csv(
  data_wide[
    ,
    c(
      "Pathway",
      "Database",
      "Year2022",
      "Year2026",
      "Change"
    )
  ],
  "Results/Script3/Temporal_Pathway_Comparison_Data.csv",
  row.names = FALSE
)

cat(
  "\nFigure and data files generated successfully!\n"
)
