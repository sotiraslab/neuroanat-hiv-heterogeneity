options(repos = c(
  ggseg = 'https://ggseg.r-universe.dev',
  CRAN = 'https://cloud.r-project.org'))

install.packages(c('ggsegJHU', 'ggseg'))

library(ggseg)
library(ggsegJHU)
library(dplyr)
library(readr)
library(ggplot2)
library(sf)

# --------------------

args <- commandArgs(trailingOnly = TRUE)
measure <- args[1]

csv_path <- paste0("../results/tables/DTI/", measure, "_jhu_pval_raw.csv")
fa_data <- read_csv(csv_path)
jhu_poly_data <- jhu$data
comparison_configs <- list(
  pairwise = list(cols = c("S1 vs. S2", "S1 vs. S3", "S2 vs. S3"), out_dir = "../results/figures/DTI/pairwise_comparisons_ggseg"),
  control = list(cols = c("CU vs. S1", "CU vs. S2", "CU vs. S3"), out_dir = "../results/figures/DTI/control_comparisons_ggseg")
)

create_plots <- function(comparison_type, comparison_cols, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (pval_column in comparison_cols) {
    jhu_poly_data_joined <- jhu_poly_data %>%
      left_join(fa_data %>% select(ROI, all_of(pval_column)), by = c("region" = "ROI")) %>%
      mutate(filtered_pval = ifelse(.data[[pval_column]] >= 0.05, NA, .data[[pval_column]]))
    
    jhu$data <- jhu_poly_data_joined
    
    p <- ggseg(atlas = jhu) +
      aes(fill = -log10(filtered_pval)) +
      scale_fill_viridis_c(
        option = "plasma", 
        na.value = "grey80",
        limits = c(1.2, 3.3),
        breaks = seq(1.5, 3.0, by = 0.5)
      ) + theme_minimal() + labs(fill = "-log10(p-value)") + theme(
        legend.title = element_text(size = 14), legend.text = element_text(size = 12), legend.position = "bottom"
      ) + guides(fill = guide_colorbar(barwidth = 15, barheight = 1))
      
    filename <- paste0(measure, "_", gsub(" ", "_", gsub("\\.", "", tolower(pval_column))), ".png")
    ggsave(file.path(out_dir, filename), plot = p, width = 24, height = 16, dpi = 300, units = "in")

    eps_filename <- paste0(measure, "_", gsub(" ", "_", gsub("\\.", "", tolower(pval_column))), ".eps")
    ggsave(file.path(out_dir, eps_filename), plot = p, device = "eps", width = 24, height = 16, units = "in")
  }
}

for (comp_type in names(comparison_configs)) {
  config <- comparison_configs[[comp_type]]
  cat("Generating", comp_type, "comparisons for", measure, "...\n")
  create_plots(comp_type, config$cols, config$out_dir)
}
