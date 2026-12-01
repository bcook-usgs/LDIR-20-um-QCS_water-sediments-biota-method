####Libraries####
library(tidyverse)
library(readxl)
library(purrr)
library(janitor)
library(readr)
library(forcats)


####Experiment 1#####

#read cleaned up data

folder_path = "Data Analysis/Cleaned Data/Experiment 1 - QCS reproducibility"

ex1_data <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(csv)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read.csv(f))


#Examine QCS Reproducibility on LDIR

PolymerIDs <- c(
  "PE",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)"
)

pe_variants <- c("PE", "Polyethylene (PE)", "Polyethylene Chlorinated")

ex1_data_QCS <- ex1_data |> 
  map(\(df) {
    df |>
      filter(
        identification %in% PolymerIDs
      ) |> 
      mutate(
        identification = if_else(
          identification %in% pe_variants,
          "Polyethylene (PE)",
          identification
        )
      )
  })



ex1_polymer_summary <- ex1_data_QCS |>
  map(\(df) count(df, identification, name = "n")) |>
  list_rbind(names_to = "table_id") |>
  complete(table_id, identification, fill = list(n = 0)) |>
  group_by(identification) |>
  summarise(
    n_tables = n(),
    mean_count = mean(n),
    sd_count = sd(n),
    se_count = sd(n) / sqrt(n()),
    .groups = "drop"
  ) |>
  arrange(desc(mean_count))

#Graph the results

ex1_counts_long <- ex1_data_QCS |>
  map(\(df) count(df, identification, name = "n")) |>
  list_rbind(names_to = "table_id") |>
  complete(table_id, identification = unique(identification), fill = list(n = 0))

ex1_polymer_boxplot <- ex1_counts_long |>
  mutate(identification = fct_reorder(identification, n, .fun = median)) |>
  ggplot(aes(x = identification, y = n)) +
  geom_boxplot(
    fill = "#90cdf4",
    color = "#1a365d",
    width = 0.55,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.14,
    alpha = 0.65,
    size = 1.8,
    color = "#1a365d"
  ) +
  coord_flip() +
  labs(
    title = "Distribution of Particle Counts Across Tables by Polymer Identification",
    subtitle = paste("n =", n_distinct(ex1_counts_long$table_id), "tables per polymer"),
    x = NULL,
    y = "Particle Count per Table"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

print(ex1_polymer_boxplot)

ex1_polymer_plot <- ex1_polymer_summary |>
  mutate(identification = fct_reorder(identification, mean_count)) |>
  ggplot(aes(x = identification, y = mean_count)) +
  geom_col(fill = "#2b6cb0", alpha = 0.85, width = 0.65) +
  geom_errorbar(
    aes(
      ymin = pmax(0, mean_count - se_count),
      ymax = mean_count + se_count
    ),
    width = 0.2,
    linewidth = 0.6,
    color = "#1a202c"
  ) +
  coord_flip() +
  labs(
    title = "Mean Particle Count (± SE) by Polymer Identification",
    subtitle = paste("Across", max(ex1_polymer_summary$n_tables, na.rm = TRUE), "tables"),
    x = NULL,
    y = "Mean Count Across Tables (± SE)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

print(ex1_polymer_plot)

####Experiment 2#####
####Experiment 3#####









####Experiment 4#####








####Experiment 5#####

exp5_dir <- "Data Analysis/Cleaned Data/Experiment 5 - LDIR reproducibility"

# 1. Read cleaned CSVs and tag each file with its rep name and sample group
exp5_files <- list.files(
  path = exp5_dir,
  pattern = "\\.csv$",
  full.names = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  imap(\(f, nm) {
    read_csv(f, show_col_types = FALSE) |>
      mutate(
        rep_file = nm,
        sample_group = sub("_rep[0-9]+$", "", nm)
      )
  })

# 2. Per-replicate totals and polymer counts
exp5_rep_totals <- exp5_files |>
  map(\(df) {
    tibble(
      rep_file = unique(df$rep_file)[1],
      sample_group = unique(df$sample_group)[1],
      total_microplastics = nrow(df)
    )
  }) |>
  list_rbind()

exp5_rep_polymers <- exp5_files |>
  map(\(df) {
    df |>
      count(rep_file, sample_group, identification, name = "n")
  }) |>
  list_rbind() |>
  complete(
    nesting(rep_file, sample_group),
    identification,
    fill = list(n = 0)
  )

#  Mean, SD, and RSD (%) across replicates for TOTAL microplastics per sample group
exp5_total_summary <- exp5_rep_totals |>
  group_by(sample_group) |>
  summarise(
    n_reps = n(),
    mean_total = mean(total_microplastics),
    sd_total = sd(total_microplastics),
    rsd_total_pct = if_else(
      mean_total > 0,
      (sd_total / mean_total) * 100,
      NA_real_
    ),
    .groups = "drop"
  )

#  Mean, SD, and RSD (%) across replicates for INDIVIDUAL polymers per sample group
exp5_polymer_summary <- exp5_rep_polymers |>
  group_by(sample_group, identification) |>
  summarise(
    n_reps = n(),
    mean_count = mean(n),
    sd_count = sd(n),
    rsd_count_pct = if_else(
      mean_count > 0,
      (sd_count / mean_count) * 100,
      NA_real_
    ),
    .groups = "drop"
  ) |>
  arrange(sample_group, desc(mean_count))



####Experiment 6####


exp6_dir <- "Data Analysis/Cleaned Data/Experiment 6 - Filter area extrapolation"

# 1. Read cleaned CSVs
exp6_files <- list.files(
  path = exp6_dir,
  pattern = "\\.csv$",
  full.names = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_csv(f, show_col_types = FALSE))

# 2. Extract filter_id and coverage_pct across all naming variants
cov_suffix_regex <- "_([0-9]+(\\.[0-9]+)?)\\s*percent(\\s+coverage)?$"

exp6_meta <- tibble(file_name = names(exp6_files)) |>
  mutate(
    coverage_pct = as.numeric(sub(
      paste0("^.*", cov_suffix_regex),
      "\\1",
      file_name,
      ignore.case = TRUE
    )),
    filter_id = sub(
      cov_suffix_regex,
      "",
      file_name,
      ignore.case = TRUE
    )
  )

# 3. Total microplastics: back-calculate to 100% and compare to OG 100%
exp6_total_recovery <- exp6_totals_long |>
  left_join(
    exp6_totals_long |>
      filter(coverage_pct == 100) |>
      select(filter_id, og_100_total = observed_total),
    by = "filter_id"
  ) |>
  filter(coverage_pct < 100) |>
  mutate(
    recovery_pct = if_else(
      og_100_total > 0,
      (backcalc_100_total / og_100_total) * 100,
      NA_real_
    ),
    diff_from_og = backcalc_100_total - og_100_total
  ) |>
  arrange(filter_id, coverage_pct)

# 4. Individual polymers: back-calculate to 100% and compare to OG 100%
exp6_polymers_long <- exp6_files |>
  imap(\(df, nm) {
    df |>
      count(identification, name = "observed_count") |>
      mutate(file_name = nm)
  }) |>
  list_rbind() |>
  left_join(exp6_meta, by = "file_name") |>
  complete(
    nesting(file_name, filter_id, coverage_pct),
    identification,
    fill = list(observed_count = 0)
  ) |>
  mutate(
    backcalc_100_count = observed_count * (100 / coverage_pct)
  )

exp6_polymer_recovery <- exp6_polymers_long |>
  left_join(
    exp6_polymers_long |>
      filter(coverage_pct == 100) |>
      select(filter_id, identification, og_100_count = observed_count),
    by = c("filter_id", "identification")
  ) |>
  filter(coverage_pct < 100) |>
  filter(observed_count > 0 | og_100_count > 0) |>
  mutate(
    recovery_pct = if_else(
      og_100_count > 0,
      (backcalc_100_count / og_100_count) * 100,
      NA_real_
    ),
    diff_from_og = backcalc_100_count - og_100_count
  ) |>
  arrange(filter_id, identification, coverage_pct)
####Experiment 7####
####Experiment 8####
#Method Detection Limit Determination

folder_path = "Data Analysis/Cleaned Data/Experiment 8 - Method detection limit"

ex8_data <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(csv)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read.csv(f))

MB_unfiltered_reagents_data <- 

MB_filtered_reagents_data <-

OAB_data <- 


