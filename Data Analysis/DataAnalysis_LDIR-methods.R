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
    rsd_count = (sd_count/mean_count)*100,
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

exp2_dir <- "Data Analysis/Cleaned Data/Experiment 2 - Sediments"

# 1. Load metadata and standardize Polyethylene naming
exp2_meta <- read_csv(file.path(exp2_dir, "exp2_metadata.csv"), show_col_types = FALSE)
qcs_meta  <- read_csv(file.path(exp2_dir, "qcs_metadata.csv"), show_col_types = FALSE)

pe_variants <- c("PE", "Polyethylene (PE)", "Polyethylene Chlorinated")

qcs_meta <- qcs_meta |>
  mutate(
    polymer = if_else(polymer %in% pe_variants, "Polyethylene (PE)", polymer)
  )

# 2. Load cleaned sample CSVs (excluding metadata files)
sample_paths <- list.files(exp2_dir, pattern = "\\.csv$", full.names = TRUE)
sample_paths <- sample_paths[!basename(sample_paths) %in% c("exp2_metadata.csv", "qcs_metadata.csv")]

exp2_files <- sample_paths |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) {
    read_csv(f, show_col_types = FALSE) |>
      mutate(
        identification = if_else(
          identification %in% pe_variants,
          "Polyethylene (PE)",
          identification
        )
      )
  })

# 3. Per-sample counts across all detected polymers, joined with metadata
all_polymers <- union(
  qcs_meta$polymer,
  exp2_files |> map(\(df) unique(df$identification)) |> unlist() |> unique()
)

exp2_all_counts <- exp2_files |>
  imap(\(df, pid) {
    df |>
      count(identification, name = "observed_count") |>
      mutate(PARENT_ID = pid)
  }) |>
  list_rbind() |>
  right_join(
    exp2_meta |> filter(PARENT_ID %in% names(exp2_files)),
    by = "PARENT_ID"
  ) |>
  complete(
    nesting(PARENT_ID, SEDIMENT_CONDITION, DIGESTION_CONDITION, SAMPLE_MASS, MS_VOL),
    identification = all_polymers,
    fill = list(observed_count = 0)
  ) |>
  mutate(
    conc_cc_g = observed_count / SAMPLE_MASS,
    is_qcs = identification %in% qcs_meta$polymer
  ) |>
  left_join(qcs_meta, by = c("identification" = "polymer"))

# 4. AMBIENT CONCENTRATION (cc/g) & STABILITY FOR QCS POLYMERS
exp2_qcs_amb_reps <- exp2_all_counts |>
  filter(is_qcs, DIGESTION_CONDITION == "AMB") |>
  rename(amb_conc_cc_g = conc_cc_g)

exp2_qcs_amb_stability <- exp2_qcs_amb_reps |>
  group_by(SEDIMENT_CONDITION, identification) |>
  summarise(
    n_amb = n(),
    mean_amb_cc_g = mean(amb_conc_cc_g),
    sd_amb_cc_g = sd(amb_conc_cc_g),
    se_amb_cc_g = sd_amb_cc_g / sqrt(n_amb),
    rsd_amb_pct = if_else(mean_amb_cc_g > 0, (sd_amb_cc_g / mean_amb_cc_g) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(SEDIMENT_CONDITION, identification)

# 5. MS EXPECTED COUNTS & RECOVERY FOR QCS POLYMERS
exp2_qcs_ms_by_sample <- exp2_all_counts |>
  filter(is_qcs, DIGESTION_CONDITION == "MS") |>
  left_join(
    exp2_qcs_amb_stability |> select(SEDIMENT_CONDITION, identification, mean_amb_cc_g),
    by = c("SEDIMENT_CONDITION", "identification")
  ) |>
  mutate(
    expected_amb_count = mean_amb_cc_g * SAMPLE_MASS,
    expected_spike_count = certified_conc_cc_ml * MS_VOL,
    expected_total_count = expected_amb_count + expected_spike_count,
    recovery_pct = if_else(
      expected_total_count > 0,
      (observed_count / expected_total_count) * 100,
      NA_real_
    )
  )

# 5a. Average MS recovery BY SEDIMENT CONDITION and polymer (n = 3 per sediment)
exp2_qcs_ms_by_sediment <- exp2_qcs_ms_by_sample |>
  group_by(SEDIMENT_CONDITION, identification) |>
  summarise(
    n_ms = n(),
    mean_recovery_pct = mean(recovery_pct, na.rm = TRUE),
    sd_recovery_pct = sd(recovery_pct, na.rm = TRUE),
    se_recovery_pct = sd_recovery_pct / sqrt(n_ms),
    rsd_recovery_pct = if_else(mean_recovery_pct > 0, (sd_recovery_pct / mean_recovery_pct) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(identification, SEDIMENT_CONDITION)

# 5b. Average MS recovery ACROSS ALL 9 MS SAMPLES by polymer
exp2_qcs_ms_overall <- exp2_qcs_ms_by_sample |>
  group_by(identification) |>
  summarise(
    n_ms = n(),
    mean_recovery_pct = mean(recovery_pct, na.rm = TRUE),
    sd_recovery_pct = sd(recovery_pct, na.rm = TRUE),
    se_recovery_pct = sd_recovery_pct / sqrt(n_ms),
    rsd_recovery_pct = if_else(mean_recovery_pct > 0, (sd_recovery_pct / mean_recovery_pct) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(desc(mean_recovery_pct))

# 6. OTHER (NON-QCS) POLYMERS ACROSS ALL SAMPLES (CONCENTRATION & STABILITY)
exp2_other_by_sediment <- exp2_all_counts |>
  filter(!is_qcs) |>
  group_by(SEDIMENT_CONDITION, identification) |>
  summarise(
    n_samples = n(),
    mean_count = mean(observed_count),
    mean_conc_cc_g = mean(conc_cc_g),
    sd_conc_cc_g = sd(conc_cc_g),
    se_conc_cc_g = sd_conc_cc_g / sqrt(n_samples),
    rsd_conc_pct = if_else(mean_conc_cc_g > 0, (sd_conc_cc_g / mean_conc_cc_g) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(identification, SEDIMENT_CONDITION)

exp2_other_overall <- exp2_all_counts |>
  filter(!is_qcs) |>
  group_by(identification) |>
  summarise(
    n_samples = n(),
    mean_count = mean(observed_count),
    mean_conc_cc_g = mean(conc_cc_g),
    sd_conc_cc_g = sd(conc_cc_g),
    se_conc_cc_g = sd_conc_cc_g / sqrt(n_samples),
    rsd_conc_pct = if_else(mean_conc_cc_g > 0, (sd_conc_cc_g / mean_conc_cc_g) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(desc(mean_conc_cc_g))

# 7. PLOTS: Ambient Stability, MS Recovery, and Other Polymers
p_exp2_amb_stab <- exp2_qcs_amb_reps |>
  mutate(SEDIMENT_CONDITION = factor(SEDIMENT_CONDITION, levels = c("LOW_OM", "MED_OM", "HIGH_OM"))) |>
  ggplot(aes(x = SEDIMENT_CONDITION, y = amb_conc_cc_g)) +
  geom_boxplot(fill = "#bee3f8", color = "#1a365d", width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, color = "#1a365d") +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Ambient QCS Polymer Concentration Stability (AMB Replicates)",
    x = NULL,
    y = "Ambient Concentration (cc/g)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

p_exp2_ms_rec <- exp2_qcs_ms_by_sample |>
  mutate(SEDIMENT_CONDITION = factor(SEDIMENT_CONDITION, levels = c("LOW_OM", "MED_OM", "HIGH_OM"))) |>
  ggplot(aes(x = SEDIMENT_CONDITION, y = recovery_pct)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#c53030", linewidth = 0.7) +
  geom_boxplot(fill = "#90cdf4", color = "#1a365d", width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.1, height = 0, size = 2.2, color = "#1a365d") +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Matrix Spike (MS) Recovery by Sediment Condition & Polymer",
    x = NULL,
    y = "Recovery (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

p_exp2_other_conc <- exp2_all_counts |>
  filter(!is_qcs) |>
  mutate(SEDIMENT_CONDITION = factor(SEDIMENT_CONDITION, levels = c("LOW_OM", "MED_OM", "HIGH_OM"))) |>
  ggplot(aes(x = SEDIMENT_CONDITION, y = conc_cc_g)) +
  geom_boxplot(fill = "#e2e8f0", color = "#2d3748", width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, size = 1.6, alpha = 0.75, color = "#2d3748") +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Non-QCS Polymer Concentrations Across All Samples",
    x = NULL,
    y = "Concentration (cc/g)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

print(exp2_qcs_amb_stability)
print(exp2_qcs_ms_by_sediment)
print(exp2_qcs_ms_overall)
print(exp2_other_overall)
print(p_exp2_amb_stab)
print(p_exp2_ms_rec)
print(p_exp2_other_conc)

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

# Total microplastics: Mean ± SD, individual reps, and RSD% labels
p_exp5_total <- exp5_total_summary |>
  ggplot(aes(x = sample_group, y = mean_total)) +
  geom_col(fill = "#90cdf4", color = "#1a365d", width = 0.55, alpha = 0.85) +
  geom_errorbar(
    aes(
      ymin = pmax(0, mean_total - sd_total),
      ymax = mean_total + sd_total
    ),
    width = 0.18,
    linewidth = 0.7,
    color = "#1a365d"
  ) +
  geom_point(
    data = exp5_rep_totals,
    aes(x = sample_group, y = total_microplastics),
    color = "#1a202c",
    size = 2.3,
    alpha = 0.85
  ) +
  geom_text(
    aes(
      y = mean_total + sd_total,
      label = if_else(
        !is.na(rsd_total_pct),
        sprintf("RSD: %.1f%%", rsd_total_pct),
        "RSD: NA"
      )
    ),
    vjust = -0.7,
    size = 3.3,
    fontface = "bold",
    color = "#1a365d"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = "Experiment 5 Total Microplastic Reproducibility",
    subtitle = "Bars = mean (± SD); points = individual replicates; labels = RSD%",
    x = NULL,
    y = "Total Microplastics (Count)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# Individual polymers: Mean ± SD across sample groups with replicate points
p_exp5_polymer <- exp5_polymer_summary |>
  ggplot(aes(x = sample_group, y = mean_count)) +
  geom_errorbar(
    aes(
      ymin = pmax(0, mean_count - sd_count),
      ymax = mean_count + sd_count
    ),
    width = 0.18,
    linewidth = 0.65,
    color = "#1a365d"
  ) +
  geom_point(
    data = exp5_rep_polymers,
    aes(x = sample_group, y = n),
    color = "#2b6cb0",
    size = 1.8,
    alpha = 0.65
  ) +
  geom_point(
    color = "#1a202c",
    size = 2.5
  ) +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Experiment 5 Reproducibility by Polymer Type",
    subtitle = "Dark points = replicate mean (± SD); lighter points = individual replicates",
    x = NULL,
    y = "Polymer Count"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

print(p_exp5_total)
print(p_exp5_polymer)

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
exp6_totals_long <- exp6_files |>
  imap(\(df, nm) tibble(file_name = nm, observed_total = nrow(df))) |>
  list_rbind() |>
  left_join(exp6_meta, by = "file_name") |>
  mutate(
    backcalc_100_total = observed_total * (100 / coverage_pct)
  )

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

#Visualize and Analyze
exp6_total_perf <- exp6_total_recovery |>
  group_by(coverage_pct) |>
  summarise(
    n_filters = n(),
    mean_recovery = mean(recovery_pct, na.rm = TRUE),
    sd_recovery = sd(recovery_pct, na.rm = TRUE),
    median_recovery = median(recovery_pct, na.rm = TRUE),
    iqr_recovery = IQR(recovery_pct, na.rm = TRUE),
    mae_from_100 = mean(abs(recovery_pct - 100), na.rm = TRUE),
    within_80_120_pct = mean(recovery_pct >= 80 & recovery_pct <= 120, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  arrange(coverage_pct)

# B. Overall coverage performance across INDIVIDUAL polymers
exp6_polymer_perf_overall <- exp6_polymer_recovery |>
  group_by(coverage_pct) |>
  summarise(
    n_obs = n(),
    n_with_recovery = sum(!is.na(recovery_pct)),
    n_missed_in_subarea = sum(observed_count == 0 & og_100_count > 0),
    n_new_in_subarea = sum(observed_count > 0 & og_100_count == 0),
    mean_recovery = mean(recovery_pct, na.rm = TRUE),
    sd_recovery = sd(recovery_pct, na.rm = TRUE),
    median_recovery = median(recovery_pct, na.rm = TRUE),
    iqr_recovery = IQR(recovery_pct, na.rm = TRUE),
    mae_from_100 = mean(abs(recovery_pct - 100), na.rm = TRUE),
    within_80_120_pct = mean(recovery_pct >= 80 & recovery_pct <= 120, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  arrange(coverage_pct)

# C. Coverage performance broken down BY polymer type
exp6_polymer_perf_by_type <- exp6_polymer_recovery |>
  group_by(identification, coverage_pct) |>
  summarise(
    n_filters = n(),
    mean_recovery = mean(recovery_pct, na.rm = TRUE),
    sd_recovery = sd(recovery_pct, na.rm = TRUE),
    median_recovery = median(recovery_pct, na.rm = TRUE),
    mae_from_100 = mean(abs(recovery_pct - 100), na.rm = TRUE),
    n_missed_in_subarea = sum(observed_count == 0 & og_100_count > 0),
    .groups = "drop"
  ) |>
  arrange(identification, coverage_pct)

#Stats
# Compare absolute error from 100% across coverage levels (individual polymers)
kruskal.test(abs(recovery_pct - 100) ~ factor(coverage_pct), data = exp6_polymer_recovery)

# Paired Wilcoxon signed-rank test between 50% and 75% recovery (individual polymers)
wide_50_75 <- exp6_polymer_recovery |>
  filter(coverage_pct %in% c(50, 75), !is.na(recovery_pct)) |>
  select(filter_id, identification, coverage_pct, recovery_pct) |>
  tidyr::pivot_wider(names_from = coverage_pct, values_from = recovery_pct, names_prefix = "cov_") |>
  filter(!is.na(cov_50), !is.na(cov_75))

wilcox.test(abs(wide_50_75$cov_50 - 100), abs(wide_50_75$cov_75 - 100), paired = TRUE)


# Plot 1: Total MP recovery across coverage percentages
p_total_rec <- exp6_total_recovery |>
  mutate(cov_label = factor(paste0(coverage_pct, "%"), levels = c("25%", "50%", "75%"))) |>
  ggplot(aes(x = cov_label, y = recovery_pct)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#c53030", linewidth = 0.7) +
  geom_boxplot(fill = "#90cdf4", color = "#1a365d", width = 0.5, outlier.shape = NA) +
  geom_point(aes(color = filter_id), size = 2.6, alpha = 0.9) +
  labs(
    title = "Total Microplastic Recovery by Filter Coverage",
    subtitle = "Extrapolated to 100% relative to OG 100% scan (dashed line = 100%)",
    x = "Coverage Area",
    y = "Recovery (%)",
    color = "Filter ID"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

# Plot 2: Individual polymer recovery across coverage percentages (faceted by polymer)
target_polymers <- c(
  "Polyethylene (PE)",
  "Polyethylene Terephthalate (PET)",
  "Polystyrene (PS)",
  "Polyurethane (PU)",
  "Rubber"
)

p_poly_rec <- exp6_polymer_recovery |>
  filter(
    identification %in% target_polymers,
    !is.na(recovery_pct)
  ) |>
  mutate(
    identification = factor(identification, levels = target_polymers),
    cov_label = factor(paste0(coverage_pct, "%"), levels = c("25%", "50%", "75%"))
  ) |>
  ggplot(aes(x = cov_label, y = recovery_pct)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#c53030", linewidth = 0.7) +
  geom_boxplot(fill = "#bee3f8", color = "#1a365d", width = 0.55, outlier.shape = NA) +
  geom_jitter(aes(color = filter_id), width = 0.12, height = 0, size = 2, alpha = 0.85) +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Recovery Across Coverage Levels (PE, PET, PS, PU, Rubber)",
    subtitle = "Extrapolated to 100% relative to OG 100% scan (dashed line = 100%)",
    x = "Coverage Area",
    y = "Recovery (%)",
    color = "Filter ID"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

print(p_poly_rec)

print(p_total_rec)


####Experiment 7####

exp7_dir <- "Data Analysis/Cleaned Data/Experiment 7 - Stepwise QCS loss"

# 1. Read metadata files
exp7_meta <- read_csv(file.path(exp7_dir, "exp7_metadata.csv"), show_col_types = FALSE)
qcs_meta  <- read_csv(file.path(exp7_dir, "qcs_metadata.csv"), show_col_types = FALSE)

# Standardize Polyethylene naming in qcs_meta if needed
pe_variants <- c("PE", "Polyethylene (PE)", "Polyethylene Chlorinated")
qcs_meta <- qcs_meta |>
  mutate(
    polymer = if_else(polymer %in% pe_variants, "Polyethylene (PE)", polymer)
  )

# 2. Read only sample CSVs (exclude metadata files)
sample_paths <- list.files(exp7_dir, pattern = "\\.csv$", full.names = TRUE)
sample_paths <- sample_paths[!basename(sample_paths) %in% c("exp7_metadata.csv", "qcs_metadata.csv")]

exp7_files <- sample_paths |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_csv(f, show_col_types = FALSE))

# 3. Count QCS polymers per sample and join expected spiked counts
exp7_polymer_recovery <- exp7_files |>
  imap(\(df, barcode) {
    df |>
      filter(identification %in% qcs_meta$polymer) |>
      count(identification, name = "observed_count") |>
      mutate(Barcode = barcode)
  }) |>
  list_rbind() |>
  right_join(
    exp7_meta |> filter(Barcode %in% names(exp7_files)),
    by = "Barcode"
  ) |>
  complete(
    nesting(Barcode, `QCS STD`, VOL_ALIQUOT, STEP),
    identification = qcs_meta$polymer,
    fill = list(observed_count = 0)
  ) |>
  left_join(qcs_meta, by = c("identification" = "polymer")) |>
  mutate(
    expected_count = certified_conc_cc_ml * VOL_ALIQUOT,
    recovery_pct = (observed_count / expected_count) * 100
  )

# 4. Total QCS recovery per sample (sum of spiked QCS polymers vs. total expected spike)
exp7_total_recovery <- exp7_polymer_recovery |>
  group_by(Barcode, STEP) |>
  summarise(
    observed_total = sum(observed_count),
    expected_total = sum(expected_count),
    recovery_pct = (observed_total / expected_total) * 100,
    .groups = "drop"
  )

# 5. Summary stats across replicates by STEP (Mean, SD, SE, RSD%)
exp7_step_total_summary <- exp7_total_recovery |>
  group_by(STEP) |>
  summarise(
    n_reps = n(),
    mean_recovery = mean(recovery_pct),
    sd_recovery = sd(recovery_pct),
    se_recovery = sd_recovery / sqrt(n_reps),
    rsd_pct = (sd_recovery / mean_recovery) * 100,
    .groups = "drop"
  )

exp7_step_polymer_summary <- exp7_polymer_recovery |>
  group_by(STEP, identification) |>
  summarise(
    n_reps = n(),
    mean_recovery = mean(recovery_pct),
    sd_recovery = sd(recovery_pct),
    se_recovery = sd_recovery / sqrt(n_reps),
    rsd_pct = if_else(mean_recovery > 0, (sd_recovery / mean_recovery) * 100, NA_real_),
    .groups = "drop"
  ) |>
  arrange(identification, STEP)

# 6. Stepwise recovery plots (Total QCS and by Polymer)
p_exp7_total <- exp7_total_recovery |>
  mutate(STEP = factor(paste("Step", STEP))) |>
  ggplot(aes(x = STEP, y = recovery_pct)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#c53030", linewidth = 0.7) +
  geom_boxplot(fill = "#90cdf4", color = "#1a365d", width = 0.45, outlier.shape = NA) +
  geom_jitter(width = 0.08, height = 0, size = 2.5, color = "#1a365d") +
  labs(
    title = "Total QCS Recovery Across Processing Steps",
    x = NULL,
    y = "QCS Recovery (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

p_exp7_polymer <- exp7_polymer_recovery |>
  mutate(STEP = factor(paste("Step", STEP))) |>
  ggplot(aes(x = STEP, y = recovery_pct)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#c53030", linewidth = 0.7) +
  geom_boxplot(fill = "#bee3f8", color = "#1a365d", width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, height = 0, size = 2, color = "#1a365d") +
  facet_wrap(~ identification, scales = "free_y") +
  labs(
    title = "Individual QCS Polymer Recovery Across Processing Steps",
    x = NULL,
    y = "QCS Recovery (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

print(exp7_step_total_summary)
print(exp7_step_polymer_summary)
print(p_exp7_total)
print(p_exp7_polymer)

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


