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





####Experiment 6####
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


