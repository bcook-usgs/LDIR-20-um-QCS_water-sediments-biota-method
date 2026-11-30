####Libraries####
library(tidyverse)
library(readxl)
library(purrr)
library(janitor)
library(readr)

####Experiment 1#####

#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 1 - QCS reproducibility"

exp1_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

#Filter for HQI and particle ID
exp1_filtered <- exp1_rawdatafiles |>
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })


####Experiment 2#####

#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 2 - Sediments"

exp2_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Clean up data by combining split filters

parent_ids <- sub("_[0-9]+$", "", names(exp2_rawdatafiles))

exp2_combined <- exp2_rawdatafiles |>
  split(parent_ids) |>
  map(bind_rows)

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

#Filter for HQI and particle ID
exp2_filtered <- exp2_combined |>
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })




####Experiment 3#####









####Experiment 4#####








####Experiment 5#####

#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 5 - LDIR reproducibility"

exp5_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

#Filter for HQI and particle ID
exp5_filtered <- exp5_rawdatafiles |>
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })




####Experiment 6####

#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 6 - Filter area extrapolation"

exp6_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

#Filter for HQI and particle ID
exp6_filtered <- exp6_rawdatafiles |>
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })

####Experiment 7####
#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 7 - Stepwise QCS loss"

exp7_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

#Filter for HQI and particle ID
exp7_filtered <- exp7_rawdatafiles |>
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })

####Experiment 8####
#Read Data
folder_path <- "Data Analysis/Raw Data/Experiment 8 - Method detection limit"

exp8_rawdatafiles <- list.files(
  path = folder_path,
  pattern = "^[^~$].*\\.(xlsx|xls)$",
  full.names = TRUE,
  ignore.case = TRUE
) |>
  set_names(\(x) tools::file_path_sans_ext(basename(x))) |>
  map(\(f) read_excel(f, sheet = 2) |> clean_names())

#Plastic IDs
PolymerIDs <- c(
  "Acrylates",
  "Acrylonitrile Butadiene",
  "Alkyd Varnish",
  "Ethylene Vinyl Acetate (EVA)",
  "PE",
  "Polyacetal",
  "Polybutadiene",
  "Polycaprolactone",
  "Polycarbonate (PC)",
  "Polyether",
  "Polyethylene (PE)",
  "Polyethylene Chlorinated",
  "Polyethylene Terephthalate (PET)",
  "Polyhydroxybutyric Acid",
  "Polyimide",
  "Polyisoprene Chlorinated",
  "Polylactic acid (PLA)",
  "Polymethylmethacrylate (PMMA)",
  "Polypropylene (PP)",
  "Polystyrene (PS)",
  "Polysulfone",
  "Polysulfones",
  "Polytetrafluorofluoroethylene (PTFE)",
  "Polyurethane (PU)",
  "Polyvinyl alcohol",
  "Polyvinylchloride (PVC)",
  "Rubber",
  "Silicone"
)

parent_ids_8 <- sub("(_[0-9]{6})_[0-9]+$", "\\1", names(exp8_rawdatafiles))

#Filter for HQI and particle ID
exp8_filtered <- exp8_rawdatafiles |>
  split(parent_ids_8) |>
  map(bind_rows) |> 
  map(\(df) {
    df |>
      filter(
        !is.na(quality),
        quality >= 0.8,
        identification %in% PolymerIDs
      )
  })


####CLEAN DATA EXPORT####

directories <- c(
  "Data Analysis/Cleaned Data/Experiment 1 - QCS reproducibility",
  "Data Analysis/Cleaned Data/Experiment 2 - Sediments",
  "Data Analysis/Cleaned Data/Experiment 3 - Biota",
  "Data Analysis/Cleaned Data/Experiment 4 - Waters",
  "Data Analysis/Cleaned Data/Experiment 5 - LDIR reproducibility",
  "Data Analysis/Cleaned Data/Experiment 6 - Filter area extrapolation",
  "Data Analysis/Cleaned Data/Experiment 7 - Stepwise QCS loss",
  "Data Analysis/Cleaned Data/Experiment 8 - Method detection limit"
)

for (idx in seq_along(directories)) {
  out_dir <- directories[[idx]]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  obj_name <- paste0("exp", idx, "_filtered")
  if (exists(obj_name, envir = .GlobalEnv)) {
    filtered_list <- get(obj_name, envir = .GlobalEnv)
    
    iwalk(filtered_list, \(df, nm) {
      write_csv(df, file.path(out_dir, paste0(nm, ".csv")))
    })
  }
}
