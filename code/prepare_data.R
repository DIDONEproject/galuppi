
# Builds the cleaned CSVs read by galuppi.qmd:
# * gp.csv
# * aria_names.csv
# * gp_multi.csv
# * gp_ale.csv.
# Each output is skipped when already present, so delete a CSV to rebuild it.
# Requires extraction_2026_11_21_full_aria_unfolded_alldata.csv, and
# aria_names.csv also the MuseScore corpus (mscx_dir in its block).

# Required libraries
library(tidyverse)

# Raw extraction, computed on the scores with their repeats unfolded (the
# per-aria RepeatsUnfolded flag is dropped below as metadata)
raw_file <- "extraction_2026_11_21_full_aria_unfolded_alldata.csv"

# Corpus preparation helpers
{

# Candidate composers: full names, as used throughout the analysis and the
# paper, keyed by the surnames of the raw extraction
full_names <- c("Bach" = "Johann Christian Bach",
                "Caballone" = "Michele Caballone",
                "Galuppi" = "Baldassare Galuppi",
                "Hasse" = "Johann Adolph Hasse",
                "Jommelli" = "Niccolò Jommelli",
                "Latilla" = "Gaetano Latilla",
                "Mele" = "Giovanni Battista Mele",
                "Perez" = "Davide Perez",
                "Sarro" = "Domenico Natale Sarro",
                "Schiassi" = "Gaetano Maria Schiassi")

# Read the raw extraction, recoding the candidate surnames of its curated
# Composer column to full names
read_extraction <- function() {

  feat <- read.csv(file = raw_file, header = TRUE, stringsAsFactors = TRUE)
  feat <- feat |>
    filter(!is.na(AriaId))

  # Surnames to full names
  comp <- as.character(feat$Composer)
  hit <- comp %in% names(full_names)
  comp[hit] <- full_names[comp[hit]]
  feat$Composer <- factor(comp)

  # Result
  feat

}

# Drop metadata, redundant, and ID columns from the raw extraction
drop_didone_columns <- function(df) {

  df |>
    # Metadata (any_of() tolerates columns absent in other extractions)
    select(-any_of(c("Act", "ActAndScene", "Basic_passion", "BonoraA",
                     "Character", "City", "ComposerSurname", "Country",
                     "Decade", "Form", "JMDA", "PassionA", "RepeatsUnfolded",
                     "RoleType", "Scene", "Time", "Valence", "Voices", "Year",
                     "ZhangA"))) |>
    # Redundant features
    select(-contains("_win_")) |>
    select(-ends_with("_AverageDuration")) |>
    select(-ends_with("_VoiceReg")) |>
    # ID variables except AriaId
    select(-any_of(c("WindowId", "Id", "FileName",
                     "AriaLabel", "AriaName", "AriaOpera"))) |>
    # "_Degree*_Per" features, redundant with "_Degree*_Per_Relative"
    select(-matches("_Degree[^_]*_Per$"))

}

# Build a screening corpus from the raw extraction: keep the candidates and
# the doubtful arias, blank the Composer of the latter, write the cleaned CSV.
# exclude_ids drops arias that must not train their nominal composer.
build_screen_csv <- function(candidates, unk_ids, file, n_total, n_unk,
                             exclude_ids = character(0)) {

  # Regenerate by deleting the cleaned CSV, with the raw extraction present
  scr <- read_extraction()
  scr <- drop_didone_columns(scr)

  # Filter the candidate composers and the doubtful arias
  scr <- scr |>
    filter(AriaId %in% unk_ids |
             (Composer %in% candidates & !AriaId %in% exclude_ids))

  # Set to NA the doubtful arias
  scr$Composer[scr$AriaId %in% unk_ids] <- NA
  scr$Composer <- factor(scr$Composer)
  scr <- tibble(scr)

  # Sanity checks on the corpus size
  print(table(scr$Composer, useNA = "always"))
  stopifnot(nrow(scr) == n_total, sum(is.na(scr$Composer)) == n_unk)

  # Save cleaned data
  write.csv(x = scr, file = file, row.names = FALSE)

}

}

# Binary corpus: Galuppi vs. Perez plus the three dubious arias (gp.csv)
if (!file.exists("gp.csv")) {

# Read features, with the surname recode
gp <- read_extraction()
message("Raw data: ", nrow(gp), " rows x ", ncol(gp), " columns")

# Shared with the screening corpora through drop_didone_columns()
gp <- drop_didone_columns(gp)
message("After column removal: ", ncol(gp), " columns")

# Keep Galuppi, Perez, and the three dubious arias
# AriaId = 1239: Ale12M. Ale12M-Non_sarei-nd-Anonymous[2.04][1239].xml
# AriaId = 1241: Dem04M. Dem04M-Sperai_vicino-1750-Galuppi[1.04][1241].xml
# AriaId = 1242: Dem10M. Dem10M-Tu_sai-1750-Galuppi[2.01][1242].xml.
gp <- gp |>
  filter(AriaId %in% c("1239", "1241", "1242") |
           Composer %in% c("Baldassare Galuppi", "Davide Perez"))

# Set to NA the dubious arias
gp$Composer[gp$AriaId %in% c("1239", "1241", "1242")] <- NA
gp$Composer <- factor(gp$Composer)

# Data frame
gp <- tibble(gp)

# Sanity checks: 318 known arias (157 Galuppi + 161 Perez) + 3 dubious
print(table(gp$Composer, useNA = "always"))
stopifnot(nrow(gp) == 321, sum(is.na(gp$Composer)) == 3)

# Save cleaned data
write.csv(x = gp, file = "gp.csv", row.names = FALSE)

}

# Aria titles, operas, and sources (aria_names.csv)
if (!file.exists("aria_names.csv")) {

# Source of each aria, read from the "source" field of the metadata of its
# MuseScore file, whose name ends in "[<AriaId>].mscx". The MuseScore corpus
# lives outside the repository.
mscx_dir <- "~/Documents/Corpus_DIDONE/musescore"
read_source <- function(file) {

  xml <- paste(readLines(con = file, warn = FALSE, encoding = "UTF-8"),
               collapse = "\n")
  str_match(xml, "<metaTag name=\"source\">([^<]*)</metaTag>")[, 2] |>
    str_replace_all(c("&amp;" = "&", "&apos;" = "'", "&quot;" = "\"",
                      "&lt;" = "<", "&gt;" = ">")) |>
    str_squish()

}
mscx_files <- list.files(path = path.expand(mscx_dir), pattern = "\\.mscx$",
                         full.names = TRUE)
sources <- tibble(file = mscx_files,
                  AriaId = str_match(basename(mscx_files),
                                     "\\[([0-9]+[a-z]?)\\]\\.mscx$")[, 2]) |>
  filter(!is.na(AriaId)) |>
  mutate(Source = map_chr(file, read_source)) |>
  select(AriaId, Source)
stopifnot(!anyDuplicated(sources$AriaId), !anyNA(sources$Source),
          all(sources$Source != ""))

# Aria titles, operas, and sources, kept out of the modelling frames but
# joinable on AriaId to label the exemplar arias and to document the corpus.
# Regenerated from the raw extraction and the MuseScore corpus.
feat_names <- read.csv(file = raw_file, header = TRUE,
                       stringsAsFactors = FALSE,
                       colClasses = c("AriaId" = "character"))
feat_names |>
  filter(!is.na(AriaId)) |>
  distinct(AriaId, AriaName, AriaOpera) |>
  left_join(sources, by = "AriaId") |>
  write.csv(file = "aria_names.csv", row.names = FALSE)

}

# Demofoonte screening corpus (gp_multi.csv)
if (!file.exists("gp_multi.csv")) {

# Candidate composers and the two dubious Demofoonte arias; the cleaned
# corpus is built from the raw extraction by build_screen_csv(), which checks
# 482 known arias (157 + 202 + 39 + 44 + 40) + 2 dubious.
build_screen_csv(candidates = c("Baldassare Galuppi", "Johann Adolph Hasse",
                                "Johann Christian Bach", "Gaetano Latilla",
                                "Giovanni Battista Mele"),
                 unk_ids = c("1241", "1242"), file = "gp_multi.csv",
                 n_total = 484, n_unk = 2)

}

# Alessandro screening corpus (gp_ale.csv)
if (!file.exists("gp_ale.csv")) {

# Candidate composers and the anonymous aria; the two dubious Demofoonte
# arias cannot serve as Galuppi training arias, so they are excluded.
# build_screen_csv() checks 676 known arias
# (157 + 161 + 61 + 25 + 56 + 216) + 1 anonymous.
build_screen_csv(candidates = c("Baldassare Galuppi", "Davide Perez",
                                "Domenico Natale Sarro",
                                "Gaetano Maria Schiassi", "Michele Caballone",
                                "Niccolò Jommelli"),
                 unk_ids = "1239", file = "gp_ale.csv", n_total = 677,
                 n_unk = 1, exclude_ids = c("1241", "1242"))

}
