# Flags the arias of the three corpora whose source specifies no viola part,
# from the scoring line (`Plantilla') of the critical commentaries of the
# Didone editions, and writes viola_scoring.csv. Where a source specifies no
# viola part, the edition has the violas double the basso, as was customary at
# the time, so the viola features of those arias describe the bass line.
# The output is skipped when already present, so delete the CSV to rebuild it.
# Requires the spreadsheet of critical commentaries, whose path is set in
# comments_file below. Run from code/discussion/, as the paths are relative to
# it.

# Required libraries
library(tidyverse)
library(readxl)

## Scoring of the sources
{

# The critical commentaries, outside the repository. The tracked
# viola_scoring.csv makes galuppi.qmd independent of them.
comments_file <- "~/Desktop/Didone/Didone_CCriticos.xlsx"

# First line of the scoring of a commentary, or NA when it has none. The
# header comes in several forms: "Plantilla:", "Plantilla (D-LEu ...):",
# "Plantillaoriginal:", "lantilla:", or with no colon at all
read_scoring <- function(comments) {

  str_match(comments,
            "P?lantilla(?:original| *\\([^)]*\\))?:? *([^\r\n]*)")[, 2] |>
    str_trim()

}

# Whether a scoring names the viola, in any of the spellings of the sources
# (Viola, Viole, Violetta, Violeta, Vla., Va., V:la, Vila, V:ª), "La viola col
# basso" included; Violini and Violino do not match, nor do the abbreviated
# violins ("Viol:ni", "Viol: (2)", "Viol: pmo: sdo:", "Viol: 1."). A bare "col
# Basso" item stands for a viola staff marked col basso, so it counts as a
# viola part.
names_viola <- function(scoring) {

  items <- str_split(scoring, ",")[[1]] |>
    str_to_lower() |>
    str_remove_all("[\\[\\]]") |>
    str_trim()
  violins <- str_detect(items, "^viol: *(ni|p|\\(|[0-9])")
  any(!violins &
        (str_detect(items, paste0("^(la )?(viol(a|e|eta|etta|ette)?\\.?|",
                                  "vla\\.?|va\\.?|v:la|v:ª|vila|alto)",
                                  "( |$|:)")) |
           str_detect(items, "col b")))

}

}

## Viola flags
{

if (!file.exists("viola_scoring.csv")) {

# The arias of the three corpora, the doubtful ones included. AriaId is padded
# to the four digits of the commentary identifiers.
arias <- c("../gp.csv", "../gp_multi.csv", "../gp_ale.csv") |>
  map(\(f) read.csv(file = f, header = TRUE) |> select(AriaId, Composer)) |>
  bind_rows() |>
  distinct() |>
  mutate(AriaId = sprintf("%04d", AriaId))

comments <- read_excel(path = comments_file, col_types = "text")
names(comments) <- c("AriaId", "Comments")

flags <- arias |>
  left_join(comments, by = "AriaId") |>
  mutate(scoring = read_scoring(Comments)) |>
  rowwise() |>
  mutate(viola_in_source = if (is.na(scoring)) NA else
    names_viola(scoring)) |>
  ungroup() |>
  select(AriaId, Composer, scoring, viola_in_source)
stopifnot(!anyNA(flags$scoring))
write.csv(flags, file = "viola_scoring.csv", row.names = FALSE)

# Arias without a viola part in their source, by composer
flags |>
  group_by(Composer) |>
  summarise(arias = n(), no_viola = sum(!viola_in_source)) |>
  print()

}

}
