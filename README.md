# galuppi

Repository reproducing the analysis from the paper:

> Llorens, A., García-Portugués, E., and Torrente, Á. (2026). By Baldassare Galuppi? Inferring the authorship of three untraceable *opera seria* arias. *Submitted*.

The full analysis report, with every table, figure, and number of the paper, is `code/galuppi.html`; download it and open it in a browser.

## Data

Three corpora of eighteenth-century arias, curated at the ERC Didone project and described by their `musif` features, back the three classification problems of the paper:

| Corpus | Arias | Problem |
| --- | --- | --- |
| `code/gp.csv` | 321 | Binary, Baldassare Galuppi (157) vs. Davide Perez (161); the 3 arias of uncertain authorship carry `NA` as `Composer` |
| `code/gp_multi.csv` | 484 | *Demofoonte*, 5 candidate composers; the 2 arias of uncertain authorship carry `NA` |
| `code/gp_ale.csv` | 677 | *Alessandro nell'Indie*, 6 candidate composers; the aria of uncertain authorship carries `NA` |

Each file has an `AriaId` column, a `Composer` column, and the 3,581 `musif` features extracted from the scores with their repeats unfolded. `code/aria_names.csv` maps every `AriaId` to its title, opera, and manuscript or printed source. The documentation of the features and of the software that extracts them is available at <https://musif.didone.eu>.

The corpora are built by `code/prepare_data.R` from the raw feature extraction, which is not distributed; the sources in `code/aria_names.csv` are read from the MuseScore files of the corpus.

## Reproducing the analysis

From the repository root:

```sh
quarto render code/galuppi.qmd
```

The render takes about 30–40 minutes on 10 cores. Two settings at the top of `code/galuppi.qmd` bear on it:

- `ncores <- 10`, the cores used by `cv.glmnet`, `tune_grid`, and the h2o cluster. The folds are fixed, so the results do not depend on it. The h2o cluster is started on `127.0.0.1:54321` with up to 16 GB of memory.
- `max_models_automl <- 500`, the model budget of the h2o AutoML searches. These searches are not run-reproducible: the run behind the paper is stored in `code/automl_raw.rds`, `code/automl_multi.rds`, and `code/automl_ale.rds`, which the render reloads instead of searching again. Deleting one of these files reruns its search, which takes hours and gives a different leaderboard.

With these files in place the rest of the analysis is deterministic and the render reproduces the numbers of the paper exactly. The report ends with the `sessionInfo()` of the run.

The render writes:

| Output | Contents |
| --- | --- |
| `code/galuppi.html` | Full analysis report |
| `paper_numbers.tex` | The `\gp...` macros the manuscript inputs |
| `code/paper_numbers.csv` | The same numbers as a table |
| `imgs/` | The five figures of the paper produced by the analysis |
| `code/marker_correlates.csv`, `code/ale_marker_correlates.csv`, `code/multi_marker_correlates.csv` | Features correlating with each selected marker |
| `code/discussion/exemplar_arias.csv`, `code/discussion/ale_exemplar_arias.csv`, `code/discussion/multi_exemplar_arias.csv` | Arias exemplifying each selected stylistic marker |
| `code/discussion/marginal_markers.csv`, `code/discussion/doubtful_arias_markers.csv` | Marker summaries for the corpora and for the doubtful arias |
| `code/coverage_binary.rds`, `code/coverage_multi.rds`, `code/coverage_ale.rds` | Designs, coefficients, and penalties of the three final fits, the inputs of the coverage study |

The folder `code/discussion/` gathers the evidence behind the Discussion section of the paper: the exemplar arias of each stylistic marker, the marker summaries, and three counts taken from the sources themselves (`tonic_inversions.csv`, `viola_doubling.csv`, `viola_scoring.csv`), along with the scripts that produce them. These scripts read the MuseScore and MusicXML scores and the critical commentaries of the corpus, which are not distributed; the render reads their CSV outputs.

### Coverage study

`code/coverage_study.R` is the simulation study of Appendix B, which measures the coverage of the confidence intervals at the settings of the three problems. It reads the `code/coverage_*.rds` files and writes `code/coverage.csv` and `code/coverage_slopes.csv`, which the render folds into the paper macros and Figure B1. It runs 1000 Monte Carlo replicates per problem on 10 cores:

```sh
cd code && Rscript coverage_study.R
```

Render again afterwards to update the report with its outputs.

### Requirements

R (>= 4.4; the reported run used R 4.5.2), [Quarto](https://quarto.org) (the reported run used 1.8), a Java runtime for the h2o cluster, and the R packages `tidyverse`, `tidymodels`, `agua`, `h2o`, `glmnet`, `MASS`, `ks`, `doParallel`, `foreach`, `future`, `doFuture`, `progressr`, and `withr`. `code/discussion/viola_scoring.R` additionally needs `readxl`, and `code/discussion/viola_doubling.py` needs Python with `music21`.
