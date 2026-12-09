---
title: "A Practical Guide to Downstream Analysis with JAMS2"
output:
  html_document:
    toc: true
    toc_float: true
    toc_depth: 2
    theme: cosmo
    highlight: textmate
---

# A Practical Guide to Downstream Analysis with JAMS2

*Working interactively in an R session produced by JAMSbeta*

This guide walks through how to explore, filter, and plot your data **after** JAMSbeta has run. It assumes you have a JAMSbeta output folder containing an `.RData` workspace (and/or the saved `..._Expvec_list_of_SummarizedExperiment_objects.rds` file) and that you can open that workspace on a laptop with the `JAMS` package installed. Everything below is meant to be run in a live R session.

> **Scope.** This is about analysis *downstream* of JAMSbeta. It does not cover running JAMSalpha or JAMSbeta themselves. Where a concept from the upstream pipeline is needed to understand a downstream choice, it is summarised briefly.

---

## Table of contents

1. [Prerequisites and opening the workspace](#1-prerequisites-and-opening-the-workspace)
2. [A worked example dataset to practise on](#2-a-worked-example-dataset-to-practise-on)
3. [Getting oriented: the key objects](#3-getting-oriented-the-key-objects)
4. [Metadata: `pheno`, `ctable`, and replacing metadata safely](#4-metadata-pheno-ctable-and-replacing-metadata-safely)
5. [Analysis spaces: taxonomic and functional](#5-analysis-spaces-taxonomic-and-functional)
6. [Core concepts: LKT, CGB, and CSB](#6-core-concepts-lkt-cgb-and-csb)
7. [The shared filtering vocabulary of JAMS functions](#7-the-shared-filtering-vocabulary-of-jams-functions)
8. [Choosing taxonomic filters with `titrate_feature_counts`](#8-choosing-taxonomic-filters-with-titrate_feature_counts)
9. [Arguments common to all the plotting functions](#9-arguments-common-to-all-the-plotting-functions)
10. [Ordination plots](#10-ordination-plots)
11. [Relative abundance heatmaps](#11-relative-abundance-heatmaps)
12. [Volcano plots](#12-volcano-plots)
13. [Multivariable statistics with MaAsLin 3](#13-multivariable-statistics-with-maaslin-3)
14. [Alpha diversity](#14-alpha-diversity)
15. [Putting it together with `compare_within_subsets`](#15-putting-it-together-with-compare_within_subsets)
16. [Worked examples on the MR50 dataset](#16-worked-examples-on-the-mr50-dataset)
17. [Troubleshooting](#17-troubleshooting)
18. [Quick reference](#18-quick-reference)

---

## 1. Prerequisites and opening the workspace

### What you need

- **R** (a recent version) on a laptop is fine for all downstream analysis; the heavy lifting was done upstream by JAMSalpha/JAMSbeta on the cluster.
- The **`JAMS` package** installed, along with its dependencies. Several downstream functions rely on Bioconductor packages (notably `SummarizedExperiment` and `ComplexHeatmap`). If they are missing, JAMS provides a helper:
  ```r
  library(JAMS)
  install_biocon_deps()   # installs dada2, ComplexHeatmap, genefilter, SummarizedExperiment, ...
  ```
- **Optional: MaAsLin 3** (`BiocManager::install("maaslin3")`, R 4.4 or later), only if you want multivariable statistics with covariates or repeated measures; `JAMSinstaller` installs it with its default profiles. See [§13](#13-multivariable-statistics-with-maaslin-3).
- The **JAMSbeta output** for your project. This is either the `.RData` workspace image written into the JAMSbeta output folder, or the saved `..._Expvec_list_of_SummarizedExperiment_objects.rds` object, or both.

### Loading the package

```r
library(JAMS)
```

Loading `JAMS` also makes the tidyverse, ggplot2, SummarizedExperiment and the other plotting dependencies available, so you generally do not need to attach them yourself.

### Option A — open the JAMSbeta workspace image

If you have the `.RData` workspace that JAMSbeta saved, restoring it brings back `expvec`, `pheno`, `ctable`, `variable_list` and everything else exactly as JAMSbeta left them. The safe wrapper (which uses multiple cores via `fastSave` if available) is:

```r
# From within the JAMSbeta output folder:
IO_jams_workspace_image(workspaceimage = ".RData", operation = "load", verbose = TRUE)
```

You can also just use base R's `load(".RData")`; the wrapper is simply more informative and faster on large images.

### Option B — load only the experiment list

If all you kept is the saved experiment list, load it directly and reconstruct `pheno` from any object's `colData`:

```r
expvec <- readRDS("MyProject_Expvec_list_of_SummarizedExperiment_objects.rds")
pheno  <- as.data.frame(colData(expvec[[1]]), optional = TRUE)   # optional = TRUE keeps column names exactly as they are
```

### Sanity checks before you start

```r
names(expvec)                                   # which analysis spaces are present?
dim(expvec$ConsolidatedGenomeBin)               # features x samples
head(as.data.frame(colData(expvec$ConsolidatedGenomeBin), optional = TRUE))   # the metadata
metadata(expvec$ConsolidatedGenomeBin)$version  # which JAMS version built this?
```

Working directory matters, because every plot is written to a PDF in the current folder. Set it deliberately:

```r
setwd("~/path/to/where/I/want/my/figures")
```

---

## 2. A worked example dataset to practise on

Before touching your own data, it is well worth getting fluent on the small example dataset shipped with the package. It is a real mouse experiment with **stark, easy-to-see effects**, so it is ideal for learning what each argument does.

```r
library(JAMS)
data(expvec_MR50)

names(expvec_MR50)
# "Contig_LKT" "ConsolidatedGenomeBin" "ECNumber" "Product" "resfinder"

# Pull the metadata out of any object
pheno_MR50 <- as.data.frame(colData(expvec_MR50$ConsolidatedGenomeBin), optional = TRUE)
head(pheno_MR50)
```

### The MR50 experiment in one paragraph

Three groups of mice were followed over time under different antibiotic regimens: **G1** received no antibiotic, **G2** received vancomycin, and **G3** received vancomycin + neomycin. Faecal/caecal samples were collected at four timepoints — **Day 0** (baseline, pre-treatment), **Day 5**, **Day 15**, and **Day 56** (endpoint). Five mice per group, individually tracked, so you can look at group differences, time series within a mouse, and dose–response (0 vs 1 vs 2 antibiotics) all in one dataset.

The metadata columns you will use most:

| Column | Meaning | Good for |
|---|---|---|
| `Group` | G1 / G2 / G3 | the primary comparison |
| `Treatment` | `none` / `vancomycin` / `vancomycin+neomycin` | human-readable version of Group |
| `Timepoint` | `Day_0` / `Day_05` / `Day_15` / `Day_56` | subsetting; time series |
| `Timepoint_days` | numeric 0/5/15/56 | continuous time (correlations, ordering) |
| `Mouse_number` | individual mouse ID | pairing/connecting a subject over time |
| `Vancomycin_used`, `Neomycin_used` | Used / Not_Used | simple binary contrasts |

Because `expvec_MR50` already carries this metadata in its `colData`, you can use it immediately — no metadata replacement needed. (When you *do* need to replace metadata on your own project, see [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely).)

> **Note on the example object.** `expvec_MR50` still contains the deprecated `Contig_LKT` space so that older material keeps working. As with any project, ignore it and use `ConsolidatedGenomeBin` (see [§5](#5-analysis-spaces-taxonomic-and-functional)).

Fully worked, copy-pasteable analyses on this dataset are collected in [§16](#16-worked-examples-on-the-mr50-dataset). If you are new to JAMS, read [§3](#3-getting-oriented-the-key-objects)–[§15](#15-putting-it-together-with-compare_within_subsets) first, then run §16 to see it all in action.

---

## 3. Getting oriented: the key objects

When you load a JAMSbeta workspace, a handful of objects do almost all the work. You will spend your whole analysis manipulating these.

### `expvec`

`expvec` is a **named list of `SummarizedExperiment` objects**, one per analysis space. This is the heart of everything. Each element is a self-contained experiment: a counts matrix, a feature (row) table, the sample (column) metadata, and some extra bits tucked into the object's metadata.

```r
# What analysis spaces do I have?
names(expvec)
# e.g. "ConsolidatedGenomeBin" "Product" "ECNumber" "Pfam" "Interpro" "GO" ...

# Pull out a single experiment to work with
SEobj <- expvec[["ConsolidatedGenomeBin"]]
SEobj
```

Anatomy of one `SummarizedExperiment` (SEobj):

- **`assays(SEobj)`** — the numeric matrices, features (rows) × samples (columns). The primary one is always `BaseCounts` (sequencing depth in bases; see [§4](#4-core-concepts-lkt-cgb-and-csb)). Taxonomic objects also carry `GenomeCompleteness` and `GenomeContamination`; functional objects carry `GeneCounts` and `GeneLengths`.
- **`rowData(SEobj)`** — the feature table. For taxonomic spaces this holds the taxonomic lineage columns (Domain … Species, LKT, Gram, Taxid). For functional spaces it holds the accession and its description.
- **`colData(SEobj)`** — the sample metadata (this is your `pheno`, stored inside the object).
- **`metadata(SEobj)`** — everything else: `analysis` (the space name), `version`, `TotalBasesSequenced`, the colour table `ctable`, and, for taxon-stratified functional objects, the sparse feature-by-taxon matrices.

### `pheno`

`pheno` is the **metadata table** (a data frame): one row per sample, one column per variable, with row names equal to the sample names. It exists both as a standalone object in the workspace and as a copy inside every SEobj (`colData`). Keeping those two in sync is important — see [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely). Column names in `pheno` follow JAMS style (letters, digits and underscores, e.g. `IL_6_pg_mL`), because JAMSbeta cleans the metadata with `enforce_JAMS_style_metadata()` when it builds the objects; clean any curated replacement the same way (also §4).

### `ctable`

`ctable` is the **colour dictionary**: a table (columns `Name`, `Colour`, `Hex`) mapping metadata class names to fixed hex colours, so that (say) a given treatment arm is the same colour in every plot across your whole project. It lives in each SEobj's metadata and is consulted automatically by the plotting functions.

You build a `ctable` with `make_colour_dictionary()` and, if you wish, hand-tune it interactively with `tweak_ctable()` — both are covered in [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely). Two things worth knowing up front:

- A `ctable` holds **one colour per class name**, globally. A class such as `Pittsburgh` that appears in more than one variable (say `Cohort` and `Study`) therefore has a single colour shared across both.
- `make_colour_dictionary()` now generates a **distinct, harmonious palette within each variable** and actively **prevents two classes of the same variable from sharing a colour**, so what you get is plot-ready by default.

---

## 4. Metadata: `pheno`, `ctable`, and replacing metadata safely

### Why you often need to replace metadata

A common pattern: JAMSbeta is run with a **placeholder/dummy metadata** file (just the sample column and one variable) so the experiment objects can be built, and the **real, curated metadata** is swapped in afterwards. You may also want to add derived variables (e.g. dichotomising a continuous variable, adding a grouping column) after the fact. Either way, you must get the new metadata **into every SEobj in `expvec` without corrupting the object**.

> If you are just practising on `expvec_MR50`, its metadata is already curated and loaded, so you can skip straight to plotting — this section matters when you move to your own project.

### Step zero: clean the metadata with `enforce_JAMS_style_metadata()`

Badly named metadata columns are the single most common cause of baffling downstream errors. A space, hyphen, bracket, `%`, `/` or `+` in a column name looks harmless in a spreadsheet. But R quietly renames such columns in some places (e.g. `IL-6 (pg/mL)` becomes `IL.6..pg.mL.`) and not in others, so a variable you pass to `compareby` or `subsetby` can go missing halfway through a function. You then get errors like `undefined columns selected`, or a PERMANOVA formula that will not parse. Stray whitespace, blank cells and duplicated sample names cause similar grief.

JAMS has **one function that conforms a metadata table to JAMS style**: `enforce_JAMS_style_metadata()`. Crucially, **JAMSbeta and JAMS16 run this same function on your metadata file when they build the objects**, via `load_metadata_from_file()`. So a table you clean downstream ends up with exactly the same column names as the ones inside `expvec`. Always clean curated metadata this way before pushing it into the objects.

#### The easiest way: read the file the way JAMSbeta does

If your curated metadata is a file, let `load_metadata_from_file()` read *and* clean it. This is exactly the code path JAMSbeta uses, so the result is guaranteed to match:

```r
md    <- load_metadata_from_file(xlsxFile = "MyProject_curated_metadata.xlsx")
# or:  md <- load_metadata_from_file(phenotable_tsv = "MyProject_curated_metadata.tsv")
pheno <- md$phenotable
attr(pheno, "JAMS_column_name_changes")   # table of every column that was renamed
```

`md` also contains `phenolabels`, and `ctable` if the spreadsheet has a colour sheet.

#### Cleaning a data frame you already have in R

```r
pheno <- enforce_JAMS_style_metadata(pheno = pheno)
attr(pheno, "JAMS_column_name_changes")   # Original -> New, one row per renamed column
```

> **Watch how you read files yourself.** `read.table()`/`read.delim()` (default `check.names = TRUE`) and `openxlsx::read.xlsx()` (default `sep.names = "."`) both turn spaces into dots *before* `enforce_JAMS_style_metadata()` ever sees the names. A column read that way stays dotted (`IL.6..pg.mL.`) instead of becoming `IL_6_pg_mL`, and will not match the objects. Either use `load_metadata_from_file()` as above, or read TSVs with `read.delim(file, check.names = FALSE, colClasses = "character")`.

#### What it does

In order, `enforce_JAMS_style_metadata()`:

1. **Checks the input.** It must be a data frame; tibbles and data.tables are converted to a plain data frame.
2. **Makes column names safe:**
   - `%` becomes `pct` and `+` becomes `plus`.
   - Any other character that is not a letter, digit, `_` or `.` becomes `_`.
   - Repeated underscores are collapsed, and leading or trailing ones removed.
   - Names starting with a digit get an `X` in front, and R reserved words (`TRUE`, `NA`, `if`, …) get `_var` appended.
   - Names that end up identical get `_1`, `_2` added, with a warning.
3. **Finds the `Sample` column.** A column called `sample` or `SAMPLE` is renamed to `Sample`. If there is no such column it stops, and suggests likely candidates.
4. **Trims whitespace** from every cell.
5. **Enforces the JAMS convention:** every cell is character, and blank or `NA` cells become `N_A`.
6. **Vets the sample names:**
   - Completely empty rows are dropped quietly.
   - Rows without a sample name are dropped with a warning.
   - Duplicated sample names make it **stop**, listing them, because there is no safe way to choose between them.
   - Sample names themselves are **never changed**, since they must match the JAMS file prefixes; odd characters in them only trigger a warning.
7. **Flags the `§` character** in any cell. JAMS uses `§` internally to separate subset levels.
8. **Sets the row names to the sample names** (`rownames(pheno) == pheno$Sample`), as required for building and updating the SummarizedExperiment objects.

Some typical renames:

| Original column name | JAMS-style name |
|---|---|
| `Olink_IL_1 alpha_Serum` | `Olink_IL_1_alpha_Serum` |
| `IL-6 (pg/mL)` | `IL_6_pg_mL` |
| `Fat %` | `Fat_pct` |
| `CD4+ count` | `CD4plus_count` |
| `2nd_visit` | `X2nd_visit` |
| `sample` | `Sample` |

Every change is reported through the JAMS logger (one line per renamed column), so nothing happens silently.

Useful arguments:

- **`sample_column`** — name of the column holding the sample names. The default is `"Sample"`.
- **`class_to_ignore`** — the missing-data sentinel. The default is `"N_A"`.
- **`fix_column_names = FALSE`** — check-only mode: unsafe names are reported, with suggested fixes, but not changed.
- **`on_duplicate_samples = "drop"`** — drop every row of a duplicated sample instead of stopping. This is what JAMSbeta uses.
- **`phenolabels`** — if you still use a phenolabels table, pass it as well and its `Var_label` entries are renamed in step. The function then returns a list with `phenotable` and `phenolabels`.

#### What JAMSbeta and JAMS16 record when they clean your metadata

When JAMSbeta or JAMS16 read the metadata file, everything above is written to the project's **`<project>_JAMS.log`**:

- a summary of how many columns were renamed;
- one line per rename, e.g. `metadata column renamed: "IL-6 (pg/mL)" -> "IL_6_pg_mL"`;
- any dropped empty rows, unnamed rows and duplicated samples.

When anything was renamed, the full table of original and new names is also written to **`<project>_metadata_column_name_changes.tsv`** in the JAMSbeta output folder, and kept in the workspace as `opt$metadata_column_name_changes`. JAMSbeta always calls the sample column `Sample`, whatever it was called in the file.

Existing phenolabels files keep working. A label still matches its column whether it was written with the original name or with the dotted name produced by earlier JAMS versions.

> **"My column names changed!"** Projects built with earlier JAMS versions may have dotted names such as `IL.6..pg.mL.`, while newer runs produce `IL_6_pg_mL`. This is intentional: one set of rules for every way metadata enters JAMS. Look in the `_JAMS.log` or the `_metadata_column_name_changes.tsv` file for the exact mapping, and use the new names in `compareby`, `subsetby`, `colourby` and so on.

### The golden rule

Never assign to `colData()` piecemeal in a way that lets sample order drift. The `SummarizedExperiment` class will not let you casually swap in a reordered or differently-sized metadata table, and silently mismatching rows to columns is the worst kind of bug because nothing errors. JAMS provides a safe helper.

### `update_ExpObj_metadata()`

This function rebuilds the SEobj from scratch with the new phenotable, after checking that every sample in the new table exists in the object. Use it per analysis space.

```r
# 1. Read and clean the curated metadata the same way JAMSbeta does (see "Step zero" above)
pheno <- load_metadata_from_file(xlsxFile = "MyProject_curated_metadata.xlsx")$phenotable
#    ...or, for a data frame already in R:  pheno <- enforce_JAMS_style_metadata(pheno = pheno)

# 2. Nothing to do for row names: the cleaned pheno already has rownames == pheno$Sample,
#    which is how the objects match samples.

# 3. Rebuild a fresh colour dictionary from the curated metadata.
#    You do NOT need to pre-subset pheno by hand. Name the columns you want
#    coloured with columnsToUse (or the ones to skip with columnsToIgnore).
#    "Sample" is always protected: it is never coloured, whatever you pass.
#    Use the cleaned (JAMS-style) column names here.
ctable <- make_colour_dictionary(
    pheno         = pheno,
    columnsToUse  = c("Group", "Treatment", "Timepoint", "Response", "Sex"),
    legacy_ctable = "ctable_legacy.tsv",   # optional; see "Legacy colours" below
    object_to_return = "ctable"
)

# 4. Push the curated pheno (and ctable) into every experiment, safely
expvec_backup <- expvec          # always keep a backup
expvec <- list()
for (anal in names(expvec_backup)){
    # Subset the object's columns to the samples in pheno, in pheno's order,
    # THEN replace the metadata. Order is enforced by the [ , rownames(pheno)] step.
    expvec[[anal]] <- update_ExpObj_metadata(
        ExpObj    = expvec_backup[[anal]][ , rownames(pheno)],
        phenotable = pheno
    )
    # Re-attach the colour dictionary
    metadata(expvec[[anal]])$ctable <- ctable
}
```

Key points:

- **Clean first.** `enforce_JAMS_style_metadata()` (directly, or through `load_metadata_from_file()`) replaces the old pair of calls to `trim_whitespace_from_df()` and `replace_NAs_with_character()`. It does both, plus the column-name and sample-name checks.
- **Subset columns before replacing** (`expvec_backup[[anal]][ , rownames(pheno)]`). This guarantees the object's columns and your `pheno` rows are in the same order and the same set.
- `update_ExpObj_metadata()` **stops with an error** if `pheno` contains samples not present in the object — a feature, not a nuisance. It protects you from typos and stale sample names.
- Rebuild `ctable` **from the curated metadata**, then re-attach it in the loop, so colours are consistent across every space.
- The `N_A` token matters: it is the default `class_to_ignore` value throughout JAMS, so samples marked `N_A` in a comparison variable are automatically dropped from *that* comparison (see [§7](#7-the-shared-filtering-vocabulary-of-jams-functions)).
- **Getting `pheno` back out of an object?** Use `as.data.frame(colData(SEobj), optional = TRUE)`. Without `optional = TRUE`, `as.data.frame()` renames any column whose name is not a valid R name.

### What `make_colour_dictionary()` now does for you

The colour builder has been substantially improved. You mostly get good results with the call above, but it is worth knowing what it is doing, because the defaults are deliberate.

**Choose columns without pre-subsetting.** Use `columnsToUse` to name the columns to colour, or `columnsToIgnore` to name the ones to skip; you can pass the full `pheno`. `"Sample"` is force-protected — never coloured, and never counted — no matter what you pass to either argument. This replaces the old idiom of subsetting `pheno` down to the wanted columns.

**Per-variable, divergent palettes.** With `within_variable_palette = TRUE` (the default), each variable gets its *own* harmonious palette:

- A **two-class** variable gets a clean pair of contrasting colours (`binary_positive_colour` / `binary_negative_colour`).
- A **many-class** variable gets colours spread across a diverging ramp (`diverging_palette`, default `"Spectral"`).

It does not matter that, say, `Study` and `Cohort` end up with similar-looking palettes — they are independent variables and are never plotted on the same axis.

**A best-effort guess at binary polarity.** For two-class variables, `make_colour_dictionary()` tries to place the *affirmative/positive* class (Responder, Good, Yes, Y, CR, PR, Sensitive, …) on `binary_positive_colour` and the *negative* class (Non_Responder, Bad, No, N, PD, Resistant, Refractory, …) on `binary_negative_colour`. The defaults are:

- `binary_positive_colour = "#0004e9"` (blue) — Responder / Good / Yes
- `binary_negative_colour = "#E41A1C"` (red)  — Non_Responder / Bad / No

Class labels are normalised before matching (lower-cased, punctuation/spaces/underscores stripped), so `Non_Responder`, `Non-Responder` and `Non Responder` are treated identically. You can extend the vocabulary with `extra_positive_tokens` / `extra_negative_tokens`, or turn the guess off entirely with `guess_binary_polarity = FALSE` (which falls back to a stable alphabetical assignment).

> **Heads-up: some binary labels are valence-neutral.** `Yes`/`No` and `Y`/`N` mean "affirmative/negative", not "good/bad". For a column like `Death_event` or `Prog_event`, `Y` is the *bad* outcome, yet the guesser will still paint `Y` with the affirmative colour. This is an educated guess that is deliberately wrong-but-consistent in such cases. If it bothers you for a particular column, either drop that column from `columnsToUse`, or fix it afterwards in `tweak_ctable()` (below). Genuinely context-dependent pairs like `High`/`Low` are **not** guessed at all and fall through to alphabetical.

**Legacy colours (fixed project palette).** To keep a class the same colour across successive studies (e.g. `Responder` always `#0004e9`), pass a `legacy_ctable` — either a data frame or a path to a tsv. The file is column-name agnostic: it looks for a class column among `Name` / `Class_label` and a colour column among `Hex` / `Colour` / `Class_colour`, so your existing `ctable_legacy.tsv` works untouched. Wherever a class name matches, the legacy colour **overrides** the generated one. If a legacy file is supplied but nothing matches, you get a warning rather than silence.

> The old `colour_table` argument still works as a deprecated alias for `legacy_ctable`.

**Automatic collision avoidance.** With `avoid_collisions = TRUE` (the default), the builder guarantees that **within each variable, every class ends up with a distinct colour** in the final flat `ctable`. This fixes a subtle artefact of the flat, one-colour-per-name model: two different variables can independently land a class on the same colour (e.g. two 5-class variables both taking the `Spectral` midpoint `#FFFFBF`), and the global de-duplication could then leave two classes of one variable looking identical on a plot. The pass nudges the more "local" class (the one appearing in fewer variables) to a nearby free colour, and it **never moves a legacy-locked or ignore-class colour**. Intended cross-variable reuse — e.g. every binary-positive class sharing one blue — is preserved.

**Returning a per-variable dictionary instead.** `object_to_return = "cdict"` returns a named list with one colour table per variable (rather than a single collapsed `ctable`). Most workflows want the default `"ctable"`.

### Interactively fine-tuning colours with `tweak_ctable()`

Automatic generation gets you 95% of the way, but sometimes you want to hand-pick a shade. `tweak_ctable()` opens a small **Shiny** colour editor, lets you adjust any class with a colour wheel, live-reports any colour clashes, and returns the edited `ctable` straight back to your R session.

```r
# Edit the ctable, then keep the edited result
ctable <- tweak_ctable(ctable)

# Group the pickers by metadata variable, so you can see what plots together
ctable <- tweak_ctable(ctable, pheno = pheno)

# Group AND also save the result to disk on "Done"
ctable <- tweak_ctable(ctable, pheno = pheno, outfile = "ctable_curated.tsv")
```

After editing, re-attach the returned `ctable` to every object exactly as in step 4 above (the replacement loop), or simply:

```r
for (anal in names(expvec)) metadata(expvec[[anal]])$ctable <- ctable
```

What it does:

- **Live duplicate report.** The panel at the top flags any classes that currently share a hex. When you pass `pheno`, the check becomes **per-variable** (the clash that actually matters — two classes of one variable that would be indistinguishable on the same plot); without `pheno`, it reports global duplicates.
- **Grouping by variable (`pheno` supplied).** Each metadata variable becomes a titled box containing its classes, so you can see, at a glance, the set of colours that will appear together on a plot. Columns that are not colour classes (Sample, IDs, dates, continuous variables) are skipped automatically. Any `ctable` class not found in the metadata is collected into a trailing box so nothing is hidden.
- **Shared classes stay in sync.** Because a `ctable` stores one colour per class name, a class that appears in several variables (e.g. `Pittsburgh` in `Cohort` and `Study`) shows up in each of its boxes and is kept locked together — editing it in one box updates it everywhere. That is an honest preview of how the flat `ctable` will behave on your figures.
- **Optional file output.** Set `outfile` to also write the edited table to a tsv when you click Done.
- **Cancel is safe.** Clicking Cancel returns the original `ctable` unchanged, so it is fine to open speculatively.

> **Dependencies.** `tweak_ctable()` needs the `shiny` and `colourpicker` packages. These are **not** JAMS dependencies (the tool is used rarely), so they are not installed with JAMS. If either is missing, the function prints a short install hint and returns your `ctable` untouched — nothing breaks. Install them once with:
> ```r
> install.packages(c("shiny", "colourpicker"))
> ```

A good end-to-end recipe is therefore: **generate** with `make_colour_dictionary()` (per-variable palettes, legacy overrides, collision avoidance all on), then **hand-tune only the rare leftover** with `tweak_ctable(ctable, pheno = pheno)`, then **re-attach** the result across `expvec`.

### Adding a derived variable

If you add or edit a column, do it on `pheno` and then re-run the replacement loop above so the change propagates into `expvec`. Do not edit `colData` inside one object and expect the others to follow. If the new column introduces new classes, rebuild `ctable` (and, if you like, re-open `tweak_ctable()`) before re-attaching. Give new columns JAMS-style names (letters, digits and underscores), or simply run `enforce_JAMS_style_metadata()` again after adding them.

A common derived variable is a **dichotomised continuous variable**, e.g. a cytokine level split into High and Low. `dichotomize_variable_in_md()` does this in a JAMS-safe way:

```r
# Split at the median (the default)
pheno$IL_6_group <- dichotomize_variable_in_md(md = pheno, column_to_dichotomize = "IL_6_pg_mL")

# ...or at a fixed threshold, or with any function returning one number
pheno$IL_6_group <- dichotomize_variable_in_md(md = pheno, column_to_dichotomize = "IL_6_pg_mL", threshold = 5)
pheno$IL_6_group <- dichotomize_variable_in_md(md = pheno, column_to_dichotomize = "IL_6_pg_mL",
                                               func_for_threshold = function(x) quantile(x, 0.75))
table(pheno$IL_6_group)
```

How it handles the values:

- Values **at or above** the threshold become `"High"`, values below it `"Low"`. Ties therefore go to High, which matters for medians of variables with many repeated values.
- Numbers stored as text (the JAMS norm) are handled, and so are factors (read through their labels).
- `N_A` cells, and anything else in `class_to_ignore`, are left out of the threshold calculation and come back as `N_A`.
- Any other value that cannot be read as a number also comes back as `N_A`, with a warning naming it.
- `high_label` / `low_label` change the labels.

If you only need the split for an ordination, `plot_Ordination()` can do it on the fly instead; see [§10](#10-ordination-plots).

---

## 5. Analysis spaces: taxonomic and functional

Each element of `expvec` is one analysis "space". They fall into two families.

### Taxonomic spaces

These describe **who is there**. In JAMS2 the taxonomic space you should use is:

- **`ConsolidatedGenomeBin`** — the consolidated, quality-vetted taxonomic entities (see [§4](#4-core-concepts-lkt-cgb-and-csb)). **This is the taxonomic space to use.**

> **Deprecation notice — do not use `Contig_LKT`.**
> `expvec$Contig_LKT` is deprecated in JAMS2 and should not be used for analysis. If it is present in an older workspace, drop it:
> ```r
> expvec$Contig_LKT <- NULL
> ```
> Older objects may also contain an `MB2bin` space; it too has been phased out. Standardise on `ConsolidatedGenomeBin`.

A convenient feature of the taxonomic space is that you can **agglomerate up the ranks on the fly** with the `glomby` argument (e.g. `glomby = "Species"`, `glomby = "Genus"`), so you do not need a separate object per rank.

### Functional spaces

These describe **what the community can do**. Which ones exist depends on what annotation was available, but common spaces include:

- `Product` — gene product annotation (free-text descriptions)
- `ECNumber` — Enzyme Commission numbers
- `Pfam`, `Interpro`, `NCBIfam`, `CDD`, `PRINTS` — protein family / domain databases
- `GO` — Gene Ontology terms
- BLAST-based special spaces such as `resfinder` (antimicrobial resistance) and `vfdb` (virulence factors)

For functional spaces, the counts represent sequencing depth attributed to each functional feature, and (if the object was built with taxon stratification) you can ask *which taxa carry a given function* — see [§11](#11-relative-abundance-heatmaps) and the stratification note in [§10](#10-ordination-plots).

---

## 6. Core concepts: LKT, CGB, and CSB

These three acronyms recur everywhere in taxonomic analysis. Understanding them is the single biggest step toward using JAMS well.

### Abundance is sequencing depth, not read counts

Before the acronyms: throughout JAMS, **abundance means DNA sequencing depth** (the per-base coverage of assembled contigs, stored as `NumBases`), typically expressed as **PPM** (parts per million of the sample's total). It is *not* a raw read count. This is why relative abundances are directly comparable across samples with different sequencing effort.

### LKT — Last Known Taxon

An **LKT** is the *most resolved taxonomic label* that can confidently be attributed to something. It may sit at any rank — a well-resolved entity might be labelled at species or infraspecies level, while a poorly-resolved one might only reach family or phylum. LKT is the "leaf" label of a taxonomic feature. Tags follow the convention `d__` (domain), `p__` (phylum), `c__` (class), `o__` (order), `f__` (family), `g__` (genus), `s__` (species), `is1__` (infraspecies), and the terminal `LKT__`.

### CGB — Consolidated Genome Bin

A **CGB** is a per-sample taxonomic entity produced by JAMSalpha's consolidation step. In brief: high-quality metagenome-assembled genomes (MAGs) are kept as-is, lower-quality bins are enhanced where possible, and leftover contigs are grouped by taxonomy. The result is that as much sequencing depth as possible is attributed to defined taxonomic entities. Each row of the `ConsolidatedGenomeBin` object is (after cross-sample assembly) one such consolidated taxonomic feature. CGBs come with genome **completeness** and **contamination** estimates, which is what makes the `GenomeCompletenessCutoff` filter meaningful.

### CSB — Consolidated/Contextualized Species Bin

When JAMSbeta builds the taxonomic experiment, high-quality CGBs that share the same species are compared by their **functional gene content** and clustered. Each resulting functionally-coherent cluster is relabelled as a **CSB** (its feature name begins with `CSB_` / `CSB__` and carries an `FC` functional-cluster suffix). A CSB is, roughly, a strain-level grouping: it distinguishes genomically/functionally distinct populations of the same species.

The practical upshot:

- A **CSB is a feature that came from an actual MetaBAT2 bin** (a genuinely binned genome), as opposed to a feature assembled only from leftover, taxonomy-labelled contigs.
- This is exactly what the `only_allow_CSBs` argument keys on (see [§7](#7-the-shared-filtering-vocabulary-of-jams-functions)): setting it `TRUE` restricts a `ConsolidatedGenomeBin` analysis to *bin-derived* features and discards the taxonomy-only remainder.

### When to restrict to CSBs

- Use **`only_allow_CSBs = FALSE`** (the default, all taxa) when you want the most complete picture of the community, including sequence that was classified but not binned.
- Use **`only_allow_CSBs = TRUE`** when you want higher-confidence, genuinely-binned genomes only — e.g. when strain-level resolution or genome quality matters more than completeness of the census.

Running an analysis both ways and comparing is often informative.

---

## 7. The shared filtering vocabulary of JAMS functions

Almost every JAMS plotting function accepts the same filtering arguments, and they mean the same thing everywhere. Learn them once.

### `featcutoff` — abundance/prevalence filter

A **numeric vector of length 2**: `c(minPPM, percentOfSamples)`.

> Keep a feature only if it reaches at least `minPPM` parts-per-million **in at least** `percentOfSamples` % of the samples.

```r
featcutoff = c(250, 10)   # >= 250 PPM (0.025%) in >= 10% of samples
featcutoff = c(0, 0)      # no abundance filtering (the default)
```

This is a **prevalence-aware** abundance filter: it removes features that are either universally rare or present in only a handful of samples. The percentage is evaluated *within the sample set being plotted* (so within a subset, if you are subsetting).

### `GenomeCompletenessCutoff` — genome-quality filter (taxonomic only)

Also a **length-2 numeric vector**: `c(minCompletenessPercent, percentOfSamples)`.

> Keep a taxonomic feature only if its estimated genome completeness is at least `minCompletenessPercent` % **in at least** `percentOfSamples` % of samples.

```r
GenomeCompletenessCutoff = c(30, 10)   # >= 30% complete in >= 10% of samples
```

This only makes sense for **taxonomic** spaces (it relies on the `GenomeCompleteness` assay). If you pass it to a functional space it is ignored with a warning. It is a powerful denoiser: a taxon detected only as a sliver of a genome in every sample is usually noise.

### `applyfilters` — fitted thresholds, and the legacy presets

Rather than setting the two cutoffs by hand, pass `applyfilters`. As of v2.3.4 **every value is fitted to the data in the object you are analysing** — the hard-coded constants are gone — and the four tiers are one ladder, walked a little further each step.

| value | what it does |
|---|---|
| `"denoise"` | The gentlest fitted thresholds: the cell that removes the most noise per unit of real community lost. Gets rid of the thousands of spurious low-abundance LKT fragments and nothing else. `"auto"` is a synonym. |
| `"light"` | Denoise plus **5 further percentage points of median sequencing depth** spent on a cleaner feature set. At a native taxonomic rank this buys a genome-completeness floor, which denoise alone does not impose. **The default of every plotting function.** |
| `"moderate"` | As light, but 10 points. |
| `"stringent"` | As light, but 20 points. |
| `"presence"` | The denoise tier with prevalence forced to a **single sample**: the feature must clear a fitted abundance (and completeness) floor, but need only do so once. For engraftment work, where a complete genome seen in one subject is the result rather than noise. |
| `NULL` | No filtration at all. Explicit, supported, and logged — unfiltered metagenomic feature universes are mostly low-abundance noise. |

**The hard-coded constants are gone.** `"light"`, `"moderate"` and `"stringent"` no longer mean `c(50, 5)`, `c(250, 15)` and `c(2000, 15)`; they are fitted to each object at each rank. To reproduce an older analysis exactly, read the numbers off the subtitle of the old figure and pass `featcutoff` and `GenomeCompletenessCutoff` directly — **an explicit cutoff always wins, whatever `applyfilters` says, including when `applyfilters` is `NULL`.**

Why a depth budget? Spending 5, 10 or 20 points of the median sample's retained sequencing depth is as arbitrary a number as 250 PPM was, but it is arbitrary in a unit you can reason about, it is measured against your own data, and the fit tells you what it bought. The ladder is walked cumulatively — each tier is constrained by the tier below it — so a stringent plot can never contain a feature a light plot dropped. Tiers will not spend past `min_depth_median` unless you pass `tier_respects_depth_rail = FALSE`.

On the MR50 benchmark at the native rank: denoise keeps 426 of 8625 LKTs at 94.5% median depth; light adds an 11% completeness floor and keeps 214 at 90.1%; moderate 33% and 159 at 85.5%; stringent 56% and 128 at 80.6%. The completeness floor is the part that matters — at denoise a taxon can survive on abundance alone with 2% of a genome behind it, which on a heatmap is a barely-visible green completeness cell that a reader will still take for a detection.

For functional objects there is no genome completeness and **`"auto"`/`"light"` and the rest apply no filtration at all** unless you pass `allow_functional = TRUE`: a rare `ECNumber` or `Product` is frequently a genuinely rare gene rather than an artefact, so an abundance floor is a poor proxy for annotation error.

Any value you set explicitly **overrides** whatever the preset resolved to, for that one argument, so `applyfilters = "light", GenomeCompletenessCutoff = c(20, 5)` fits the PPM floor and pins the completeness floor by hand.

**Naming features stands the preset down.** All seven plotting functions set `applyfilters` to `NULL` when you pass `featuresToKeep` — you asked for those features by name, so a fitted threshold does not get to remove some of them.

> **A preset decides which features are real, and nothing else.** Until v2.3.2 `applyfilters` also set `minl2fc` and `minabscorrcoeff`, so changing "light" to "stringent" quietly moved the statistical goalposts as well as the detection floor. Those two are now ordinary arguments with their own defaults, and a preset never touches them.

#### Caching the fit on the object

Fitted thresholds live at `metadata(SEobj)$taxon_filtration_thresholds`, keyed first by rank and then by tier (`$Genus$moderate`). Objects made by JAMSbeta from v2.3.3 onward carry the native rank already. For **objects built before this version**, stamp them once:

```r
# All spaces, all ranks present in rowData. Start with the taxonomic workhorse.
expvec$ConsolidatedGenomeBin <- stamp_filtering_thresholds(expvec$ConsolidatedGenomeBin)

# Or the whole expvec in one go.
expvec <- stamp_filtering_thresholds(expvec)
```

You never have to: an unstamped rank is fitted on demand, which costs a fraction of a second and is announced in the log. Stamping buys reproducibility (the thresholds a figure used are recorded on the object that made it) and saves the refit on every call. Note that **merging drops the slot** — thresholds fitted on one cohort say nothing about two — so re-stamp after `merge_JAMS_SEobj`.

Thresholds are **per rank and never inherited**. `agglomerate_features` aggregates by summation, so an LKT-level PPM floor is not conservative at Genus: a genus built from two hundred spurious 3 PPM assignments arrives at 600 PPM and clears a floor of 50 that every one of its constituents failed. Genome completeness is summed too, but there the summation is conservative rather than inflationary (see above), so the completeness axis is fitted at LKT, Species and Genus. Note that completeness can exceed 100% even on a native object — `make_SummarizedExperiments` sums it across the entities consolidated into one `ConsolidatedGenomeBin` row, and `evaluate_LKTs` scores non-prokaryotic contigs by percent of expected genome size — so a value of 100 is not necessarily one complete genome.

Only the five lowest ranks are stamped and filtered (`max_ranks_to_filter = 5`), and terminal levels are never stamped twice: on a `ConsolidatedGenomeBin` object, `glomby = "LKT"` is a no-op in `agglomerate_features`, so `"LKT"` resolves to the native entry rather than a duplicate fit.

### `minl2fc` / `maxl2fc` — effect-size thresholds

Minimum (and maximum) absolute **log2 fold change** between the two groups of a binary comparison. Used to show only features whose difference is large enough to care about. Only relevant in comparative contexts where a fold change is computed, and entirely independent of `applyfilters`.

`minl2fc` defaults to **1** (a two-fold difference) wherever it is offered, and `minabscorrcoeff` defaults to **0.4**. They used to default to `NULL`, which meant a feature differing by a factor of 1.007, or correlating at rho = 0.02, could occupy a row of a heatmap. If you really want that, pass `minl2fc = NULL` explicitly. `maxl2fc` still defaults to `NULL`, since there is no sensible universal ceiling.

### `PPM_normalize_to_bases_sequenced`

Controls the denominator when converting to PPM.

- `TRUE` (the default in every plotting function, and in `filter_experiment`, since 2026-11-23): normalise to the **total** bases sequenced in the sample (including non-coding / unannotated content).
- `FALSE`: for functional objects, normalise to the bases **in that analysis** (i.e. relative to coding regions annotated in that space).

For **taxonomic** objects the two are effectively the same, because the taxonomic census already spans the whole sample. For **functional** objects the choice changes interpretation: `TRUE` gives "fraction of the whole metagenome", `FALSE` gives "fraction of the annotated coding space". Pick one and be consistent within a project.

### `only_allow_CSBs`

As explained in [§6](#6-core-concepts-lkt-cgb-and-csb): restricts a `ConsolidatedGenomeBin` object to bin-derived (CSB) features only. Ignored (with a warning) for non-taxonomic spaces.

### `class_to_ignore`

Default `"N_A"`. Any sample whose value in the **comparison variable** equals this token is dropped from that comparison. This is how you exclude "not applicable / unknown" samples on a per-variable basis without deleting them from the object.

---

## 8. Choosing taxonomic filters with `titrate_feature_counts`

How do you pick good `featcutoff` and `GenomeCompletenessCutoff` values rather than guessing? **Titrate them.** `titrate_feature_counts` sweeps a grid of PPM thresholds × genome-completeness thresholds (at a fixed prevalence) and, for each cell, reports both how many features survive **and how much sequencing depth those survivors represent.** It is fast — no correlations, no permutations, just repeated feature counting — so it runs in well under a second on a laptop.

The depth accounting is the clever part. Cutting 90% of your features might cost only 5% of your sequencing depth (you removed low-abundance noise — good) or 50% of it (you removed real community — bad), and which one it is depends entirely on each sample's evenness. The function makes that visible directly.

```r
pdf("Taxonomic_feature_titration.pdf", paper = "a4r")

# Titrate at the Species level, all taxa
tit_species <- titrate_feature_counts(
    ExpObj                = expvec$ConsolidatedGenomeBin,
    glomby                = "Species",
    only_allow_CSBs       = FALSE,
    n_ppm                 = 10,     # number of PPM thresholds to sweep
    n_comp                = 10,     # number of completeness thresholds to sweep
    prevalence_pct        = 5,      # the "% of samples" leg of the cutoff, held fixed
    PPM_normalize_to_bases_sequenced = FALSE,
    ignoreunclassified    = TRUE,
    class_to_ignore       = "N_A",
    return_plots          = TRUE,
    verbose               = TRUE
)
print(tit_species$plots)      # prints all four titration panels

# Titrate restricted to CSBs (bin-derived genomes only)
tit_csb <- titrate_feature_counts(
    ExpObj                = expvec$ConsolidatedGenomeBin,
    glomby                = NULL,
    only_allow_CSBs       = TRUE,
    n_ppm                 = 10,
    n_comp                = 10,
    prevalence_pct        = 5,
    return_plots          = TRUE,
    verbose               = TRUE
)
print(tit_csb$plots)

dev.off()
```

### What it returns

With `return_plots = TRUE` you get a list with two elements:

- **`$grid`** — a data frame with one row per (PPM, completeness) cell, carrying `n_features`, `pct_retained`, `pct_depth_median`, `pct_depth_min`, and a local `decline_rate`.
- **`$plots`** — a list of four ggplot tile-plots (so these *can* be captured and re-arranged, unlike the heatmap):
  1. **`feature_count`** — surviving feature count (and % of starting features) per cell.
  2. **`decline_rate`** — the local rate of feature loss per grid step; pale = a stable plateau, dark = a steep face. Turning points (e.g. a recurring ~10% completeness floor) show up here as a drop-off in the rate.
  3. **`depth_retained`** — the % of sequencing depth the survivors represent (median across samples, with the worst-hit sample's value in parentheses).
  4. **`count_vs_depth_divergence`** — depth% minus feature%: **blue** means you axed mostly noise (kept far more depth than features — good), near-**white** means features and depth fell together, **red** means you lost more depth than features (axed real community — bad).

### Useful arguments

- **`glomby`** — titrate at the level you will actually analyse (`"Species"`, `"Genus"`, or `NULL` for the native CGB level).
- **`only_allow_CSBs`** — titrate the CSB-restricted view separately; its curve usually looks quite different.
- **`n_ppm` / `n_comp`** — grid resolution; the PPM ladder is auto-built with roughly log spacing so the informative low-PPM region is well sampled. You can supply explicit `PPM_thresholds` / `completeness_thresholds` vectors instead.
- **`prevalence_pct`** — the fixed "% of samples" leg, held constant across the whole grid. For small cohorts consider **`prevalence_min_samples`** instead: an absolute sample count that overrides the percentage (setting it to `1` recovers "present in at least one sample", handy for spotting single-sample artefacts while still censoring via the completeness axis).

### How to choose

Look for where tightening the threshold stops buying you much: on the **decline-rate** panel, the point past which the surface goes pale; on the **divergence** panel, the most aggressive cell that is still comfortably blue (and whose depth **min** is not alarmingly low). That combination — kills noise, keeps depth, keeps the worst sample intact — is your denoising cutoff. Record your decisions so every downstream plot uses the same values:

```r
filtration_thresholds <- list(
    denoise  = list(featcutoff = c(25, 5),  GenomeCompletenessCutoff = c(10, 5)),
    moderate = list(featcutoff = c(25, 5),  GenomeCompletenessCutoff = c(20, 5))
)
```

Remember these cutoffs apply across the **whole** sample set of the object (or within each subset when you subset). Titrate on the data you will actually analyse.

### Letting JAMS make that read for you — `fit_filtering_thresholds`

The paragraph above describes a judgement you make by eye from four panels. `fit_filtering_thresholds` performs exactly that read as an algorithm, which is what `applyfilters = "auto"` calls:

```r
fit <- fit_filtering_thresholds(SEobj = expvec$ConsolidatedGenomeBin, glomby = "Species")
print(fit)   # the decision, the justification, and the grid it chose from
```

It runs the same grid and then, in three steps:

1. **Safety rail.** Keep only cells where survivors still carry at least `min_depth_median` (default **80%**) of the median sample's depth. This excludes catastrophe; it is not what picks the cell. A floor on the **worst** sample (`min_depth_min`) is available but **off by default**, because cohorts contain blanks, controls and failed libraries that hold almost no real community and legitimately lose most of their depth to any threshold at all. Letting them veto is not conservative, it is just broken: with a worst-sample floor of 85% the MR50 benchmark returned "no filtration" for 8625 LKTs from a single mouse room on a single diet, because one sample fell to 74% at the very first non-trivial cell. `min_depth_lowq` is the middle road — a floor on a low quantile of per-sample retention (reported as `pct_depth_lowq`) — so a handful of blanks cannot veto while a cohort-wide massacre still can.
2. **Selection.** Among those, maximise `divergence` (the fourth panel): depth% minus feature%, i.e. how much noise was axed per unit of real community lost.
3. **Back-off.** Among cells within `divergence_tolerance` (default 2) points of that maximum, take the **loosest** one. Given ties, prefer the gentler cut.

On MR50 this chooses 63 PPM in ≥5% of samples at the native rank: 426 LKTs out of 8625, holding 94.5% of the median sample's sequencing depth. The answer does not move for any `min_depth_median` between 70 and 90, which is the sign that the rail is a rail and the divergence criterion is doing the work.

**Only the five lowest ranks are filtered.** `max_ranks_to_filter = 5` means LKT (or the native terminal rank), Species, Genus, Family and Order; at Class and above `"auto"` applies nothing and says so. There are only tens of features up there and every one is a real clade, so any threshold prunes clades rather than noise — unrestricted, the fit kept 1 Domain out of 4 on MR50. The **genome completeness axis** is capped tighter still, at the three lowest ranks (`max_ranks_for_completeness = 3`): LKT, Species and Genus. `min_features_to_filter` (default 50) catches the same thing happening at a nominally deep rank in a sparse cohort.

**Why completeness is used above the native rank.** `agglomerate_features` sums the assay, which sounds disqualifying and is not, because summation is monotone: the sum is never below the largest child, so an aggregated cutoff is strictly *more permissive* than the same cutoff applied to the best-recovered child. A species whose CSB was 80% recovered cannot be dropped by a 30% floor at Species. The filter can fail to remove something; it cannot remove something with a real genome behind it. The converse risk — sparse fragments adding up to a figure none of them earns — scales with fan-out, which is why the cap is three ranks. At Species the children are species-coherent by construction, since `contextualize_taxonomy` builds CSBs within a single species-level NCBI taxid, so the pieces being summed are genuinely pieces of one organism. At Genus, summation is what recovers the case JAMS exists to catch: a novel species absent from the Kraken2 database and unbinned by MetaBAT2, whose contigs scatter across several pseudo-species of a real genus and only add up to a recognisable genome once agglomerated. Enabling the axis does not force its use — the fit moves along completeness only when that removes features cheaply in depth.

The unfiltered cell always qualifies, so the fit never fails; if nothing else is admissible it chooses no filtration and warns, pointing you at the depth panel. Every knob above is a formal you can move (`min_depth_min = 85` to reinstate the old worst-sample floor, `divergence_tolerance = 0` for the single best cell, `max_ranks_to_filter = 9` to filter all the way up), and `return_plots = TRUE` gives you the four panels with the chosen cell outlined.

Two deliberate omissions. It **never tunes prevalence** — that is the parameter with the most effect on power and the least visibility, so it stays where you put it — and it **never looks at your group labels**. The latter is what makes it legitimate to fit thresholds on the same data you then test: a filter built only from marginal abundance and depth is independent of the test statistic under the null (the independent-filtering argument of Bourgon, Gentleman & Huber, PNAS 2010). Do not fit inside `compareby` strata.

Use `stamp_filtering_thresholds` to record the fit on the object so every downstream plot reuses it — see [§7](#7-the-shared-filtering-vocabulary-of-jams-functions).

---

## 9. Arguments common to all the plotting functions

The main plotting functions (`plot_Ordination`, `plot_relabund_heatmap`, `plot_volcano`, `plot_alpha_diversity`) and the comparator share a large common vocabulary. Here is the core set.

### Selecting samples and features

- **`samplesToKeep`** — vector of sample names to include. `NULL` = all samples.
- **`featuresToKeep`** — vector of feature names to include. `NULL` = all features. When you also agglomerate (`glomby`), the names here must be **post-agglomeration** names (e.g. family names like `f__Enterobacteriaceae` if `glomby = "Family"`). *Names that are mostly absent from the object are treated as a likely namespace mistake: a high miss rate warns, a very high one errors, so a wrong or stale feature list is never plotted silently.*

### Grouping and comparing

- **`compareby`** — the metadata variable that defines the groups you are testing (e.g. treatment vs control). This drives p-values, fold changes, PERMANOVA, etc.
- **`subsetby`** — a metadata variable (or up to three, for tiered subsetting) that splits the data into separate plots, one per class. Analysis then runs **within** each subset. For example `subsetby = "Timepoint"` produces one plot per timepoint; `subsetby = c("Arm", "Timepoint")` produces one plot per Arm×Timepoint combination.

The difference is important: `compareby` compares groups **within** a plot; `subsetby` makes **separate** plots.

### Agglomeration

- **`glomby`** — for taxonomic objects, the rank to roll features up to (`"Genus"`, `"Species"`, …). `NULL` = no agglomeration (use features as-is). Terminal levels like `LKT` need no agglomeration.

### Cosmetic / annotation mapping

- **`colourby`** (US spelling `colorby` accepted in ordination) — metadata variable mapped to colour.
- **`shapeby`** — metadata variable mapped to point shape.
- **`cdict`** — a colour dictionary to enforce specific colours. If `NULL`, the `ctable` stored in the object is used automatically.
- **`addtit`** — extra text appended to the plot title.

### Normalisation and filtering

All the filtering arguments from [§7](#7-the-shared-filtering-vocabulary-of-jams-functions) (`applyfilters`, `featcutoff`, `GenomeCompletenessCutoff`, `only_allow_CSBs`, `PPM_normalize_to_bases_sequenced`, `class_to_ignore`) appear here too, with identical meaning.

---

## 10. Ordination plots

`plot_Ordination` answers **"are the communities different overall?"** It reduces the full sample-by-feature matrix to two dimensions and (optionally) tests group separation with PERMANOVA.

### Minimal call

```r
ord <- plot_Ordination(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    glomby    = "Species",
    algorithm = "tUMAP",
    compareby = "Group",
    colourby  = "Group",
    applyfilters = "auto"
)
# plot_Ordination returns a LIST of ggplot objects
print(ord[[1]])
```

Unlike the heatmap, **ordination returns ggplot objects in a list**, so you can capture, further edit, or arrange them.

### Most-used arguments

- **`algorithm`** — `"tUMAP"` (default), `"PCoA"`, `"PCA"`, or `"tSNE"`. tUMAP and tSNE emphasise local structure; PCoA/PCA give interpretable axes with % variance and pair naturally with a dissimilarity index.
- **`distmethod`** — dissimilarity index for PCoA/PCA/plot distances (default `"bray"` for Bray–Curtis).
- **`compareby`** — group variable for PERMANOVA and centroids.
- **`colourby` / `shapeby`** — map groups to colour and shape. Very often you set `colourby = compareby`.
- **`permanova`** (default `TRUE`) and **`permanova_permutations`** — whether to compute PERMANOVA and how many permutations.
- **`plotcentroids`** — draw a centroid per group with spokes to each sample; **`show_centroid_distances`** adds a between-centroid distance table.
- **`ellipseby`** — draw normal-data ellipses around a grouping.
- **`textby`**, **`connectby`**, **`sizeby`** — label points, connect points sharing a class (e.g. a subject across timepoints), or size by a variable.

### Highlighting a subset of samples

Two related mechanisms let you show *where* a group of samples sits relative to the whole cohort:

- **`samplesToHighlight`** — a vector of sample names to draw at full opacity while all others fade into the background. The ordination is still computed on the full set (or on `samplesToKeep`), so positions are preserved; only opacity changes. `unhighlighted_transparency_percentage` controls how faded the rest are.

```r
STH <- rownames(subset(as.data.frame(colData(expvec$ConsolidatedGenomeBin), optional = TRUE),
                       Region == "North"))
plot_Ordination(ExpObj = expvec$ConsolidatedGenomeBin, glomby = "Species",
                samplesToHighlight = STH, shapeby = "Region",
                permanova = FALSE, applyfilters = "auto")
```

- **`highlight_subset_in_context = TRUE`** (used together with `subsetby`) — for each subset class, the **entire cohort** is plotted as a faded backdrop and only that subset's samples are highlighted, while **PERMANOVA and centroids are computed on the highlighted samples only**. This keeps every subset panel in the same shared coordinate space, so panels are directly comparable, and preserves each subset's position relative to the whole. When this mode is on, an explicitly passed `samplesToHighlight` is ignored (with a warning), because the highlight channel is being used by the subset mechanism.

### Continuous `compareby`: dichotomising on the fly

PERMANOVA, centroids and group colours need **categorical** groups. If you pass a continuous variable to `compareby` (all of its values are numbers, more than two distinct ones), `plot_Ordination` will not guess what you want. By default it issues a warning explaining the options and **returns an empty list without plotting**. To compare High against Low groups instead, set `dichotomize_continuous_compareby_threshold`:

```r
ord <- plot_Ordination(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    glomby    = "Species",
    compareby = "IL_6_pg_mL",
    colourby  = "IL_6_pg_mL",
    dichotomize_continuous_compareby_threshold = "median",   # or a number, e.g. 5, or function(x) quantile(x, 0.75)
    applyfilters = "auto"
)
```

How the split works:

- **What you can pass:** a number, the name of a function (`"median"`, `"mean"`), or your own function returning one number.
- **One threshold for the whole cohort.** It is computed once, across all samples being plotted, before any `subsetby` split, so High and Low mean the same thing in every subset panel. The threshold and the number of samples in each group are printed in the plot title.
- **A new column for the split.** The High/Low labels go into a new variable called `<compareby>_dichotomized`, which is used for PERMANOVA and centroids. If `colourby`, `shapeby` or `ellipseby` were the same variable as `compareby`, they switch to the new column too; `textby`, `sizeby` and `connectby` keep the original numbers. Your objects are not modified.
- **Colours.** High and Low take their colours from `cdict` or the object's `ctable` when **both** labels are defined there. Otherwise they always get the same fixed pair: red for High, blue for Low.
- **Numerically coded groups.** If the variable really is categorical but coded with numbers (e.g. timepoints 0, 7, 14, 28), pass `dichotomize_continuous_compareby_threshold = FALSE` to treat each value as its own group.
- **Inherited `compareby`.** If you did not pass `compareby` and it was taken over from `colourby`, `shapeby` and so on, a continuous variable is plotted as before, without refusing.

For a split you want to keep and reuse across functions, add it to `pheno` with `dichotomize_variable_in_md()` instead ([§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely)).

### Loops that do not crash

When something about the call cannot work, `plot_Ordination` issues a warning naming the problem and **returns an empty list** instead of stopping. This is what you want when looping over many variables. It happens when:

- a variable named in the call (`compareby`, `subsetby`, `colourby`, `shapeby`, …) does not exist in the object;
- the `compareby` variable is entirely `N_A` for the samples being plotted;
- fewer than 3 samples remain;
- a continuous `compareby` was given without a dichotomisation threshold (see above).

Check `length(ord) == 0` to detect a skipped variable.

### A note on interpretation

Points close together have similar community composition (under the chosen dissimilarity). A significant PERMANOVA p-value means the groups differ in composition; the F-model statistic and the visual separation tell you how strongly. Remember tUMAP/tSNE distances between *clusters* are not quantitatively meaningful the way PCoA axis distances are — use PCoA/PCA when you need axes with interpretable variance.

---

## 11. Relative abundance heatmaps

`plot_relabund_heatmap` answers **"which features differ, and by how much?"** It shows features (rows) across samples (columns) as a colour-coded relative-abundance matrix, optionally with per-feature statistics.

### The single most important caveat

> **`plot_relabund_heatmap` is NOT a ggplot2 function.** It draws directly to the active graphics device (via the ComplexHeatmap package) as a side effect. **You cannot capture its plot into an object** the way you can with ordination or alpha diversity. Therefore you must wrap calls in your own `pdf(...)` / `dev.off()`, and the return value (when `returnstats = TRUE`) is a **stats list**, not a plot.

```r
pdf("Heatmaps.pdf", paper = "a4r")
plot_relabund_heatmap(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    glomby    = "Species",
    hmtype    = "comparative",
    compareby = "Group",
    applyfilters = "moderate",
    showonlypbelow = 0.05
)
dev.off()
```

### `hmtype`: exploratory vs comparative

- **`"exploratory"`** — features ranked by **variance** across all samples. Good for "what varies most?" with no group hypothesis. Cap the number shown with `ntop`.
- **`"comparative"`** — requires `compareby`. Computes per-feature statistics between groups: Mann–Whitney–Wilcoxon (2 classes) or ANOVA (3+), plus log2 fold change for binary comparisons. Good for "what differs between my groups?"

### Most-used arguments

- **`colcategories`** — which metadata variables to display as the coloured **annotation bars along the top** of the heatmap (the sample legend strips). Choose the variables that help you read the plot (e.g. group, timepoint, sex). If `NULL`, JAMS auto-includes variables with 2–10 classes. Setting this deliberately keeps the header readable.
- **`showonlypbelow`** — show only features with a p-value below this threshold (comparative heatmaps). The workhorse for keeping a comparative heatmap to a digestible size. Pair with `adj_pval_for_threshold = TRUE` to threshold on the **FDR-adjusted** p-value instead of the raw one.
- **`splitcolsby`** — split the columns into blocks by a metadata variable, so samples are grouped visually (e.g. `splitcolsby = "Group"` puts all controls together, all treated together). Often you set this to your `compareby`.
- **`scaled`** — if `TRUE`, plot per-feature **z-scores** (row-scaled) instead of absolute relative abundance. Use when you care about *pattern* across samples rather than absolute level; a low-abundance feature and a high-abundance one become visually comparable.
- **`minl2fc` / `maxl2fc`** — restrict to features with a large (or bounded) log2 fold change between the two groups.
- **`ntop`** and **`max_rows_in_heatmap`** — cap total features and features-per-heatmap page; **`maxnumheatmaps`** caps how many pages are produced.
- **`show_GenomeCompleteness`** (taxonomic) — add a companion genome-completeness heatmap so you can judge how trustworthy each taxon's abundance is.
- **`showGram`** (taxonomic) — annotate rows with Phylum and predicted Gram status.
- **`ignoreunclassified`** (default `TRUE`) — hide the fully-unclassified/unannotated feature from display (statistics still account for it, so p-values do not change).
- **`no_underscores`** — strip underscores from taxonomic names for readability.

### MaAsLin 3 instead of the default tests

Add `stats_method = "maaslin3"` to a comparative or PA heatmap to rank and annotate it with MaAsLin 3 statistics, optionally adjusted for covariates (`adjust_for`), sequencing depth and repeated measures. See [§13](#13-multivariable-statistics-with-maaslin-3).

### How to read the heatmap

- **Rows** are features (taxa or functions); **columns** are samples.
- **Cell colour** encodes relative abundance. For taxonomic objects the scale is a fixed percentage spectrum (so colours mean the same thing across heatmaps); the legend gives the breakpoints. When `scaled = TRUE`, colour instead encodes a z-score centred at zero (blue below the feature's mean, red above).
- **Row-label colour** in comparative binary heatmaps encodes direction: by default one colour marks features increased in one group, another colour the other group. The title states the directionality (e.g. "positive l2fc means increased in *X*"), which is affected by `invertbinaryorder`.
- **Right-hand annotations** show the p-value (and FDR-adjusted p-value) and the log2 fold change per feature, when applicable.
- **Top annotation bars** are your `colcategories` — the sample metadata, colour-keyed.
- If columns are split (`splitcolsby`), each block is one class of that variable.
- The title also reports the filter settings and the number of features assessed, so a heatmap is self-documenting.

If a comparative heatmap comes back empty, it usually means nothing survived the combined p-value / fold-change / abundance filters — loosen `showonlypbelow`, `minl2fc`, or the feature cutoffs.

---

## 12. Volcano plots

`plot_volcano` answers the same question as a comparative heatmap — **"which features are associated with this variable, and how strongly?"** — but shows the whole result at once: every feature is one dot, placed by effect size on the X axis and significance on the Y axis.

It has **two modes**, chosen from the nature of `compareby`:

| `compareby` | Test | X axis | Pages |
|---|---|---|---|
| categorical, 2 classes | Mann–Whitney–Wilcoxon | log2 fold change | one |
| categorical, 3+ classes | Mann–Whitney–Wilcoxon, every pair | log2 fold change | one per pair |
| continuous | Spearman (or Pearson) correlation | correlation coefficient | one |
| continuous + `dichotomize_continuous_compareby_threshold` | Mann–Whitney–Wilcoxon on High vs Low | log2 fold change | one |

Everything else — the Y axis, the thresholds, the labelling, the colouring, the refusal pages, the subtitle audit trail — is shared between them. This mirrors `plot_relabund_features`, which likewise switches to Spearman when `compareby` is continuous.

It is deliberately the *same function* as `plot_relabund_heatmap` up to the point of drawing. Object vetting, `glomby`, `samplesToKeep`/`featuresToKeep`, `subsetby`, the filtration presets, the normalisation and the statistics (`calculate_matrix_stats`, Mann–Whitney–Wilcoxon plus log2 fold change) are all identical calls on identical data. So for a given comparison, the p-values and fold changes on the volcano are the same numbers the heatmap would print in its right-hand annotations.

```r
pdf("Volcanoes.pdf", paper = "a4r")
plot_volcano(
    ExpObj       = expvec$ConsolidatedGenomeBin,
    glomby       = "Species",
    compareby    = "Group",
    applyfilters = "moderate",
    pval_threshold  = 0.05,
    l2fc_threshold  = 1
)
dev.off()
```

Like the heatmap, it draws to the active device and returns nothing unless you ask for `returnstats = TRUE`, so wrap it in your own `pdf(...)` / `dev.off()`.

### Correlation mode

Pass a numeric `compareby` and leave `dichotomize_continuous_compareby_threshold` at its default `NULL`, and every feature is correlated against it:

```r
pdf("Volcano_vs_BMI.pdf", paper = "a4r")
plot_volcano(
    ExpObj      = expvec$ConsolidatedGenomeBin,
    glomby      = "Species",
    compareby   = "BMI",             # a continuous metadata variable
    corr_method = "spearman",        # the default
    corr_threshold = 0.4,            # where the vertical lines go
    pval_threshold = 0.05,
    applyfilters   = "moderate"
)
dev.off()
```

The X axis is then the coefficient, fixed to the full `[-1, 1]` range so that every correlation volcano is directly comparable with every other, and a dot on the right means the feature becomes *more* abundant as the variable rises. Points are red for positive and blue for negative (there are no classes to look up in the `ctable`, so `use_class_colours` does not apply; `up_colour` / `down_colour` still override).

Three things specific to this mode:

- **`corr_threshold`** replaces `l2fc_threshold` and defaults to 0.4, independently of `applyfilters`. `label_corr_threshold` mirrors `label_l2fc_threshold`. A `minabscorrcoeff` passed out of habit is picked up with a warning.
- **Constant features are always dropped** before testing, whatever `drop_features_absent_in_all_samples` says, because a feature with no variance has no correlation with anything. The count is reported on the plot, since it reduces the FDR denominator.
- **Several arguments stop meaning anything** and are reported as ignored: `classes_to_compare`, `wilcox_paired_by`, `invertbinaryorder`, `fun_for_l2fc`, `l2fc_threshold` and `cap_l2fc_at`.

Spearman is the default for the same reason Mann–Whitney is the default in binary mode: it is rank based and makes no normality assumption about zero-inflated relative abundances. `corr_method = "pearson"` is available if you want it.

### What is different from the heatmap

- **`compareby` is mandatory.** There is no exploratory mode: a volcano without two groups is meaningless.
- **Nothing is discarded by effect size.** In `plot_relabund_heatmap`, `minl2fc` *removes* features. On a volcano that would destroy the shape the plot exists to show, and would quietly change the FDR denominator too. So the equivalent number, `l2fc_threshold` (default 1), only says where the vertical dashed lines go, and therefore which dots are coloured. If you pass `minl2fc` out of habit it is picked up as `l2fc_threshold`, with a warning saying so. The same applies to `showonlypbelow`, which becomes `pval_threshold`.
- **The axes are set from a quantile, not from the most extreme feature.** `rescale_axis_quantiles` defaults to `c(0, 0.99)` and governs the X axis, and the handful of features outside that limit are drawn as triangles on the edge and counted in the subtitle. The Y axis is left alone, because there the extreme points are the result rather than an artefact; use `cap_neglog10p_at` if one enormously significant feature flattens the rest. This matters more than it sounds: because a JAMS log2 fold change is a ratio of geometric means of PPM + 1, a single taxon present in one group and absent in the other reaches `|l2fc|` of 15 to 20, which is enough to flatten every other point — and both dashed threshold lines — into a smear on the zero line. Pass `rescale_axis_quantiles = NULL` for the full range, or set `cap_l2fc_at` / `cap_neglog10p_at` by hand.
- **Three or more classes give you every pair.** Where the heatmap would run an ANOVA, the volcano draws one page per pairwise contrast (A vs B, A vs C, B vs C), capped by `max_pairwise_comparisons`. Pin it to one contrast with `classes_to_compare = c("Control", "Treated")`.
- **It refuses loudly, on paper.** Every reason it declines to draw is both logged and written as a full text page into your PDF, so an unattended loop never just silently skips a comparison.

### The sanity checks, and why they matter

The commonest way to get a baffling, uniformly grey volcano is to have asked for a comparison the test cannot answer. `plot_volcano` works this out *before* computing anything and tells you in plain words:

- **Group sizes.** A two-sided Mann–Whitney–Wilcoxon U-test on n1 vs n2 samples cannot return a p-value below `2 / choose(n1 + n2, n1)`, however perfect the separation. That is 0.333 for 2 vs 2, 0.1 for 3 vs 3, and 0.029 for 4 vs 4 — so **four samples per group is the smallest comparison that can reach p < 0.05 at all**. In correlation mode the same arithmetic applies with `2 / n!`: 0.083 at n = 4 and 0.017 at n = 5, so **five samples is the floor there**, and below ten the plot carries a note that a coefficient from so few points is very unstable. (Pearson has no such floor — a perfect line through three points gives an arbitrarily small p — so only the sample-count guard and the note apply to it.) If your `pval_threshold` lies below that floor, the comparison is refused with a page showing the arithmetic and naming the group size you would need. Set `refuse_if_underpowered = FALSE` to draw it anyway and read it purely as a picture of effect sizes. The paired test (`wilcox_paired_by`) has its own, higher floor of `2 / 2^n`, and that is the one used when pairing actually succeeds.
- **Small `samplesToKeep` / `featuresToKeep`.** Both are checked up front against what is really in the object, and a vector that matches nothing, or too little to compare, produces an explanatory page rather than an error that would kill the rest of your PDF. Restricting `featuresToKeep` also shrinks the multiple-testing denominator, which changes every FDR-adjusted p-value; the plot says so on its face.
- **A continuous `compareby`.** Switches to correlation mode (above), unless you pass `dichotomize_continuous_compareby_threshold` (a number, `"median"`, or any function returning one number) to split it into High/Low — or `FALSE` to treat numerically-coded groups as categories. The threshold is computed once, before subsetting, so High and Low mean the same thing on every page.
- **Under `stats_method = "maaslin3"`** none of the p-value floors above apply, because MaAsLin 3 is a parametric model; see [§13](#13-multivariable-statistics-with-maaslin-3).
- **Too few features, or degenerate statistics.** Fewer than `min_features_for_volcano` surviving features, or a statistics routine that falls over, both produce a page naming the filters in force.

### Most-used arguments

- **`pval_threshold`** (default `0.05`) and **`l2fc_threshold`** (default `1`, independent of `applyfilters`) — the horizontal and vertical dashed lines, and therefore which dots are coloured.
- **`adj_pval_for_threshold`** — `FALSE` (default), `TRUE`, or `"auto"`. This governs **both** the Y axis and the threshold, so the dashed line always means what it says. The count of features passing the *other* p-value is still reported in the subtitle.
- **`label_features`**, **`max_features_to_label`** (default 30), **`label_pval_threshold`** / **`label_l2fc_threshold`** — which dots get named. The labels are drawn with ggrepel, sized automatically from how many there are, wrapped at `label_wrap_width` characters, and set in italics for taxonomic spaces. Set the two label thresholds tighter than the colour thresholds to colour generously but name sparingly.
- **`highlight_features`** — a vector of features that are always ringed in black and named, whether or not they are significant. Good for following a handful of taxa across many comparisons.
- **`classes_to_compare`** — pin a 3+-class variable to one contrast. Note that it does not set the direction: as everywhere in JAMS the two classes are sorted alphabetically and a positive fold change means increased in the first. Use `invertbinaryorder = TRUE` to flip it.
- **`use_class_colours`** (default `TRUE`) — colour the two sides with the colours those classes already have in the object's `ctable` (or in a `cdict` you pass), so a volcano matches every other plot in the project. Falls back to a fixed red/blue pair if either class has no colour or both share one.
- **`fun_for_l2fc`** (default `"geom_mean"`) — how samples are aggregated within a group. The geometric mean adds 1 before logging, so it never produces an infinite fold change; `"mean"`, `"median"` and `"sum"` can, and those dots are drawn as triangles at the plot edge rather than dropped.
- **`returnstats = TRUE`** — a named list, one data frame per comparison, holding every feature with its p-values, fold change, and a `Volcano_direction` column of `"Up"` / `"Down"` / `"NS"`.

### How to read it

- **X axis**: log2 fold change, with the axis label naming which class each side belongs to. **Y axis**: `-log10` of the p-value actually being thresholded.
- **Colour**: up in one class, up in the other, or grey for not significant. The legend carries the counts.
- **Triangles at the edge** are features clamped to the axis limits — an infinite fold change, or a p-value that underflowed to zero.
- **The subtitle is the audit trail**: the test and group sizes, the filters in force, the number of features assessed, the significance rule, the directionality, the up/down/not-significant counts, and any caveat that applies (underpowered, features capped, NA statistics dropped, labels truncated).

A volcano in which nothing is coloured is still drawn by default, with a note giving the closest p-value and the largest effect seen — the absence of a signal is a result. Set `plot_when_nothing_significant = FALSE` if you would rather have a text page instead.

### MaAsLin 3 instead of Mann–Whitney

Add `stats_method = "maaslin3"` to any volcano call to have MaAsLin 3 do the statistics on exactly the same features and samples. That makes covariates (`adjust_for`), sequencing depth and repeated measures (`wilcox_paired_by` as a random intercept) available. Everything about it is in [§13](#13-multivariable-statistics-with-maaslin-3).

---

## 13. Multivariable statistics with MaAsLin 3

> A standalone, more detailed companion to this section is in **`MAASLIN3_WITH_JAMS.md`** (in the JAMS2 folder). It covers which metadata benefit from MaAsLin 3, what to check in your metadata before running it, every argument per function, and the pitfalls of combining MaAsLin 3 with `subsetby` and `compare_within_subsets`.

The statistics behind the comparative plots are deliberately simple and assumption-light: Mann–Whitney–Wilcoxon between two groups, Spearman against a continuous variable, Fisher for presence/absence. What they cannot do is **adjust**. Two things come up in almost every real cohort:

- **Covariates.** Is the effect of treatment still there once you account for age, sex, batch, timepoint, or simply how deeply each sample was sequenced?
- **Repeated measures.** The same mouse or patient sampled several times is not several independent samples, and treating it as such inflates significance.

JAMS can hand any comparison to **MaAsLin 3** (Nickols, Nearing et al., Huttenhower lab; the successor of MaAsLin 2), a multivariable regression framework widely used in microbiome work. For every feature MaAsLin 3 fits **two models**:

- an **abundance** model: a linear model of log2 relative abundance, *in the samples where the feature is present*;
- a **prevalence** model: a logistic model of whether the feature is present at all.

Both can carry covariates and random effects. It can be used two ways:

- **`plot_volcano(..., stats_method = "maaslin3")`**, **`plot_relabund_heatmap(...)`** or **`plot_relabund_features(...)`** with the same argument gives the same figure as usual, with MaAsLin 3 doing the statistics.
- **`run_maaslin3()`** is the full model, for when you want the numbers rather than a figure.

### Installing it

MaAsLin 3 is an **optional** dependency, distributed through Bioconductor, and needs **R 4.4 or later**. `JAMSinstaller` installs it with the default `beta` (laptops) and `full` (clusters) profiles. By hand:

```r
BiocManager::install("maaslin3")
```

If it is missing, `plot_volcano(stats_method = "maaslin3")` writes a page saying so instead of failing, while `plot_relabund_heatmap`, `plot_relabund_features` and `run_maaslin3()` stop with the install command. Nothing else in JAMS needs it.

### What JAMS does for you

Running MaAsLin 3 by hand on JAMS data has several traps. JAMS deals with all of them, so a MaAsLin 3 result means the same thing as the rest of your analysis:

- **Filtration is JAMS's, and only JAMS's.** Features are filtered by `applyfilters` / `featcutoff` / `GenomeCompletenessCutoff` through `filter_experiment`, exactly as for every other plot. MaAsLin 3's own filters (`min_prevalence` and friends) are always switched off.
  - A feature MaAsLin 3 still declines to fit (for instance one that is constant in the samples compared) is kept, with NA statistics, and left out of the FDR correction.
  - Filtering arguments passed through `maaslin_args` are refused with a warning naming them.
- **The abundances are JAMS's.** MaAsLin 3 is given BaseCounts over the total bases sequenced, the same denominator as every PPM in JAMS, but **unrounded**, with `normalization = "NONE"` and `transform = "LOG"`.
  - The PPM assay is rounded to whole PPM, which would turn real low-abundance signal into zeros. The prevalence model would then read those zeros as absences.
- **The direction is JAMS's.** For two classes, a **positive effect means higher in the alphabetically first class**, exactly as for the Mann–Whitney log2 fold change. `invertbinaryorder = TRUE` flips it.
  - Internally the alphabetically second class is MaAsLin 3's reference. The `Maaslin_reference` column names it.
- **Adjusted p-values are JAMS's.** `padj_fdr` and the other `padj_` columns are Benjamini–Hochberg over *this comparison's* features only, with untestable features left out of the denominator.
  - MaAsLin 3's own q-value, corrected over every term and both models it fitted, covariates included, is kept as `qval_maaslin`, so you can reconcile with a standalone MaAsLin 3 run.
- **Sequencing depth is adjusted for by default.** log10 of `metadata(SEobj)$TotalBasesSequenced` is added to every model, as the MaAsLin 3 authors recommend, because deeper sequencing detects more taxa and would otherwise confound the prevalence model.
  - For JAMS16 amplicon objects that number is reads rather than bases, which serves the same purpose.
  - Switch it off with `adjust_for_sequencing_depth = FALSE`.
- **Samples with a missing covariate are dropped before fitting, and counted on the plot.** MaAsLin 3 would otherwise drop them silently, leaving the group sizes JAMS reports wrong.
- **Names survive.** Feature, sample, variable and class names are replaced by plain codes before MaAsLin 3 sees them and restored afterwards. Functional `Accession-Description` names, hyphens, spaces and brackets are all safe.
- **Fits MaAsLin 3 does not trust are handled as MaAsLin 3 handles them.** MaAsLin 3 records fitting problems in its error column, for example a mixed model that failed to converge, or too few samples per random-effect group for the logistic model. It leaves those p-values out of its own FDR correction, so they get no q-value. JAMS does the same:
  - the feature keeps its raw `pval` and every MaAsLin 3 column, so nothing is hidden;
  - its `padj_*` values are NA, and it is not counted in the multiple-testing denominator;
  - the logical column `maaslin_fit_flagged` marks it, and the reason is in `error_abundance` / `error_prevalence`;
  - it is sorted after every unflagged feature, so it cannot head a top-N heatmap or feature plot;
  - the plots never call it significant: grey on a volcano whatever its raw p-value, never selected by `showonlypbelow`, and its feature-plot subtitle prints MaAsLin 3's warning.

  This rule exists only under `stats_method = "maaslin3"`. The default tests (Mann–Whitney–Wilcoxon, ANOVA, Spearman/Pearson, Fisher) have no model fit that can fail, so nothing is ever flagged there and their adjusted p-values are computed exactly as before.

  Notes that MaAsLin 3 writes in the error column on fits it *does* keep in its correction (for example `warn_prevalence`'s note that a prevalence association may only reflect an abundance one) do not flag a feature. The log reports both counts.

  Why: a fit MaAsLin 3 itself does not trust can return absurdly small p-values. On MR50, a mixed model over 20 samples returned p = 1.7e-19. Ranked first and counted in the correction, such a p-value would lead a heatmap and pass FDR.
- **Results are reproducible.** MaAsLin 3's compositionality correction (below) draws random numbers, so without a seed its abundance p-values shift slightly from run to run.
  - JAMS sets a seed (2138) immediately before every MaAsLin 3 call and restores your own random state afterwards.
  - `maaslin_args = list(seed = 123)` changes it; `list(seed = NULL)` switches seeding off.
- **Variable types follow the JAMS rule.** A covariate is continuous if it reads as numbers, has more than two distinct values, and `phenolabels` does not say otherwise. Anything else is categorical, with the alphabetically first class as reference.

These were checked on MR50 against `maaslin3::maaslin3()` called directly on the same matrix. Coefficients and p-values agree exactly, for both models, with and without the depth covariate and with a random intercept.

### In a volcano

```r
pdf("Volcano_MaAsLin3.pdf", paper = "a4r")
plot_volcano(
    ExpObj        = expvec$ConsolidatedGenomeBin,
    glomby        = "Species",
    compareby     = "Treatment",
    stats_method  = "maaslin3",
    adjust_for    = c("Sex", "Batch"),      # fixed-effect covariates (optional)
    wilcox_paired_by = "Subject",           # becomes a random intercept per subject (optional)
    applyfilters  = "auto"
)
dev.off()
```

Everything about the figure is as described in [§12](#12-volcano-plots): thresholds, labels, colours, subsetting, pairwise pages for 3+ classes, refusal pages, `returnstats`. The differences are these:

| | Default (`stats_method = "JAMS"`) | `stats_method = "maaslin3"` |
|---|---|---|
| 2 classes | Mann–Whitney, X = log2 fold change of geometric means | abundance model, X = MaAsLin 3 coefficient (log2 fold change of abundance *where present*), same sign convention |
| continuous `compareby` | Spearman/Pearson, X = coefficient in [−1, 1] | "association mode": X = slope per unit of the variable |
| `wilcox_paired_by` | paired signed-rank test; needs exactly one sample per class per subject | random intercept per subject; **any** repeated-measures layout, also with a continuous `compareby` |
| covariates | not possible | `adjust_for`, plus sequencing depth by default |
| power floor (`refuse_if_underpowered`) | refuses comparisons that cannot reach `pval_threshold` | does not apply (no floor); a note appears when a group has fewer than 10 samples |
| `normalization = "clr"`, `assay_for_matrix = "GeneCounts"` | allowed | refused: MaAsLin 3 needs zeros to mean absent |
| `returnstats` names | `..._MWW_...`, `..._SPEA_...` | `..._MAASLIN3_...` |

The arguments that only apply under MaAsLin 3:

- **`adjust_for`** — metadata variables entered as fixed-effect covariates.
- **`adjust_for_sequencing_depth`** (default `TRUE`).
- **`maaslin_model`** — which model's p-value is plotted:
  - `"abundance"` (default);
  - `"prevalence"`: presence/absence, X axis in log-odds;
  - `"joint"`: MaAsLin 3's combined p-value, drawn against the abundance coefficient.
  - All three are always in `returnstats`.
- **`maaslin_args`** — a named list passed to `maaslin3::maaslin3()`, for example `list(median_comparison_abundance = FALSE)`, plus the JAMS-level `seed`.
- **`maaslin_output_dir`** — keep MaAsLin 3's own output files, one sub-folder per comparison, together with key files mapping its codes back to your names. By default they go to a temporary folder that is deleted.

Under the default statistics these are ignored, with a warning naming them.

In association mode (continuous `compareby`) the effect size is a slope per unit, per year, per mg/dl and so on, for which no default threshold makes sense. So features are coloured on the p-value alone unless you pass `l2fc_threshold` explicitly, for example `l2fc_threshold = 0.05` for 0.05 log2 units per day.

With three or more classes, each pairwise page is its own MaAsLin 3 model, fitted on the samples of those two classes only. Covariates and random effects are therefore estimated from that pair's samples, not from the whole cohort. For one model over all classes, use the heatmap (MaAsLin 3's group test) or `run_maaslin3()`.

### In a heatmap

`plot_relabund_heatmap` takes the same arguments (`stats_method`, `adjust_for`, `adjust_for_sequencing_depth`, `maaslin_model`, `maaslin_args`, `maaslin_output_dir`) for comparative and PA heatmaps:

```r
pdf("Heatmap_MaAsLin3.pdf", paper = "a4r")
plot_relabund_heatmap(
    ExpObj        = expvec$ConsolidatedGenomeBin,
    glomby        = "Species",
    compareby     = "Treatment",
    stats_method  = "maaslin3",
    adjust_for    = "Batch",
    showonlypbelow = 0.05,
    adj_pval_for_threshold = TRUE
)
dev.off()
```

The heatmap is ranked, filtered and annotated exactly as usual. What changes is which statistics feed it:

| `compareby` / `hmtype` | Default statistics | Under `stats_method = "maaslin3"` |
|---|---|---|
| 2 classes, comparative | Mann–Whitney, log2 fold change of geometric means | abundance model; the Log2FC column shows the MaAsLin 3 coefficient (headed "MaAsLin 3 coefficient"), same sign convention |
| 3+ classes, comparative | ANOVA | MaAsLin 3 group test: one p-value per feature, no coefficient |
| continuous, comparative | ANOVA (a linear regression on untransformed PPM) | slope per unit of the variable; `minl2fc` / `maxl2fc` are stood down unless you pass them explicitly |
| `hmtype = "PA"` | Fisher's exact test, odds ratio | prevalence model (unless `maaslin_model` says otherwise); `threshPA` is passed on as MaAsLin 3's `zero_threshold` |

If MaAsLin 3 cannot fit a subset (for example 2 vs 2 samples plus the depth covariate leaves too few degrees of freedom), that subset gets a page in the PDF saying why, and the other subsets carry on.

Several things carry over unchanged from the default path:

- `minl2fc`, `maxl2fc`, `showonlypbelow` and `adj_pval_for_threshold` work as usual, on the MaAsLin 3 coefficient and on the JAMS-adjusted p-values. The one exception: when the coefficient is not a log2 fold change of abundance (a continuous `compareby`, or `maaslin_model = "prevalence"` or `"joint"`), the *default* `minl2fc` is stood down; a value you pass explicitly is honoured.
- `wilcox_paired_by` becomes a random intercept, as in the volcano.
- `returnstats` names become `..._MAASLIN3_...`, and each table carries every MaAsLin 3 column (see below).
- `compare_within_subsets` passes it through: `heatmap_args = list(stats_method = "maaslin3")`.

An exploratory heatmap ranks by variance and has nothing to test, so `stats_method` is ignored there, with a warning.

### In feature plots

`plot_relabund_features` takes the same six arguments. The plots are drawn from the same data as always. What changes is the statistics in each panel's subtitle:

- **The test:** two classes use the abundance model, three or more the group test, and a numeric `compareby` a slope, drawn as a scatter plot as before.
- **What the subtitle shows:** the MaAsLin 3 p-value, the FDR-adjusted p-value, MaAsLin 3's own q-value, the model, and the coefficient with what a positive value means.
- **No Wilcoxon brackets.** ggpubr's pairwise brackets are always Wilcoxon, so under MaAsLin 3 they would show a different test's p-values next to the MaAsLin 3 ones. They are left off.
- **No straight-line fit on the scatter plot** for a numeric `compareby`. That line is a plain linear fit to raw PPM, zeros included, and it can slope the opposite way to the MaAsLin 3 coefficient (log2 abundance where present) printed above it.
- **`aggregatefeatures = TRUE`** tests the summed feature on its own. With a single feature there is no across-feature median, so MaAsLin 3's median comparison is switched off automatically and the log says so.
- **The default `minl2fc` is set aside** for a slope and for `maaslin_model = "prevalence"` or `"joint"`, as in the heatmap; an explicit value is honoured.
- **`wilcox_paired_by` becomes a random intercept,** as in the volcano and heatmap.
- **Flagged fits** are ordered after every unflagged feature, are never selected by `showonlypbelow`, and their subtitle says "MaAsLin 3 fit warning; excluded from the FDR correction…" with MaAsLin 3's message. A note on a fit MaAsLin 3 kept is shown as "MaAsLin 3 note: …".
- **A subset MaAsLin 3 cannot fit** is logged and skipped; the other subsets are still plotted.

```r
pdf("Features_MaAsLin3.pdf", paper = "a4r")
plot_relabund_features(
    ExpObj        = expvec$ConsolidatedGenomeBin,
    glomby        = "Species",
    compareby     = "Treatment",
    stats_method  = "maaslin3",
    adjust_for    = "Batch",
    ntop          = 10
)
dev.off()
```

### Subsets: `subsetby` and `compare_within_subsets`

With `subsetby` (and in `compare_within_subsets`), **each subset is a separate MaAsLin 3 model**, fitted only on that subset's samples. Four consequences matter in practice:

- **Repeated measures can disappear.** Subsetting by timepoint leaves one sample per mouse in each subset, so a random intercept for the mouse has nothing to model. JAMS drops it with a warning ("every sample has its own value of …"), and the comparison becomes cross-sectional. To use the repeated structure, subset by something constant within subjects (the treatment arm) and compare along time within it. Alternatively, don't subset at all: fit the whole cohort with `adjust_for = "Timepoint"` and the subject as a random intercept.
- **A covariate can become constant.** `adjust_for` the subsetting variable, or anything nested in it, is constant within each subset. JAMS leaves it out of that subset's model with a warning.
- **Small subsets.** Each subset needs enough samples for every model term (JAMS refuses fewer than 2 residual degrees of freedom), and MaAsLin 3 has no p-value floor. The MaAsLin 3 authors advise at least 10 samples per class. A subset that cannot be fitted gets a page in the PDF (heatmap, volcano) or a log line (feature plots), and the others carry on.
- **Each subset is its own FDR family and its own median comparison,** exactly as for the default tests. Feature sets differ by function: the heatmap, the volcano and `compare_within_subsets` hold one feature set fixed across subsets, whereas `plot_relabund_features` filters within each subset.

Choose between the two approaches by the question. "Is the effect different within each level of X?" calls for `subsetby = X`: separate models, no pooling. "What is the effect, accounting for X?" calls for `adjust_for = X`: one model, more power. `MAASLIN3_WITH_JAMS.md` goes through these cases in detail.

### The full model: `run_maaslin3()`

```r
res <- run_maaslin3(
    ExpObj         = expvec$ConsolidatedGenomeBin,
    glomby         = "Species",
    compareby      = "Treatment",
    adjust_for     = c("Sex", "Timepoint"),
    random_effects = "Subject",
    samplesToKeep  = mysamples,
    applyfilters   = "auto"
)
head(res$matstats)   # one row per feature, JAMS layout, sorted by p-value
head(res$results)    # MaAsLin 3's own long table: every term, both models, JAMS names restored
res$info             # model formula, samples and group sizes used, settings, MaAsLin 3 version, seed
```

`run_maaslin3()` shares its vocabulary with the plotting functions. It takes:

- `glomby`, `samplesToKeep`, `featuresToKeep`, `only_allow_CSBs`;
- `applyfilters`, `featcutoff`, `GenomeCompletenessCutoff`, `PPM_normalize_to_bases_sequenced`;
- `class_to_ignore`, `invertbinaryorder`, `dichotomize_continuous_compareby_threshold`;
- `random_effects`, a general vector of random intercepts. `wilcox_paired_by` is accepted as an alias.

A `compareby` with **three or more classes** is tested as a whole with MaAsLin 3's group test, an ANOVA-like test giving one p-value per feature and no coefficient. A continuous `compareby` is a slope unless you dichotomise it.

### Reading the statistics

In `returnstats` (from `plot_volcano`) or `res$matstats` (from `run_maaslin3`), the columns the plots use mean what they always do:

- **`pval`** comes from the model chosen with `maaslin_model`.
- **`l2fc`** is the MaAsLin 3 coefficient, sign-corrected to the JAMS convention.
- **`Class_where_increased`** names the class the feature is higher in.

MaAsLin 3's own output for the comparison variable sits alongside:

| Column(s) | Meaning |
|---|---|
| `coef_abundance`, `stderr_abundance`, `pval_abundance`, `qval_abundance_maaslin` | the abundance model, with MaAsLin 3's own sign (relative to `Maaslin_reference`) |
| `coef_prevalence`, … `pval_prevalence`, `qval_prevalence_maaslin` | the prevalence model (coefficient in log-odds) |
| `pval_joint`, `qval_joint_maaslin` | the joint abundance-or-prevalence p-value |
| `null_hypothesis_abundance` | what the abundance coefficient was tested against (see median comparison below) |
| `error_abundance`, `error_prevalence` | MaAsLin 3's fitting warnings for that feature; check any association of interest that carries one |
| `maaslin_fit_flagged` | `TRUE` when MaAsLin 3 left this feature out of its own FDR correction because of a fitting warning or error. Its `pval` is kept but its `padj_*` values are NA, and the JAMS plots never call it significant |
| `N`, `N_not_zero` | samples in the model, and how many had the feature |
| `l2fc_geommean` | the familiar JAMS geometric-mean log2 fold change, for reference |
| `qval_maaslin` | MaAsLin 3's q-value for the reported model |

### Things to know before you trust a result

- **A two-group MaAsLin 3 model with no covariates is close to a t-test on log abundance.** It will not find dramatically more than Mann–Whitney; on MR50 the two broadly agree. Its value is in what you *add*: covariates, depth, repeated measures, or the separate prevalence model.
- **There is no p-value floor.** A parametric model will return p = 10⁻⁶ from three samples per group. The MaAsLin 3 authors advise at least **10 observations per category** before trusting a significant abundance association, and the volcano carries a note when a group is smaller.
- **The median comparison.** By default (`median_comparison_abundance = TRUE`) abundance coefficients are tested against the *median* coefficient across all features, not against zero. This is MaAsLin 3's correction for compositionality: when one taxon blooms, all the others shrink in relative terms.
  - The coefficients drawn are not shifted, so a dot can sit right of the threshold line and still be non-significant. The subtitle states the median used.
  - This needs many features, most of them unchanged. Below 20 features JAMS switches it off and says so.
  - Override with `maaslin_args = list(median_comparison_abundance = TRUE)` or `FALSE`.
- **Between-subject comparisons with repeated measures.** A treatment fixed per mouse, with each mouse sampled two or three times, is a hard design for the logistic prevalence model's random intercept. MaAsLin 3 notes this in `error_prevalence` for most features.
  - JAMS deliberately does **not** set `small_random_effects = TRUE` here, because that would make the prevalence model collinear with the treatment, and it warns.
  - The MaAsLin 3 authors' advice for this design is to average or subset to one sample per subject.
  - When the comparison varies *within* subjects (before vs after), JAMS sets `small_random_effects = TRUE` automatically, which is their recommendation for that case.
- **The prevalence model's coefficient is a change in log-odds**, not a fold change. `l2fc_threshold = 1` there means one unit of log-odds.
- **A tiny p-value with an NA adjusted p-value is a flagged fit**, not a bug. Look at `maaslin_fit_flagged` and the `error_*` columns. Such features are deliberately kept out of the FDR correction and never coloured or selected as significant, as described above. If many features are flagged, the model is probably asking too much of the data. Typical causes are a random effect with only one or two samples per group, or more covariates than the samples can support. Simplify the model before reading anything into the rest.

---

## 14. Alpha diversity

`plot_alpha_diversity` answers **"is within-sample richness/evenness different between groups?"** It computes standard diversity measures per sample and compares them across groups with box plots and tests.

```r
pdf("AlphaDiversity.pdf", paper = "a4r")
adiv <- plot_alpha_diversity(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    measures  = c("Observed", "Shannon", "InvSimpson"),
    compareby = "Group",
    colourby  = "Group",
    fillby    = "Group",
    applyfilters = "auto"          # NOTE: do not leave this unfiltered — see below
)
dev.off()
```

### The critical point: never run alpha diversity unfiltered

> **Alpha diversity is extremely sensitive to noise.** An unfiltered object contains a long tail of spurious, ultra-low-abundance, sliver-of-a-genome features. Richness measures (Observed, Chao1) count those phantom features and **massively over-inflate diversity**, and even evenness-based measures are distorted. **Always apply a sensible filter** before estimating alpha diversity.

For this reason `plot_alpha_diversity` **defaults `applyfilters` to `"auto"`** rather than to no filtering — a deliberate guard rail, and since v2.3.3 one whose cutoffs are fitted to your cohort rather than taken from a constant. Do **not** pass `featcutoff = c(0,0)` / `GenomeCompletenessCutoff = c(0,0)`, or `applyfilters = NULL`, for a real diversity analysis.

### Most-used arguments

- **`measures`** — which indices to compute. Options include `"Observed"`, `"Chao1"`, `"Shannon"`, `"Simpson"`, `"InvSimpson"`, and `"GeneCount"` (number of distinct genes; functional flavour of richness).
- **`compareby`** — group variable; drives the Wilcoxon (2 groups) or the pairwise comparisons drawn on the boxes.
- **`stratify_by_domains`** (default `TRUE`, taxonomic) — produce a separate diversity panel per Domain (Bacteria, Archaea, …) as well, provided each domain has enough features. Useful when a shift is driven by one domain.
- **`colourby` / `shapeby` / `fillby`** — cosmetic mappings; commonly all set to `compareby`.
- **`pairby`** — pair samples for a **paired** Wilcoxon test (e.g. pre/post on the same subject).
- **`connectby`** — draw a line linking a subject's samples across the boxes (e.g. one line per participant across timepoints); jitter is disabled so lines meet their points.
- **`applyfilters` / `featcutoff` / `GenomeCompletenessCutoff`** — as always; keep them meaningful (see the warning above).
- **`returnstats`** — if `TRUE`, the returned list also contains the per-sample measure tables, handy for your own downstream stats or export.

### Reading it

Each box summarises the distribution of a diversity measure within a group; the printed p-value tests whether groups differ. Higher Observed/Chao1 = more distinct taxa; higher Shannon/InvSimpson = more even, diverse communities. Because the y-axis meaning depends on the filter, always state your filter in the caption (the plot title records it for you).

---

## 15. Putting it together with `compare_within_subsets`

Once the individual functions make sense, `compare_within_subsets` lets you run the **whole standard trio — ordination, heatmap, alpha diversity — for one analysis space, organised subset by subset, in a single call.** For each subset tier it emits, in order:

1. **Ordination** — *is the community different overall?*
2. **Heatmap** — *which features drive/differ?*
3. **Alpha diversity** — *is richness different?*

keeping one subset's complete story together before moving to the next.

### It does not open a device

Because the heatmap draws directly to the active device (see [§11](#11-relative-abundance-heatmaps)), `compare_within_subsets` **does not open a graphics device itself**. You must wrap it in your own `pdf(...)` / `dev.off()`. Ordination and alpha ggplots are printed on the fly so everything lands in your open PDF in subset order.

### A fixed, global feature set across all subsets

This is the single most important thing to understand about how the comparator filters.

The abundance and completeness cutoffs (`featcutoff`, `GenomeCompletenessCutoff`) are **prevalence-aware**: they keep a feature only if it clears a threshold *in at least X % of samples*. That "% of samples" leg depends on how many samples are in the set being filtered. So if each subset were filtered independently — fewer samples per subset, different composition — the set of surviving features would **drift from one subset panel to the next**, and the panels would no longer be comparable.

To prevent this, `compare_within_subsets` establishes a **single global feature set once, up front**, across all retained samples, using your filtration arguments. It then holds that set fixed for every subset and every plot type, handing it to each plotting function with the plotting functions' own filtration pinned to non-filtering values. Every panel, in every subset, therefore considers exactly the same features. (This mirrors the global-feature machinery already built into `plot_relabund_heatmap` and `plot_Ordination` when they subset internally — the comparator subsets *outside* those functions, so it reproduces the same guarantee itself.)

The global feature set is computed in the same vetted order the plotting functions use — any up-front sample/feature cull first, then CSB restriction, then agglomeration — so the feature names line up with what each plot actually sees.

### Up-front sample and feature culling

Two arguments let you remove things you never want considered, **before** the global feature set is computed or any subsetting happens:

- **`samplesToKeep`** — sample names to retain up front. Use this to drop known outliers or samples irrelevant to the question. The global feature set and all subsetting are scoped to what remains.
- **`featuresToKeep`** — feature names to retain up front. Use this to drop noise, or to focus on a shortlist of features of interest, before global filtration runs.

> **`featuresToKeep` is in the POST-agglomeration namespace — identical to the standalone plotting functions.** If you also pass `glomby`, give `featuresToKeep` the **agglomerated-level** names, i.e. the names you would see in `rownames()` *after* agglomerating to that level. For example, with `glomby = "Species"` pass species names (`s__165179_Segatella_copri`); with `glomby = "Family"` pass family names (`f__Enterobacteriaceae`). **Do not** pass the underlying LKT/CGB names that compose those groups. (This matches the `featuresToKeep` contract in [§9](#9-arguments-common-to-all-the-plotting-functions); the two are now the same, so there is nothing special to remember for the comparator.)

> **Wrong namespaces and stale lists are caught, not silently honoured.** Because `featuresToKeep` is matched *after* agglomeration, a vector given in the wrong namespace (e.g. LKT names with `glomby = "Species"`) will mostly fail to match. JAMS now judges this by how many of your requested names are actually present, scaled by how many you asked for:
> - **0 present** → stops with an error (nothing to plot; clearest sign of a bad vector).
> - **a small request** (≈10 or fewer names) → never errors on absence; it is perfectly fine to ask for 4 species and have 2 be absent — you get an informative note and a plot of the rest.
> - **a large request with a high miss rate** → a strong warning above ~20% absent (it still plots), and an **error** above ~50% absent (almost always a wrong namespace or a stale list).
>
> The thresholds are deliberate internal defaults (not user arguments): the aim is simply to guarantee that a wrong or degenerate feature set never lands *silently* in a PDF. If you are knowingly applying a large curated list to a dataset that shares few of its features, expect the error and either trim the list to this dataset or run that case through `plot_relabund_heatmap` directly.

### Anatomy of a call

```r
# Per-function argument bundles (override the comparator's shared defaults)
hm_args  <- list(showonlypbelow = 0.05, adj_pval_for_threshold = FALSE,
                 minl2fc = 1, maxnumheatmaps = 2, max_rows_in_heatmap = 80,
                 show_GenomeCompleteness = TRUE, no_underscores = TRUE,
                 colcategories = c("Group", "Timepoint"))

ord_args <- list(algorithm = "tUMAP", plotcentroids = TRUE,
                 highlight_centroids = TRUE, grid = FALSE, forceaspectratio = 1)

alp_args <- list(measures = c("Observed", "Shannon", "InvSimpson"),
                 stratify_by_domains = TRUE)

pdf("Comparisons_Species.pdf", paper = "a4r")
compare_within_subsets(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    compareby = "Group",
    subsetby  = c("Arm", "Timepoint"),     # tiered subsets: one story per Arm x Timepoint
    samplesToKeep = NULL,                   # optional up-front sample cull (e.g. drop outliers)
    featuresToKeep = NULL,                  # optional up-front feature cull (POST-glom names!)
    glomby    = "Species",
    only_allow_CSBs = FALSE,
    do_ordination = TRUE,
    ordination_highlight_subset_in_context = TRUE,
    do_heatmap = TRUE,
    do_alpha   = TRUE,
    ordination_args = ord_args,
    heatmap_args    = hm_args,
    alpha_args      = alp_args,
    featcutoff = c(25, 5),
    GenomeCompletenessCutoff = c(10, 5),
    PPM_normalize_to_bases_sequenced = TRUE,
    class_to_ignore = "N_A",
    return_stats = FALSE
)
dev.off()
```

Want to restrict to a handful of species up front? Because `featuresToKeep` is post-glom, you name the species directly — no need to look up their constituent LKTs:

```r
pdf("Comparisons_fewspecies.pdf", paper = "a4r")
compare_within_subsets(
    ExpObj    = expvec$ConsolidatedGenomeBin,
    compareby = "Group",
    subsetby  = "Timepoint",
    glomby    = "Species",
    featuresToKeep = c("s__853_Faecalibacterium_prausnitzii",
                       "s__165179_Segatella_copri",
                       "s__562_Escherichia_coli"),   # species names, matched post-glom
    featcutoff = c(25, 5), GenomeCompletenessCutoff = c(10, 5),
    PPM_normalize_to_bases_sequenced = TRUE,
    return_stats = FALSE
)
dev.off()
```

### How its arguments work

- **Shared filtration arguments** (`applyfilters`, `featcutoff`, `GenomeCompletenessCutoff`) are used **once**, up front, to derive the global feature set (see above). They are **not** re-applied inside each subset; the plotting functions receive the fixed feature set and non-filtering values instead. This is what guarantees the same features across every panel.
- **Other shared arguments** (`PPM_normalize_to_bases_sequenced`, `glomby`, `only_allow_CSBs`, `cdict`, `class_to_ignore`) are forwarded to **all three** plotting functions, so normalisation and agglomeration are consistent across the trio.
- **`samplesToKeep` / `featuresToKeep`** are applied **first**, before global filtration and subsetting, as described above (`featuresToKeep` in the post-glom namespace).
- **`ordination_args` / `heatmap_args` / `alpha_args`** are named lists that **override or extend** the shared defaults for one function only. This is how you set, say, a heatmap-specific `showonlypbelow` or an ordination-specific `algorithm` without affecting the others.
- **`do_ordination` / `do_heatmap` / `do_alpha`** switch each plot type on or off.
- **`ordination_highlight_subset_in_context`** turns on the in-context highlighting described in [§10](#10-ordination-plots): the ordination is computed on all (retained) samples and each subset is highlighted against the faded cohort, with PERMANOVA/centroids on the highlighted samples only.
- **`split_heatmap_columns_by_compareby`** (default `TRUE`) automatically sets the heatmap's `splitcolsby` to your `compareby`.
- **`return_stats`** — if `TRUE`, the function invisibly returns a collected list of the heatmap and alpha stats per subset (plots still go to the device).
- **MaAsLin 3 for the heatmaps:** pass `heatmap_args = list(stats_method = "maaslin3")`, plus any of `adjust_for`, `wilcox_paired_by`, `maaslin_model`, `maaslin_args` in the same list. Ordination and alpha diversity are not affected. Three things follow:
  - Because the comparator pins the global feature set as `featuresToKeep`, the heatmap stands down `minl2fc` / `maxl2fc` in every subset, just as it does under the default tests.
  - Each subset's heatmap is a separate MaAsLin 3 model on that subset's samples only, with the consequences described in [§13](#13-multivariable-statistics-with-maaslin-3) (repeated measures within a subset, covariates constant within a subset, small subsets).
  - A continuous `compareby` combined with subsetting is passed to the subset selector, whose normality check can error on very small or constant subsets. Dichotomise it, or use `plot_volcano`, which avoids this.

### Typical workflow

1. Clean the curated metadata with `enforce_JAMS_style_metadata()`, swap it in and rebuild `ctable` ([§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely)).
2. Drop deprecated spaces (`expvec$Contig_LKT <- NULL`) ([§5](#5-analysis-spaces-taxonomic-and-functional)).
3. Titrate to pick filters ([§8](#8-choosing-taxonomic-filters-with-titrate_feature_counts)); store them in a list.
4. Explore with individual functions to sanity-check arguments ([§10](#10-ordination-plots)–[§14](#14-alpha-diversity)).
5. Run `compare_within_subsets` to produce the full comparison PDF(s), once with `only_allow_CSBs = FALSE` and once `TRUE` if strain-level confidence matters. Optionally drop known outlier samples or noise features up front with `samplesToKeep` / `featuresToKeep` (post-glom names).
6. Save the workspace (`IO_jams_workspace_image(...)`) so the state is reproducible.

---

## 16. Worked examples on the MR50 dataset

Everything below runs on the bundled example data with no metadata setup — load it and go. Each block is self-contained (opens its own PDF), so you can run them one at a time, inspect the figure, and keep the ones you want for the tutorial. The MR50 effects are large, so these make clear teaching figures.

```r
library(JAMS)
data(expvec_MR50)

# Use the ConsolidatedGenomeBin space; ignore the deprecated Contig_LKT.
SE <- expvec_MR50$ConsolidatedGenomeBin

# Peek at the design
pheno_MR50 <- as.data.frame(colData(SE), optional = TRUE)
table(pheno_MR50$Group, pheno_MR50$Timepoint)
```

Throughout, we denoise with a titration-justified taxonomic filter. Feel free to titrate first to see where these came from:

```r
pdf("MR50_00_titration.pdf", paper = "a4r")
tit <- titrate_feature_counts(ExpObj = SE, glomby = "Species",
                              only_allow_CSBs = FALSE, prevalence_pct = 5,
                              return_plots = TRUE, verbose = TRUE)
print(tit$plots)
dev.off()

# Filter used in the examples below
fc  <- c(25, 5)     # >= 25 PPM in >= 5% of samples
gcc <- c(10, 5)     # >= 10% genome completeness in >= 5% of samples
```

### Example 1 — Ordination: do the treatment groups separate? (endpoint)

The clearest single figure: at the Day 56 endpoint, colour by treatment group and test with PERMANOVA.

```r
pdf("MR50_01_ordination_endpoint.pdf", paper = "a4r")
ord <- plot_Ordination(
    ExpObj    = SE,
    glomby    = "Species",
    samplesToKeep = rownames(subset(pheno_MR50, Timepoint == "Day_56")),
    algorithm = "PCoA",              # interpretable axes + Bray-Curtis
    distmethod = "bray",
    compareby = "Group",
    colourby  = "Group",
    shapeby   = "Group",
    ellipseby = "Group",
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    permanova = TRUE, plotcentroids = TRUE, highlight_centroids = TRUE,
    grid = FALSE
)
print(ord[[1]])
dev.off()
```

### Example 2 — Ordination as a time series: watch the community move and recover

Colour by timepoint, connect each mouse across time, and see the antibiotic groups swing away from baseline and (partially) return. One panel per group via `subsetby`.

```r
pdf("MR50_02_ordination_timeseries_by_group.pdf", paper = "a4r")
ord_ts <- plot_Ordination(
    ExpObj    = SE,
    glomby    = "Species",
    subsetby  = "Group",             # one plot per group
    algorithm = "PCoA", distmethod = "bray",
    compareby = "Timepoint",
    colourby  = "Timepoint",
    connectby = "Mouse_number",      # trace each mouse
    connection_orderby = "Timepoint_days",   # in true time order
    textby    = "Timepoint",
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    permanova = TRUE, grid = FALSE
)
for (g in ord_ts) print(g)
dev.off()
```

### Example 3 — Comparative heatmap: which species drive the vancomycin effect?

At Day 5 (peak perturbation), contrast the untreated group against the vancomycin group and show only significant, sizeable differences. Remember the heatmap draws straight to the device.

```r
pdf("MR50_03_heatmap_G1_vs_G2_day5.pdf", paper = "a4r")
plot_relabund_heatmap(
    ExpObj    = SE,
    glomby    = "Species",
    hmtype    = "comparative",
    samplesToKeep = rownames(subset(pheno_MR50,
                    Timepoint == "Day_05" & Group %in% c("G1", "G2"))),
    compareby = "Group",
    splitcolsby = "Group",               # group the columns visually
    colcategories = c("Group", "Timepoint"),
    showonlypbelow = 0.05,
    minl2fc   = 1,
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    show_GenomeCompleteness = TRUE,       # trust check per taxon
    showGram  = TRUE,                     # vancomycin hits Gram-positives
    no_underscores = TRUE
)
dev.off()
```

The `showGram = TRUE` annotation is pedagogically nice here: vancomycin targets Gram-positive organisms, and the direction of change (row-label colour + Log2FC column) should line up with Gram status.

### Example 3b — The same comparison as a volcano

Exactly the same samples, filters and statistics as Example 3, drawn as one page instead of a ranked list. Note that `minl2fc` corresponds to `l2fc_threshold` (the vertical lines) and `showonlypbelow` to `pval_threshold` (the horizontal line): nothing is removed, so you can see the features that *failed* the cut-off as well as those that passed.

```r
pdf("MR50_03b_volcano_G1_vs_G2_day5.pdf", paper = "a4r")
plot_volcano(
    ExpObj    = SE,
    glomby    = "Species",
    samplesToKeep = rownames(subset(pheno_MR50,
                    Timepoint == "Day_05" & Group %in% c("G1", "G2"))),
    compareby = "Group",
    pval_threshold = 0.05,
    l2fc_threshold = 1,
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    max_features_to_label = 25,
    no_underscores = TRUE
)
dev.off()
```

Two variations worth knowing. Drop `samplesToKeep` and add `subsetby = "Timepoint"` to get the same contrast at every timepoint, one page each, with any timepoint that has too few mice per group reported on its own explanatory page. And drop the `Group %in% c("G1","G2")` restriction to let `plot_volcano` work through every pair of groups automatically.

### Example 3c — A continuous variable: which species track with a biomarker?

No groups at all. Correlate every species against a continuous metadata column and show which associations are both strong and significant.

```r
pdf("MR50_03c_volcano_vs_continuous.pdf", paper = "a4r")
plot_volcano(
    ExpObj      = SE,
    glomby      = "Species",
    compareby   = "Final_weight_g",      # any numeric metadata column
    corr_method = "spearman",
    corr_threshold = 0.4,
    pval_threshold = 0.05,
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    max_features_to_label = 25,
    no_underscores = TRUE
)
dev.off()
```

To compare the top and bottom halves of that same variable as two groups instead, add `dichotomize_continuous_compareby_threshold = "median"` and you are back in binary mode with a log2 fold change on the X axis.

### Example 3d — G1 vs G2 again, with MaAsLin 3: adjusting for time and for the mouse

MR50 samples every mouse repeatedly, and the treatment is fixed per mouse. Pooling Day 5 and Day 15 doubles the samples, but the two samples from one mouse are not independent. MaAsLin 3 handles both problems at once: a random intercept per mouse, and Timepoint as a covariate. Sequencing depth is adjusted for by default.

```r
pdf("MR50_03d_volcano_MaAsLin3_G1_vs_G2_days5and15.pdf", paper = "a4r")
plot_volcano(
    ExpObj    = SE,
    glomby    = "Species",
    samplesToKeep = rownames(subset(pheno_MR50,
                    Timepoint %in% c("Day_05", "Day_15") & Group %in% c("G1", "G2"))),
    compareby = "Treatment",
    stats_method     = "maaslin3",
    wilcox_paired_by = "Mouse_number",      # random intercept per mouse
    adjust_for       = "Timepoint",         # fixed-effect covariate
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    max_features_to_label = 25,
    no_underscores = TRUE
)
dev.off()

# The same model as numbers, with MaAsLin 3's full output alongside
res <- run_maaslin3(ExpObj = SE, glomby = "Species", compareby = "Treatment",
                    samplesToKeep = rownames(subset(pheno_MR50,
                        Timepoint %in% c("Day_05", "Day_15") & Group %in% c("G1", "G2"))),
                    random_effects = "Mouse_number", adjust_for = "Timepoint",
                    featcutoff = fc, GenomeCompletenessCutoff = gcc)
res$info$model_formula      # "~ Treatment + Timepoint + log10(sequencing depth) + (1 | Mouse_number)"
head(res$matstats[ , c("pval", "padj_fdr", "l2fc", "Class_where_increased", "pval_prevalence")])
```

The log will warn that Treatment is constant within every mouse. Each mouse sits in one arm, so the random intercept in the prevalence model has only two samples per mouse to work with, and `error_prevalence` will say so for most features. That is expected for this design. Rely on the abundance model, or follow the MaAsLin 3 authors' advice and average to one sample per mouse.

A within-mouse comparison has no such problem. For vancomycin mice, Day 0 against Day 15, add `wilcox_paired_by = "Mouse_number"`. The default paired signed-rank test refuses (5 pairs cannot get below p = 0.0625), whereas MaAsLin 3 fits a random intercept per mouse.

### Example 4 — Exploratory heatmap across the whole experiment

No hypothesis — just show the most variable species across all samples, split by group, annotated with timepoint. Good for a "big picture" opening figure.

```r
pdf("MR50_04_heatmap_exploratory_all.pdf", paper = "a4r")
plot_relabund_heatmap(
    ExpObj    = SE,
    glomby    = "Species",
    hmtype    = "exploratory",
    splitcolsby = "Group",
    colcategories = c("Group", "Timepoint"),
    ntop      = 40,
    scaled    = TRUE,                     # z-scores: compare patterns, not levels
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    no_underscores = TRUE
)
dev.off()
```

### Example 5 — Alpha diversity: collapse and recovery over time

The signature antibiotic result: richness crashes with treatment. Compare groups within each timepoint. Note we filter (never run this unfiltered).

```r
pdf("MR50_05_alpha_by_group_within_timepoint.pdf", paper = "a4r")
adiv <- plot_alpha_diversity(
    ExpObj    = SE,
    glomby    = "Species",
    measures  = c("Observed", "Shannon", "InvSimpson"),
    subsetby  = "Timepoint",             # one set of panels per timepoint
    compareby = "Group",
    colourby  = "Group", fillby = "Group",
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    stratify_by_domains = FALSE
)
for (g in adiv) print(g)
dev.off()
```

### Example 6 — Alpha diversity as a time course within one mouse line

Treat timepoint as the x-axis and connect each mouse, within the double-antibiotic group, to see individual trajectories of recovery.

```r
pdf("MR50_06_alpha_timecourse_G3.pdf", paper = "a4r")
adiv_ts <- plot_alpha_diversity(
    ExpObj    = SE,
    glomby    = "Species",
    measures  = c("Observed", "Shannon"),
    samplesToKeep = rownames(subset(pheno_MR50, Group == "G3")),
    compareby = "Timepoint",
    connectby = "Mouse_number",          # one line per mouse
    colourby  = "Timepoint", fillby = "Timepoint",
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    stratify_by_domains = FALSE
)
for (g in adiv_ts) print(g)
dev.off()
```

### Example 7 — A functional question: antimicrobial resistance genes

Switch to a functional space. Does the resistance-gene profile differ by treatment at the endpoint? (Functional spaces take no genome-completeness filter.)

```r
pdf("MR50_07_resfinder_endpoint.pdf", paper = "a4r")
plot_relabund_heatmap(
    ExpObj    = expvec_MR50$resfinder,
    hmtype    = "comparative",
    samplesToKeep = rownames(subset(pheno_MR50, Timepoint == "Day_56")),
    compareby = "Group",
    splitcolsby = "Group",
    colcategories = c("Group", "Timepoint"),
    showonlypbelow = 0.1,
    featcutoff = c(0, 0),               # functional: keep it light, no GC filter
    PPM_normalize_to_bases_sequenced = TRUE
)
dev.off()
```

You can do the same with `expvec_MR50$ECNumber` or `expvec_MR50$Product` to look at enzyme or gene-product shifts.

### Example 8 — The whole story in one call with `compare_within_subsets`

Finally, let the comparator emit ordination + heatmap + alpha for every timepoint, comparing groups within each. This is the workflow you would actually use day-to-day.

```r
hm_args  <- list(showonlypbelow = 0.05, minl2fc = 1,
                 max_rows_in_heatmap = 60, maxnumheatmaps = 2,
                 show_GenomeCompleteness = TRUE, showGram = TRUE,
                 no_underscores = TRUE,
                 colcategories = c("Group", "Timepoint"))

ord_args <- list(algorithm = "PCoA", distmethod = "bray",
                 plotcentroids = TRUE, highlight_centroids = TRUE, grid = FALSE)

alp_args <- list(measures = c("Observed", "Shannon", "InvSimpson"),
                 stratify_by_domains = FALSE)

pdf("MR50_08_compare_within_timepoints.pdf", paper = "a4r")
compare_within_subsets(
    ExpObj    = SE,
    compareby = "Group",
    subsetby  = "Timepoint",
    glomby    = "Species",
    only_allow_CSBs = FALSE,
    do_ordination = TRUE, do_heatmap = TRUE, do_alpha = TRUE,
    ordination_highlight_subset_in_context = TRUE,
    ordination_args = ord_args, heatmap_args = hm_args, alpha_args = alp_args,
    featcutoff = fc, GenomeCompletenessCutoff = gcc,
    PPM_normalize_to_bases_sequenced = TRUE,
    class_to_ignore = "N_A", return_stats = FALSE
)
dev.off()
```

Two nice variations for the tutorial:

- Swap `subsetby = "Timepoint"` for `subsetby = "Group"` with `compareby = "Timepoint"` to tell the story the other way round (how each group changes over time).
- Re-run Example 8 with `only_allow_CSBs = TRUE` to show how restricting to genuinely-binned genomes changes (or confirms) the picture.

> **Tip for building the tutorial figures.** Run these top to bottom in a fresh session; each writes one PDF into your working directory. Because MR50 effects are so pronounced, the PERMANOVA p-values, heatmap fold-changes, and alpha-diversity drops should all be unambiguous — ideal for annotating in the wiki.

---

## 17. Troubleshooting

**"It says my object only has `Contig_LKT` / I get odd taxonomic results."**
You are probably on a deprecated space. Use `ConsolidatedGenomeBin` and drop the rest: `expvec$Contig_LKT <- NULL`. See [§5](#5-analysis-spaces-taxonomic-and-functional).

**A comparative heatmap comes back with "No features fulfilling…".**
Nothing survived the combined filters. Loosen, in this order: raise `showonlypbelow` (e.g. to 0.1), lower `minl2fc` (or drop it), then relax `featcutoff` / `GenomeCompletenessCutoff`. Confirm your `compareby` variable actually has ≥2 classes with ≥2 samples each in the sample set being plotted.

**My heatmap didn't appear / I got an empty or corrupt PDF.**
`plot_relabund_heatmap` (and `compare_within_subsets`) draw directly to the device and return no plot object. You must open a device first and close it after: `pdf("x.pdf", paper="a4r"); plot_relabund_heatmap(...); dev.off()`. Trying to do `p <- plot_relabund_heatmap(...)` and `print(p)` will not work. See [§11](#11-relative-abundance-heatmaps).

**`update_ExpObj_metadata` errors that samples are missing.**
Your `pheno` contains sample names not present in the object (typo, stale name, or wrong sample column). Reconcile them: `setdiff(rownames(pheno), colnames(expvec$ConsolidatedGenomeBin))`. This error is protective — fix the metadata rather than bypassing it. See [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely).

**`undefined columns selected`, or a variable "not found", with a column you can plainly see.**
Almost always a column name with a space, hyphen, bracket or other special character, which R quietly renames in some places and not others. Clean the metadata with `enforce_JAMS_style_metadata()` (or read it with `load_metadata_from_file()`), push it into the objects with the replacement loop, and use the new names. See [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely).

**My metadata column names changed between JAMS runs.**
Since metadata cleaning was unified, JAMSbeta and JAMS16 make every column name JAMS-style (e.g. `IL.6..pg.mL.` or `IL-6 (pg/mL)` becomes `IL_6_pg_mL`), and the sample column is always called `Sample`. The exact mapping is in the project's `_JAMS.log` (one line per rename) and in `<project>_metadata_column_name_changes.tsv` in the JAMSbeta output folder. See [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely).

**`plot_volcano` wrote a page saying "the comparison cannot reach significance".**
Your groups are too small for the test, not too noisy. A two-sided Mann–Whitney–Wilcoxon U-test on n1 vs n2 samples cannot return a p-value below `2 / choose(n1 + n2, n1)`: 0.333 for 2 vs 2, 0.1 for 3 vs 3, 0.029 for 4 vs 4. Below four per group nothing can clear 0.05, so a volcano would be uniformly grey. The page names the group size you would need. Widen `samplesToKeep`, raise `pval_threshold`, or set `refuse_if_underpowered = FALSE` to draw it anyway and read it as a picture of effect sizes only. See [§12](#12-volcano-plots).

**I passed a numeric `compareby` and got a correlation plot, not the two groups I expected.**
That is the intended behaviour: a continuous variable has no fold change, so `plot_volcano` correlates against it instead (the title, the axis label and the log all say so). If the column is really a set of numerically-coded categories such as timepoints 0/7/14, pass `dichotomize_continuous_compareby_threshold = FALSE` to treat each value as its own class. To split it into two groups, pass a number, `"median"`, or any function returning one number. See [§12](#12-volcano-plots).

**`plot_volcano` warns that my `minl2fc` is being used as `l2fc_threshold`.**
That is deliberate, not a failure. A volcano never discards features by effect size, so the number becomes the position of the vertical significance lines instead. Same for `showonlypbelow`, which becomes `pval_threshold`. See [§12](#12-volcano-plots).

**My volcano looks almost empty: I can see the labelled significant features but no grey cloud, and the dashed fold-change lines seem to be missing.**
The points and the lines are all there, squashed into a few millimetres either side of zero. This was the default behaviour before v2.3.2, when the X axis was stretched to fit the single most extreme feature. A JAMS log2 fold change is a ratio of geometric means of PPM + 1, so one taxon present in one group and absent in the other reaches `|l2fc|` of 15 to 20 while the bulk of a Species-level universe sits between -2 and +2; the axis then runs to ±20 and everything else collapses onto the zero line, taking the dashed lines at ±1 with it. The axis limits now come from `rescale_axis_quantiles` (default `c(0, 0.99)`) and the outliers are drawn as triangles on the edge. On an older build, or to tighten it further, pass `cap_l2fc_at = 4, cap_neglog10p_at = 3`. See [§12](#12-volcano-plots).

**My heatmap or feature plot lost rows after upgrading, and I did not change `applyfilters`.**
`minl2fc` now defaults to 1 and `minabscorrcoeff` to 0.4 in the functions that offer them, instead of `NULL`. Previously, with `applyfilters = NULL`, no effect-size threshold applied at all and a feature differing by a factor of 1.007 could occupy a row. If you want the old behaviour, pass `minl2fc = NULL` (and `minabscorrcoeff = NULL`) explicitly. Note also that `applyfilters` no longer raises `minl2fc` to 2 or 2.5 under `"stringent"` — effect size and feature survival are now separate decisions.

**My volcano drew far more pages than I expected.**
`compareby` has three or more classes, so every pair is being plotted. Pin it with `classes_to_compare = c("A", "B")`, or lower `max_pairwise_comparisons`. The overall ceiling is `max_total_pages`. See [§12](#12-volcano-plots).

**`plot_Ordination` returned an empty list.**
It refused to plot and said why in a warning. The usual causes are a continuous `compareby` with no `dichotomize_continuous_compareby_threshold`, a variable missing from the object, a `compareby` that is entirely `N_A`, or fewer than 3 samples. See [§10](#10-ordination-plots).

**PERMANOVA is skipped with a warning.**
A subset had too few samples in the smallest `compareby` class (default minimum is 3 per class), or only one class survived after `class_to_ignore` removals. The ordination is still plotted; only the p-value is withheld. Increase samples, merge classes, or lower `min_samples_per_class_for_permanova`.

**My heatmap kept a different number of rows after upgrading, and I did not change anything.**
Several changes can do this. (1) Every plotting function now defaults to `applyfilters = "light"` — fitted to your cohort, and at LKT, Species or Genus carrying a genome-completeness floor. Previously `plot_relabund_heatmap` and `plot_alpha_diversity` used the fixed `c(50, 5)` / `c(5, 5)` constants and four other functions did not filter at all. (2) `"light"`, `"moderate"` and `"stringent"` are no longer those constants; pass `featcutoff` / `GenomeCompletenessCutoff` explicitly to reproduce an old figure. (3) The prevalence test in `filter_experiment` is now `>=` rather than `>`, so features sitting exactly on the percentage boundary are kept. (4) Since v2.3.5 the completeness axis is fitted at Species and Genus too, not only at the native rank, which removes the "ghost" species and genera that cleared the abundance floor on a few percent of a genome.

**My ordination and my alpha diversity disagree about how many features exist.**
They should not, as of v2.3.4 — all seven plotting entry points and `compare_within_subsets` share the `"light"` default precisely so that they describe the same feature universe. If they still differ, one of them was passed `featuresToKeep` (which stands the preset down), an explicit `featcutoff`, or a different `glomby`.

**The log says "no stamped filtration thresholds … fitted on the fly" on every plot.**
Working as intended, but you can stop paying for it: `expvec <- stamp_filtering_thresholds(expvec)` records the fit on the objects. Objects built before v2.3.3 never carry the slot, and `merge_JAMS_SEobj` deliberately drops it.

**`"auto"` chose no filtration and warned about it.**
No grid cell removed features while staying above the depth rail. Look at the `depth_retained` panel (`fit_filtering_thresholds(..., return_plots = TRUE)`): the median number is what the rail tests, and the `low`/`min` numbers beneath it tell you whether the depth loss is cohort-wide or a couple of blanks. If it is blanks, they are already not vetoing anything by default — so a refusal here means the cohort genuinely cannot be thinned, and lowering `min_depth_median` is the lever. If you reinstated `min_depth_min`, that is the first thing to drop.

**Nothing was filtered on my Phylum or Class heatmap.**
By design. `"auto"` filters only the five lowest ranks (LKT/native, Species, Genus, Family, Order); above that there are too few features for a data-driven threshold to be removing noise rather than clades. Pass `featcutoff` explicitly if you want one anyway, or raise `max_ranks_to_filter`.

**Alpha diversity looks implausibly high / groups all look the same.**
You almost certainly ran it too loosely. Never use `featcutoff = c(0,0)` or `applyfilters = NULL` for diversity; unfiltered noise inflates richness. Use `applyfilters = "auto"` (the default) or a titration-based cutoff. See [§14](#14-alpha-diversity).

**Colours are inconsistent between plots, or random.**
The object has no `ctable`, or you passed a `cdict` in some calls but not others. Rebuild a colour dictionary with `make_colour_dictionary()` and attach it to every object's metadata (see [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely)); once `ctable` is in the object's metadata the plotting functions use it automatically. To keep specific classes fixed across studies, pass a `legacy_ctable`. To keep colours consistent across successive re-runs, note that `make_colour_dictionary()` is deterministic (no random palette) unless you set `shuffle = TRUE`.

**Two categories of one variable look identical on a plot.**
Two classes of the same variable have been assigned the same colour. Regenerate with `make_colour_dictionary(..., avoid_collisions = TRUE)` (the default), which guarantees within-variable distinctness, or fix the offending pair directly in `tweak_ctable(ctable, pheno = pheno)` — its per-variable duplicate report points straight at the clash. See [§4](#4-metadata-pheno-ctable-and-replacing-metadata-safely).

**`tweak_ctable()` says it needs shiny / colourpicker.**
Those packages are intentionally not JAMS dependencies. Install them once with `install.packages(c("shiny", "colourpicker"))` and try again; until then the function returns your `ctable` unchanged.

**`GenomeCompletenessCutoff` "isn't doing anything" / warns it was ignored.**
You applied it to a functional space (it only works on taxonomic objects with a `GenomeCompleteness` assay), or the object predates that assay. Use it on `ConsolidatedGenomeBin`.

**`only_allow_CSBs = TRUE` warns and is ignored.**
That restriction only applies to a `ConsolidatedGenomeBin` object. It is meaningless for functional spaces and for other taxonomic objects. See [§6](#6-core-concepts-lkt-cgb-and-csb).

**`featuresToKeep` doesn't match after agglomeration.**
When you set `glomby`, feature names must be **post-agglomeration** names (e.g. `f__Enterobacteriaceae` for `glomby = "Family"`), not the original CGB/LKT names. See [§9](#9-arguments-common-to-all-the-plotting-functions).

**Relative abundances don't match between two functional plots.**
Check `PPM_normalize_to_bases_sequenced`. `TRUE` normalises to total sample depth; `FALSE` to in-analysis (coding) depth. For functional objects these differ. Be consistent across a project. See [§7](#7-the-shared-filtering-vocabulary-of-jams-functions).

**"stats_method = \"maaslin3\" was requested, but the maaslin3 package is not installed."**
MaAsLin 3 is optional. Install it with `BiocManager::install("maaslin3")` (needs R 4.4 or later), or rerun `JAMSinstaller`. See [§13](#13-multivariable-statistics-with-maaslin-3).

**MaAsLin 3 refuses `normalization = "clr"` or `assay_for_matrix = "GeneCounts"`.**
By design (the volcano and heatmap check for these). MaAsLin 3 applies its own log transform and models presence and absence separately, so it needs relative abundances in which zero means absent. A centred log-ratio has no zeros, and gene counts are not abundances. Leave both at their defaults.

**My MaAsLin 3 p-values differ slightly from a MaAsLin 3 run outside JAMS.**
MaAsLin 3's median comparison draws random numbers. JAMS seeds it (2138) immediately before each call, so JAMS results are reproducible, but an unseeded or differently seeded external run will differ in the abundance p-values by a few thousandths. Seed the external call identically, and feed it the features in the same order (`res$info$features`), and the numbers match exactly. Coefficients and prevalence p-values never depend on the seed.

**MaAsLin 3 gives fewer significant features than I expected, or a dot right of the line is grey.**
By default abundance coefficients are tested against the median coefficient across features, not against zero (MaAsLin 3's compositionality correction). The subtitle states the median used. Pass `maaslin_args = list(median_comparison_abundance = FALSE)` to test against zero. Also check `padj_fdr` against `qval_maaslin`: JAMS corrects over this comparison's features only, MaAsLin 3 over every term and both models.

**A feature has a very small p-value under MaAsLin 3, but `padj_fdr` is NA and it is grey on the volcano.**
MaAsLin 3 flagged its fit (see `error_abundance` / `error_prevalence`) and left it out of its own FDR correction. JAMS mirrors that decision: the raw p-value is kept for you to see, but the feature is not counted, not adjusted, and not called significant. `maaslin_fit_flagged` is `TRUE` for it. See [§13](#13-multivariable-statistics-with-maaslin-3).

**Most features have something in `error_prevalence` under MaAsLin 3.**
Typically a between-subject comparison with few samples per subject and `wilcox_paired_by` / `random_effects` set: the logistic random-intercept fit is poorly determined, and MaAsLin 3 says so. The log carries a JAMS warning explaining it. See [§13](#13-multivariable-statistics-with-maaslin-3).

**Everything is very slow or runs out of memory on big projects.**
Taxon-stratified functional objects hold large sparse matrices. Restrict to the analyses you need (fewer spaces), subset samples, agglomerate, and prefer running big comparative sweeps on a machine with more RAM. The example dataset and typical taxonomic work are laptop-friendly.

---

## 18. Quick reference

### Objects

| Object | What it is |
|---|---|
| `expvec` | Named list of `SummarizedExperiment` objects, one per analysis space |
| `pheno` | Sample metadata data frame (rownames = sample names) |
| `ctable` | Colour dictionary; lives in each SEobj's metadata |
| `expvec[[X]]` | One experiment: `assays`, `rowData`, `colData`, `metadata` |

### Taxonomic space

- **Use `ConsolidatedGenomeBin`.** Agglomerate with `glomby` (`"Genus"`, `"Species"`, …).
- **Do not use `Contig_LKT`** (deprecated) or `MB2bin` (phased out).
- **LKT** = last known taxon (leaf label). **CGB** = consolidated per-sample entity with completeness/contamination. **CSB** = functionally-clustered, genuinely-binned genome; `only_allow_CSBs = TRUE` keeps these only.

### Filtering vocabulary

| Argument | Meaning |
|---|---|
| `featcutoff = c(PPM, pct)` | keep feature if ≥ PPM in ≥ pct % of samples |
| `GenomeCompletenessCutoff = c(comp, pct)` | (taxonomic) keep if ≥ comp% complete in ≥ pct % of samples |
| `applyfilters` | `"auto"` (fitted to the object), `"presence"`, or the legacy `"light"`/`"moderate"`/`"stringent"` constants; `NULL` for none; explicit values override |
| `minl2fc` / `maxl2fc` | min/max absolute log2 fold change |
| `only_allow_CSBs` | restrict `ConsolidatedGenomeBin` to bin-derived genomes |
| `PPM_normalize_to_bases_sequenced` | total-bases (TRUE) vs in-analysis (FALSE) denominator |
| `class_to_ignore` | drop samples with this token in the comparison variable (default `"N_A"`) |

### MaAsLin 3 arguments (volcano, heatmap, feature plots)

| Argument | Default | Meaning |
|---|---|---|
| `stats_method` | `"JAMS"` | `"maaslin3"` hands the statistics to MaAsLin 3 (optional package, R ≥ 4.4) |
| `adjust_for` | `NULL` | metadata variables added as fixed-effect covariates |
| `adjust_for_sequencing_depth` | `TRUE` | add log10(`TotalBasesSequenced`) as a covariate |
| `maaslin_model` | `"abundance"` | which model supplies `pval`: `"abundance"`, `"prevalence"` (default for `hmtype = "PA"`), `"joint"` |
| `maaslin_args` | `list()` | extra `maaslin3()` arguments, plus JAMS's `seed` (2138); filter/model/normalisation arguments are refused |
| `maaslin_output_dir` | `NULL` | keep MaAsLin 3's own files (temporary otherwise) |
| `wilcox_paired_by` | `NULL` | under MaAsLin 3: a random intercept per subject, any layout |

### The main plots

| Function | Question | Returns | Device? |
|---|---|---|---|
| `plot_Ordination` | different overall? | list of ggplots | you may print/edit |
| `plot_relabund_heatmap` | which features differ, feature by feature? | stats list (not a plot) | **must** wrap in pdf/dev.off |
| `plot_volcano` | which features differ (or correlate), all at once? | stats list (not a plot) | **must** wrap in pdf/dev.off |
| `run_maaslin3` | the same, adjusted for covariates / repeated measures (MaAsLin 3); also `stats_method = "maaslin3"` in the heatmap, volcano and feature plots | list: `matstats`, `results`, `info` | no device |
| `plot_alpha_diversity` | richness different? | list of ggplots (+stats) | you may print/edit |
| `compare_within_subsets` | all three, per subset; one fixed global feature set across subsets | invisible stats (optional) | **must** wrap in pdf/dev.off |


### Don't-forget list

- Build `ctable` with `make_colour_dictionary()` from curated metadata (use `columnsToUse` / `columnsToIgnore`; `Sample` is always protected), and re-attach it after `update_ExpObj_metadata`.
- Reuse a `legacy_ctable` to keep fixed project colours across studies; hand-tune the rest with `tweak_ctable(ctable, pheno = pheno)`.
- Collision avoidance is on by default — every class within a variable gets a distinct colour.
- Clean curated metadata with `enforce_JAMS_style_metadata()` (or read it with `load_metadata_from_file()`, the same code path JAMSbeta uses) before pushing it into the objects; it also sets `rownames(pheno)` to the sample names for you.
- Keep `pheno` and every `colData` in sync — always propagate via the replacement loop.
- To pull metadata out of an object, use `as.data.frame(colData(SEobj), optional = TRUE)` so column names are not mangled.
- A continuous `compareby` in `plot_Ordination` needs `dichotomize_continuous_compareby_threshold` (a number, `"median"`, or a function); for a reusable split, add a column with `dichotomize_variable_in_md()`.
- Titrate before trusting a filter.
- **Never** run alpha diversity unfiltered.
- Wrap heatmaps, volcanoes and `compare_within_subsets` in your own `pdf(...)` / `dev.off()`.
- A volcano needs **4 samples per group** (binary) or **5 samples total** (Spearman correlation) before p < 0.05 is attainable at all; below that `plot_volcano` refuses and shows you the arithmetic.
- A numeric `compareby` puts `plot_volcano` into correlation mode; use `dichotomize_continuous_compareby_threshold` if you wanted two groups.
- Need covariates, sequencing depth or repeated measures? `stats_method = "maaslin3"` in `plot_volcano`, `plot_relabund_heatmap` or `plot_relabund_features`, or `run_maaslin3()`. Filtration stays JAMS's; a positive effect still means higher in the alphabetically first class; MaAsLin 3 has no p-value floor, so mind the 10-per-group advice.
- `compare_within_subsets` computes **one global feature set up front** so panels stay comparable across subsets; use `samplesToKeep` / `featuresToKeep` to drop outliers/noise before that step. `featuresToKeep` uses **post-agglomeration** names (same as the standalone plotting functions) — e.g. species names when `glomby = "Species"`. A wrong namespace or stale list is caught (warns at a high miss rate, errors at a very high one), never plotted silently.
