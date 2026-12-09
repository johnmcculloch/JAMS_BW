# Using MaAsLin 3 with JAMS

*A practical guide to multivariable statistics in JAMS2 plots and tables.*

Written December 2026 against the JAMS2 working copy (2.3.5) and maaslin3 1.6.0 (Bioconductor 3.24, R 4.6). For the overview inside the main guide, see §13 of `JAMSbeta_downstream_guide.md`.

---

## Contents

1. [What changes, in one paragraph](#1-what-changes-in-one-paragraph)
2. [The idea behind MaAsLin 3](#2-the-idea-behind-maaslin-3)
3. [When MaAsLin 3 helps, and when the default tests are enough](#3-when-maaslin-3-helps-and-when-the-default-tests-are-enough)
4. [Installing it](#4-installing-it)
5. [Before you run: checking your metadata](#5-before-you-run-checking-your-metadata)
6. [What JAMS does for you](#6-what-jams-does-for-you)
7. [The arguments, function by function](#7-the-arguments-function-by-function)
8. [Subsets: `subsetby` and `compare_within_subsets`](#8-subsets-subsetby-and-compare_within_subsets)
9. [Reading the results](#9-reading-the-results)
10. [Worked examples on MR50](#10-worked-examples-on-mr50)
11. [Messages you will see, and what they mean](#11-messages-you-will-see-and-what-they-mean)
12. [Reporting it in a methods section](#12-reporting-it-in-a-methods-section)

---

## 1. What changes, in one paragraph

Three plotting functions take a new argument, `stats_method`: `plot_volcano`, `plot_relabund_heatmap` and `plot_relabund_features`. A new function, `run_maaslin3()`, returns the numbers without a plot.

- **Default:** `stats_method = "JAMS"` is the default, and nothing about those statistics changed. You still get Mann–Whitney–Wilcoxon, ANOVA, Spearman/Pearson and Fisher, with the same adjusted p-values as before.
- **Opt-in:** `stats_method = "maaslin3"` hands the comparison to MaAsLin 3. It uses the same features and the same samples, filtered by JAMS as usual.
- **What you gain:** covariates (`adjust_for`), an automatic adjustment for sequencing depth, and repeated measures (a random intercept per subject).

---

## 2. The idea behind MaAsLin 3

MaAsLin 3 (Nickols, Nearing et al., Huttenhower lab) is the successor of MaAsLin 2. It is a regression framework: rather than comparing two groups with a rank test, it fits a model per feature that can contain several explanatory variables at once.

For every feature it fits **two models**:

| Model | Question it answers | Coefficient |
|---|---|---|
| **Abundance** | Among the samples where the feature is present, does its (log2) relative abundance change with the variable? | log2 fold change per unit, or between classes |
| **Prevalence** | Does the probability that the feature is present at all change with the variable? | change in log-odds of presence |

A **joint** p-value combines the two ("associated in abundance or prevalence"). Both models can include:

- **fixed effects:** the comparison variable plus any covariates, continuous or categorical;
- **random effects:** for example a random intercept per subject, which models the non-independence of repeated samples from the same subject;
- **a group test** for a categorical variable with three or more classes: one ANOVA-like p-value per feature, no coefficient.

Two MaAsLin 3 features matter for interpretation:

- **Compositionality correction ("median comparison").** Relative abundances must sum to one, so when one taxon blooms every other taxon shrinks in relative terms. MaAsLin 3 tests each abundance coefficient against the *median* coefficient across all features rather than against zero, on the assumption that most features are not truly changing. It needs many features to be meaningful.
- **Fit diagnostics.** When a model fails to converge, is singular, or has too few samples per random-effect group, MaAsLin 3 writes a warning in an `error` column and leaves that p-value out of its own FDR correction. Its documentation says such fits "should not be trusted", though warnings can sometimes be benign.

The default JAMS tests are assumption-light and robust, but they compare one variable at a time and treat every sample as independent. MaAsLin 3 trades some of that robustness for the ability to model the study design.

---

## 3. When MaAsLin 3 helps, and when the default tests are enough

| Your metadata / design | Default JAMS statistics | MaAsLin 3 through JAMS |
|---|---|---|
| Two groups, a handful of samples each, nothing else to account for | **Good choice.** Rank tests are robust, and JAMS refuses comparisons that cannot reach significance | Little to gain. A two-group model without covariates is close to a t-test on log abundance, and has no p-value floor |
| Confounders: age, sex, BMI, batch, antibiotic use, site… | Cannot adjust; one variable at a time | **Main use.** `adjust_for = c("Age", "Sex", "Batch")` |
| Groups differ in sequencing depth | Not accounted for; depth drives detection | **Adjusted by default** (log10 of total bases sequenced) |
| Repeated samples per subject (time series, before/after, multiple body sites) | Paired signed-rank test only, and only with exactly one sample per class per subject; otherwise samples are treated as independent | **Random intercept per subject** via `wilcox_paired_by` (or `random_effects` in `run_maaslin3`). Works with any layout, including missing timepoints |
| Time course with a treatment fixed per subject | Cannot use the subject structure | Random intercept per subject plus time as a covariate (see the caveats in §8) |
| Continuous exposure (dose, biomarker, age) with confounders | Spearman, unadjusted | Slope per unit, adjusted |
| Three or more classes, plus covariates | ANOVA, unadjusted | Group test, adjusted (heatmap, `run_maaslin3`) |
| "Is the taxon there or not?" with covariates | Fisher's exact test (PA heatmap), unadjusted | Prevalence model, adjusted (`maaslin_model = "prevalence"`, the default for `hmtype = "PA"`) |

Rule of thumb: if you would write "adjusted for…" or "accounting for repeated sampling" in your methods, use MaAsLin 3. If the comparison is a clean two-group contrast with small groups, the default is usually the safer choice.

---

## 4. Installing it

MaAsLin 3 is an **optional** dependency (Bioconductor, R 4.4 or later). `JAMSinstaller` installs it with its default `beta` (laptop) and `full` (cluster) profiles. By hand:

```r
BiocManager::install("maaslin3")
packageVersion("maaslin3")    # 1.6.0 was used for testing
```

If it is missing and you ask for `stats_method = "maaslin3"`, the volcano writes a refusal page into your PDF, and the heatmap, the feature plots and `run_maaslin3()` stop with the install command. Nothing else in JAMS needs it.

---

## 5. Before you run: checking your metadata

MaAsLin 3 fits models from your metadata, so the metadata has to support the model you ask for. Check the following before running anything. The examples use MR50, whose `Treatment` is fixed per mouse and whose `Timepoint` varies within mice.

```r
SE    <- expvec$ConsolidatedGenomeBin
pheno <- as.data.frame(colData(SE), optional = TRUE)
```

### 5.1 The comparison variable (`compareby`)

```r
table(pheno$Treatment, useNA = "ifany")             # classes and sizes; look for NA and "N_A"
table(pheno$Treatment, pheno$Timepoint)            # empty or tiny cells in the design
can_be_made_numeric(pheno$Timepoint_days)           # TRUE means JAMS may treat it as continuous
```

- **Class sizes.** The MaAsLin 3 authors advise at least **10 samples per class** before trusting a significant abundance association. Below that JAMS still runs, but notes it (the volcano prints it on the plot).
- **Missing values.** Samples whose `compareby` is NA or in `class_to_ignore` (default `"N_A"`) are left out, and the log says how many.
- **Continuous or categorical?** JAMS metadata is stored as text, so JAMS decides:
  - **In the volcano and heatmap:** a variable is continuous if every usable value reads as a number, there are more than two distinct values, and `metadata(SE)$phenolabels` (`Var_type`) does not declare it otherwise. A continuous variable is fitted as a slope.
  - **In `plot_relabund_features`:** any numeric-looking `compareby` is treated as continuous, as its default Spearman path always has.
  - **Numerically coded categories** (timepoints 0/5/15/56, dose levels): pass `dichotomize_continuous_compareby_threshold = FALSE` (volcano, heatmap, `run_maaslin3`) to treat each value as a class. Classes are then ordered as text: "0", "15", "5", "56".
  - **High versus Low:** pass a threshold (a number, `"median"`, or a function) to split the variable into two groups.
- **Direction.** For two classes, a **positive effect means higher in the alphabetically first class**, as everywhere in JAMS. `invertbinaryorder = TRUE` flips it. If you want the effect for "treated vs control" to read positive, either flip it or name your classes accordingly.

### 5.2 Covariates (`adjust_for`)

```r
table(pheno$Group, pheno$Treatment)                # is a covariate the same partition as compareby?
table(pheno$Vancomycin_used, pheno$Treatment)      # or nested in it?
sapply(pheno[ , c("Age", "Sex", "Batch")], function(x) sum(is.na(x) | x %in% "N_A"))   # missing values
```

- **Collinearity: the most common mistake.** A covariate that is the same partition as `compareby`, or nested in it, cannot be separated from it.
  - In MR50, `Group` (G1/G2/G3) *is* `Treatment` under another name. `Vancomycin_used` and `Neomycin_used` are determined by `Treatment`.
  - Adjusting `Treatment` for any of these leaves the model unable to estimate the treatment effect.
  - Cross-tabulate every covariate against `compareby` first.
- **Missing values.** A sample with NA in *any* model term is left out of the model, and JAMS logs how many. Samples carrying a `class_to_ignore` value in a covariate are removed up front, like samples with that value in `compareby`. One poorly recorded covariate can therefore cost many samples.
- **How many terms the samples can support.** Each covariate costs at least one degree of freedom, and each level of a categorical covariate costs one more. JAMS refuses a model with fewer than 2 residual degrees of freedom, but a model only just above that is still fragile. With small cohorts, adjust for the one or two confounders that matter.
- **Continuous or categorical?** The same rule as for `compareby`. A 0/1 covariate is categorical, which is fine.

### 5.3 The subject (pairing) variable (`wilcox_paired_by`, `random_effects`)

```r
table(table(pheno$Mouse_number))                   # how many samples per subject
tapply(pheno$Treatment, pheno$Mouse_number, function(x) length(unique(x)))   # 1 = fixed per subject
tapply(pheno$Timepoint, pheno$Mouse_number, function(x) length(unique(x)))   # >1 = varies within subject
```

Two different designs use a subject random effect, and JAMS treats them differently:

| Design | Example | What JAMS does |
|---|---|---|
| **Within-subject**: the comparison varies inside each subject | Day 0 vs Day 15 in the same mice | If subjects average fewer than 4 samples, sets MaAsLin 3's `small_random_effects = TRUE`, which is the MaAsLin 3 authors' recommendation for before/after designs |
| **Between-subject**: the comparison is fixed per subject, but subjects were sampled repeatedly | Treatment arm, mice sampled at several timepoints | Does **not** set `small_random_effects`, because it would make the prevalence model collinear with the treatment. Warns that the logistic random-intercept fit may be poor. MaAsLin 3 then notes this in its error column for many features |

- **One sample per subject.** In the samples being compared, a random intercept for the subject models nothing. JAMS drops it with a warning. This happens easily inside subsets (§8).
- **Missing timepoints are fine** for a random intercept (MR50's Mouse_2G1 has no Day 56). They would break the default paired signed-rank test.

### 5.4 Sequencing depth

```r
depth <- metadata(SE)$TotalBasesSequenced["NumBases", rownames(pheno)]
boxplot(log10(depth) ~ pheno$Treatment)            # does depth differ by group?
```

- By default log10(depth) is added to every model. It is read from `metadata(SE)$TotalBasesSequenced`: bases for metagenomic objects, reads for JAMS16 amplicon objects, which serve the same purpose.
- If depth is identical across samples, or missing from the object, JAMS leaves it out and says so.
- Samples with zero or missing depth are left out of the model.
- Switch it off with `adjust_for_sequencing_depth = FALSE`, for example with very few samples where every degree of freedom counts.

### 5.5 The features

- **Median comparison needs features.** MaAsLin 3's compositionality correction needs many features, most of them unchanged. JAMS switches it off below **20 features** and logs that. This happens with a short `featuresToKeep`, or with `aggregatefeatures = TRUE`.
- **Filtration is JAMS's.** Decide `applyfilters` / `featcutoff` / `GenomeCompletenessCutoff` as for any JAMS analysis. MaAsLin 3's own filters are switched off.

### 5.6 A checklist

- [ ] `compareby` has the classes you expect, ≥ 10 samples per class if possible, and no stray values.
- [ ] You know whether JAMS will treat `compareby` as continuous or categorical, and which class is "first".
- [ ] No covariate is the same partition as `compareby` or nested in it.
- [ ] The covariates have few missing values; you know how many samples the model will lose.
- [ ] The number of model terms is comfortably below the number of samples.
- [ ] If you use a subject variable: you know whether the comparison is within- or between-subject, and how many samples each subject has *in the samples being compared*.
- [ ] If you use `subsetby` or `compare_within_subsets`: you have read §8.

---

## 6. What JAMS does for you

These rules apply in every function, so a MaAsLin 3 result means the same thing as the rest of your JAMS analysis.

| Topic | What JAMS does |
|---|---|
| Filtration | Only JAMS's (`applyfilters`, `featcutoff`, `GenomeCompletenessCutoff` via `filter_experiment`). MaAsLin 3's `min_abundance`, `min_prevalence` and `min_variance` are forced to 0; filtering arguments in `maaslin_args` are refused with a warning |
| Abundances | BaseCounts over `TotalBasesSequenced`, in PPM, **unrounded**. MaAsLin 3 runs with `normalization = "NONE"`, `transform = "LOG"`, `standardize = FALSE`. The plots themselves are still drawn from the usual PPM assay |
| Direction | Reference class = alphabetically second, so a positive coefficient = higher in the alphabetically first class. `invertbinaryorder` flips `l2fc` |
| Every feature returned | A feature MaAsLin 3 declines to fit (constant, absent) is kept with NA statistics and left out of the FDR denominator |
| Adjusted p-values | `padj_*` = Benjamini–Hochberg over **this comparison's features only**. MaAsLin 3's own q-value (over every term and both models) is kept as `qval_maaslin` |
| Flagged fits | A feature with a p-value but no MaAsLin 3 q-value (MaAsLin 3 excluded its fit for a warning/error) keeps its raw p-value but gets NA `padj_*`, is left out of the denominator, is marked `maaslin_fit_flagged`, is sorted after every unflagged feature, and is never called significant by the plots. See §9 |
| Sequencing depth | log10(`TotalBasesSequenced`) added as a covariate by default |
| Missing metadata | Samples with NA or `class_to_ignore` in any model term are left out before fitting, and counted |
| Names | Features, samples, variables and class labels are replaced by safe codes for MaAsLin 3 and restored afterwards |
| Reproducibility | Seed 2138 set immediately before every MaAsLin 3 call (the median comparison draws random numbers); your random state is restored afterwards |
| Small random-effect groups | `small_random_effects = TRUE` set automatically only for within-subject designs (§5.3) |
| Unsupported inputs | `assay_for_matrix = "GeneCounts"` (volcano, heatmap) and the volcano's `normalization = "clr"` are refused: MaAsLin 3 needs relative abundances in which zero means absent |
| Failures | Volcano: a refusal page; heatmap: a text page; feature plots: a log line; in each case the other subsets/comparisons carry on. `run_maaslin3()` stops with the reason |

Verified on MR50 against `maaslin3::maaslin3()` called directly on the same matrix: coefficients and p-values agree exactly, for both models, with and without the depth covariate and with a random intercept.

---

## 7. The arguments, function by function

### 7.1 The six shared arguments

All three plotting functions take these. They are ignored, with a warning naming them, under `stats_method = "JAMS"`.

| Argument | Default | Meaning |
|---|---|---|
| `stats_method` | `"JAMS"` | `"maaslin3"` switches the statistics to MaAsLin 3 |
| `adjust_for` | `NULL` | Vector of metadata variable names, entered as fixed-effect covariates. Cannot contain `compareby` or the pairing variable |
| `adjust_for_sequencing_depth` | `TRUE` | Add log10(`TotalBasesSequenced`) as a covariate |
| `maaslin_model` | `"abundance"` | Model supplying `pval`: `"abundance"`, `"prevalence"` or `"joint"`. All three are always returned |
| `maaslin_args` | `list()` | Extra arguments for `maaslin3::maaslin3()`, plus JAMS's `seed` (default 2138; `NULL` = no seeding) |
| `maaslin_output_dir` | `NULL` | Keep MaAsLin 3's files (one sub-folder per comparison or subset) plus key files mapping its codes to your names; temporary and deleted otherwise |

And one existing argument changes meaning:

| Argument | Under MaAsLin 3 |
|---|---|
| `wilcox_paired_by` | A random intercept per subject. Any repeated-measures layout is accepted, not only one sample per class per subject |

**What `maaslin_args` accepts.**

- Useful: `median_comparison_abundance` (TRUE/FALSE), `median_comparison_prevalence`, `standardize`, `transform` (`"LOG"`, `"PLOG"`, `"NONE"`), `small_random_effects`, `bypass_small_group_warning`, `augment`, `zero_threshold`, `warn_prevalence`, `correction` (affects `qval_maaslin` only), `evaluate_only`, and, with `maaslin_output_dir`, `plot_summary_plot` / `plot_associations` / `max_pngs` / `save_models`.
- Refused with a warning: anything that filters features (`min_*`, `max_prevalence`), sets the model terms (`formula`, `fixed_effects`, `random_effects`, `group_effects`, `reference`, …), sets the inputs or output, or sets `normalization`.

### 7.2 `plot_volcano`

| `compareby` | Default statistics | Under MaAsLin 3 |
|---|---|---|
| 2 classes | Mann–Whitney; X = log2 fold change of geometric means | abundance model; X = MaAsLin 3 coefficient (log2), same sign convention |
| 3+ classes | Mann–Whitney per pair | one MaAsLin 3 model **per pair, fitted on that pair's samples only** |
| continuous | Spearman/Pearson; X = coefficient in [−1, 1] | "association mode": X = slope per unit. No default effect threshold: pass `l2fc_threshold` explicitly to draw the lines |

Other differences under MaAsLin 3:

- The p-value-floor refusal (`refuse_if_underpowered`) does not apply; a note appears when a group has fewer than 10 samples.
- Flagged fits are drawn grey and left unlabelled, whatever their raw p-value; the subtitle counts them.
- `corr_method` / `corr_threshold` are inert (there is no correlation coefficient).
- `returnstats` names use `MAASLIN3`.

### 7.3 `plot_relabund_heatmap`

| `compareby` / `hmtype` | Default statistics | Under MaAsLin 3 |
|---|---|---|
| 2 classes, comparative | Mann–Whitney | abundance model; Log2FC column = MaAsLin 3 coefficient ("MaAsLin 3 coefficient") |
| 3+ classes, comparative | ANOVA | MaAsLin 3 group test (one p per feature, no coefficient) |
| continuous, comparative | ANOVA on untransformed PPM | slope per unit |
| `hmtype = "PA"` | Fisher's exact test | prevalence model by default; `threshPA` passed as MaAsLin 3's `zero_threshold` |

Other differences under MaAsLin 3:

- **Thresholds:** `minl2fc` / `maxl2fc` apply to the coefficient. The *default* `minl2fc` is set aside when the coefficient is not a log2 fold change of abundance (a slope, the prevalence or joint model); an explicit value is honoured.
- **Ranking and selection:** `showonlypbelow` and `adj_pval_for_threshold` work as usual. Flagged fits are ranked last and never selected.
- **Failed subsets:** a subset MaAsLin 3 cannot fit gets a text page; the others carry on.
- **Exploratory heatmaps:** `stats_method` is ignored there, with a warning.

### 7.4 `plot_relabund_features`

- **Statistics:** the MaAsLin 3 statistics go in each panel's subtitle: p, FDR-adjusted p, MaAsLin 3's q, the model line with n, and the coefficient with its meaning.
- **Test by `compareby`:** 2 classes use the abundance model; 3+ classes the group test; a numeric `compareby` a slope, drawn as a scatter plot **without** the straight-line fit, which can contradict the coefficient.
- **No Wilcoxon brackets** under MaAsLin 3.
- **`aggregatefeatures = TRUE`** tests the summed feature alone; the median comparison is switched off automatically.
- **Default `minl2fc`** is set aside for slopes and for the prevalence/joint models.
- **Flagged fits** are ordered last, are never selected by `showonlypbelow`, and carry MaAsLin 3's warning in the subtitle.
- **Failed subsets** are logged and skipped.

### 7.5 `run_maaslin3()`

The full model, as numbers:

```r
res <- run_maaslin3(
    ExpObj = SE, glomby = "Species",
    compareby = "Treatment",
    adjust_for = c("Sex", "Timepoint"),
    random_effects = "Subject",           # wilcox_paired_by is accepted as an alias
    samplesToKeep = mysamples,
    applyfilters = "auto"
)
res$matstats   # JAMS layout: one row per feature, sorted (tested by p, then flagged, then untestable)
res$results    # MaAsLin 3's own long table: every term, both models, JAMS names restored
res$info       # model formula, samples and group sizes, settings, MaAsLin 3 version, seed, filtration
```

- **Arguments it shares with the plots:** `glomby`, `samplesToKeep`, `featuresToKeep`, `only_allow_CSBs`, `applyfilters`, `featcutoff`, `GenomeCompletenessCutoff`, `PPM_normalize_to_bases_sequenced`, `ignoreunclassified`, `class_to_ignore`, `invertbinaryorder`, `dichotomize_continuous_compareby_threshold`, plus the MaAsLin 3 arguments above.
- **No `subsetby`.** For per-subset models, loop over `samplesToKeep`, and read §8 first.

### 7.6 `compare_within_subsets`

Pass the MaAsLin 3 arguments to the heatmaps through `heatmap_args`:

```r
compare_within_subsets(ExpObj = SE, glomby = "Species", compareby = "Treatment", subsetby = "Timepoint",
                       heatmap_args = list(stats_method = "maaslin3", adjust_for = "Sex"))
```

Ordination and alpha diversity are not affected. Because the comparator pins one global feature set (`featuresToKeep`), the heatmaps stand down `minl2fc` / `maxl2fc` in every subset, as they do under the default tests. Read §8 before using it with MaAsLin 3.

### 7.7 `calculate_matrix_stats` (for programmers)

`stattype = "maaslin3"` dispatches to the engine. It takes these extra formals:

- `covariatesdf` (data frame of covariates by sample);
- `compareby_label`;
- `phenolabels`;
- `depth` (named numeric);
- `maaslin_model`, `maaslin_args`, `maaslin_output_dir`;
- `maaslin_compareby_type` (`"auto"`, `"categorical"`, `"continuous"`);
- `class_to_ignore`.

A `wilcox_pairs` column in `classesdf` becomes a random intercept. The engine's design notes are at the top of `R/maaslin3_matrix_stats.R`.

---

## 8. Subsets: `subsetby` and `compare_within_subsets`

**The single most important fact:** with `subsetby`, and in every panel of `compare_within_subsets`, the statistics are computed by `calculate_matrix_stats` on **that subset's matrix and that subset's metadata only**. Each subset is a separate MaAsLin 3 model. Nothing is shared across subsets: no information about subjects, covariates or the median coefficient. For the default rank tests this rarely matters. For a regression model with covariates and random effects it can change what the model means.

### 8.1 What happens in each subset

| Aspect | Within each subset |
|---|---|
| Samples | only the subset's samples |
| Covariates | estimated from the subset only; a covariate constant in the subset is dropped from that subset's model (warning) |
| Random effect | estimated from the subset only; dropped if every subject has one sample in the subset (warning) |
| `small_random_effects` | decided per subset, from that subset's samples per subject |
| Sequencing depth | the subset's depths |
| Median comparison | the median over the features tested in that subset; off if fewer than 20 |
| FDR (`padj_*`) | one family per subset (and per pair in a volcano); no correction across subsets, exactly as for the default tests |
| Seed | the same seed for every call, so each subset is reproducible on its own |
| Failure | that subset only: page (heatmap, volcano) or log line (feature plots); the rest carry on |

### 8.2 Time series and repeated measures: the main pitfall

Subsetting can **destroy the repeated-measures structure** that the random effect was meant to model.

- **Wrong for repeated measures:** `subsetby = "Timepoint"` with `wilcox_paired_by = "Mouse_number"`.
  - Each timepoint subset holds one sample per mouse, so the random intercept models nothing.
  - JAMS drops it, logging "every sample has its own value of … it is being left out of the model". The title's model line no longer shows `(1 | Mouse_number)`.
  - The comparison becomes cross-sectional, one timepoint at a time. That can be exactly what you want (does treatment differ *at* day 15?), but the random effect contributes nothing.
- **Right for a time course within arms:** `subsetby = "Treatment"`, `compareby = "Timepoint"` (or `"Timepoint_days"` for a slope), `wilcox_paired_by = "Mouse_number"`.
  - Each arm's mice are sampled repeatedly inside the subset, so the random intercept is meaningful.
  - Time varies *within* mice, so JAMS can apply MaAsLin 3's recommended setting for small groups.
- **Right for the overall treatment effect over time:** no `subsetby`.
  - `compareby = "Treatment"`, `adjust_for = "Timepoint"`, `wilcox_paired_by = "Mouse_number"`, over all samples. One model, all the data.
  - Treatment is fixed per mouse (a between-subject design), so read §5.3: JAMS will warn about the prevalence model's random intercept, and the abundance model is the more reliable of the two here.

**Missing timepoints.**

- Within a subset, a subject missing some timepoints simply contributes fewer samples. A random intercept handles that, whereas the default paired signed-rank test would fail to pair them.
- In a volcano with 3+ timepoints, each pairwise page uses only the two timepoints compared. A subject sampled at only one of them contributes a single sample to that page, and samples per subject drop towards 1–2.
- Check `table(table(subject))` *within the samples of each comparison*, not over the whole cohort.

### 8.3 Covariates that become constant, or nearly so

- **Constant:** `adjust_for` the subsetting variable itself, or anything nested in it (e.g. `adjust_for = "Vancomycin_used"` with `subsetby = "Treatment"`), is constant within each subset. JAMS drops it from that subset's model with a warning.
- **Nearly constant:** a covariate with, say, one discordant sample in a subset is worse than a constant one. It stays in the model and its estimate is unstable. Cross-tabulate covariates against the subsetting variable before running.

### 8.4 Small subsets

- **Model terms.** Every subset must support every model term. JAMS refuses a model with fewer than 2 residual degrees of freedom: for example 2 vs 2 samples plus the depth covariate leaves 1. The refusal names the formula and suggests dropping covariates.
- **No floor.** A parametric model has no p-value floor, unlike the rank tests, so a tiny subset can still produce small p-values. The volcano prints the 10-per-class advice on the page.
- **Fewer features.** With few samples, more features are absent or constant within the subset. They are reported as NA and left out of the denominator, and the median comparison may switch off.

### 8.5 Which features each function tests in a subset

| Function | Feature set across subsets |
|---|---|
| `plot_relabund_heatmap`, `plot_volcano` | one **global** feature set, filtered once over the whole object, then held fixed in every subset |
| `compare_within_subsets` | one global feature set, pinned as `featuresToKeep` (so `applyfilters`, `minl2fc` and `maxl2fc` stand down inside) |
| `plot_relabund_features` | filtered **within each subset**, so each subset can test a different set of features, with its own FDR family and median |

### 8.6 Continuous `compareby` with subsetting

- **The heatmap and `compare_within_subsets`** pass `compareby` to the subset selector, whose normality check (`shapiro.test`) can stop with an error on a subset with fewer than 3 samples or a constant variable. This is an existing limitation, not specific to MaAsLin 3.
- **The volcano** avoids it. Otherwise, dichotomise the variable first.
- **Dichotomisation thresholds** (`dichotomize_continuous_compareby_threshold`) are computed **once on the whole object**, before subsetting, so High and Low mean the same thing in every subset.

### 8.7 Subset, or adjust?

| Your question | Use | Why |
|---|---|---|
| "Does the treatment effect differ at each timepoint / in each site?" | `subsetby` | separate models, one per level |
| "What is the treatment effect, accounting for timepoint / site?" | `adjust_for` (+ subject random effect) | one model; uses all the data; more power |
| "Does the treatment effect *change* over time?" (an interaction) | not available through the JAMS plots | fit MaAsLin 3 directly with an interaction term. `maaslin_output_dir` keeps the exact inputs JAMS prepared, with key files for the names |

---

## 9. Reading the results

In `returnstats` (volcano, heatmap) and `run_maaslin3()$matstats`:

| Column | Meaning |
|---|---|
| `pval` | p-value of the model chosen with `maaslin_model` |
| `padj_fdr` (and the other `padj_*`) | JAMS's Benjamini–Hochberg over this comparison's tested features; NA for untestable and flagged features |
| `qval_maaslin` | MaAsLin 3's own q-value for the chosen model (over every term and both models) |
| `l2fc` | MaAsLin 3 coefficient in the JAMS sign convention (two classes, or slope); absent for the group test |
| `Class_where_increased` | the class the feature is higher in (two classes) |
| `coef_abundance`, `stderr_abundance`, `pval_abundance`, `qval_abundance_maaslin` | abundance model, with MaAsLin 3's own sign (relative to `Maaslin_reference`) |
| `coef_prevalence`, `pval_prevalence`, `qval_prevalence_maaslin` | prevalence model (log-odds) |
| `pval_joint`, `qval_joint_maaslin` | joint abundance-or-prevalence p-value |
| `null_hypothesis_abundance` | what the abundance coefficient was tested against (the median under median comparison) |
| `error_abundance`, `error_prevalence` | MaAsLin 3's fit warnings and notes |
| `maaslin_fit_flagged` | TRUE when MaAsLin 3 left the feature out of its own FDR correction (see below) |
| `N`, `N_not_zero` | samples in the model, and how many had the feature |
| `l2fc_geommean` | two classes only: the familiar JAMS log2 fold change (of geometric means by default, following `fun_for_l2fc`), for reference |
| `Maaslin_model`, `Maaslin_test`, `Maaslin_reference`, `Method` | provenance |

**Flagged fits, in short.** A fit MaAsLin 3 does not trust can return an absurdly small p-value: on MR50, p = 1.7 × 10⁻¹⁹ from a mixed model over 20 samples. JAMS handles such features as MaAsLin 3 does:

- the raw p-value stays visible;
- `padj_*` is NA and the feature is not counted in the correction;
- it is ranked last and never called significant.

Removing such a p-value can also lower the number of *other* hits. Benjamini–Hochberg works by rank, so one extreme p-value at the top lowers everyone else's bar. The slide deck `JAMS_MaAsLin3_FDR_rules.pptx` explains this with worked examples, and sets out the alternatives if your group prefers another rule. The default JAMS tests are not affected: they have no fits to flag.

---

## 10. Worked examples on MR50

```r
library(JAMS)
data(expvec_MR50)
expvec_MR50 <- stamp_filtering_thresholds(expvec_MR50)
SE    <- expvec_MR50$ConsolidatedGenomeBin
pheno <- as.data.frame(colData(SE), optional = TRUE)
```

**A within-mouse comparison that the default test cannot answer.** Vancomycin mice, Day 0 vs Day 15, 5 mice. The paired signed-rank test cannot go below p = 0.0625 with 5 pairs, so the default volcano refuses with a page explaining why. MaAsLin 3 fits a random intercept per mouse.

```r
s <- rownames(pheno)[pheno$Treatment == "vancomycin" & pheno$Timepoint %in% c("Day_0", "Day_15")]
pdf("vanco_D0_vs_D15.pdf", paper = "a4r")
plot_volcano(ExpObj = SE, glomby = "Species", compareby = "Timepoint", samplesToKeep = s,
             wilcox_paired_by = "Mouse_number", stats_method = "maaslin3")
dev.off()
```

**Treatment, pooling two timepoints, accounting for time and for the mouse.**

```r
s <- rownames(pheno)[pheno$Timepoint %in% c("Day_05", "Day_15") & pheno$Treatment %in% c("none", "vancomycin")]
pdf("none_vs_vanco_D5D15.pdf", paper = "a4r")
plot_relabund_heatmap(ExpObj = SE, glomby = "Species", compareby = "Treatment", splitcolsby = "Treatment",
                      samplesToKeep = s, wilcox_paired_by = "Mouse_number", adjust_for = "Timepoint",
                      stats_method = "maaslin3")
dev.off()
```

The log warns that Treatment is constant within every mouse (a between-subject design), as described in §5.3.

**Treatment at each timepoint (subsets, three arms, group test).** Day 0, before treatment, is the negative control: on MR50 it gives 0 features at FDR < 0.1, against 47, 29 and 28 at days 5, 15 and 56.

```r
pdf("treatment_by_timepoint.pdf", paper = "a4r")
plot_relabund_heatmap(ExpObj = SE, glomby = "Species", compareby = "Treatment", splitcolsby = "Treatment",
                      subsetby = "Timepoint", stats_method = "maaslin3")
dev.off()
```

**A time course within each arm (subsets that keep the repeated measures).**

```r
pdf("time_course_within_arms.pdf", paper = "a4r")
plot_volcano(ExpObj = SE, glomby = "Species", compareby = "Timepoint_days", subsetby = "Treatment",
             wilcox_paired_by = "Mouse_number", stats_method = "maaslin3", l2fc_threshold = 0.02)
dev.off()
```

A slope over days 0–56 is a crude summary of a perturbation followed by recovery. Read it as "net trend", or dichotomise the time variable instead.

**The numbers, for a methods table.**

```r
res <- run_maaslin3(ExpObj = SE, glomby = "Species", compareby = "Treatment",
                    samplesToKeep = rownames(pheno)[pheno$Timepoint == "Day_15"])
res$info$model_formula            # "~ group(Treatment) + log10(sequencing depth)"
sum(res$matstats$padj_fdr < 0.1, na.rm = TRUE)
```

---

## 11. Messages you will see, and what they mean

| Message (abridged) | Meaning | What to do |
|---|---|---|
| "… is constant within every group of … small_random_effects is deliberately NOT set" | Between-subject comparison with repeated samples | Expected. Rely mainly on the abundance model, or average to one sample per subject |
| "… averages fewer than 4 samples per group, so small_random_effects = TRUE is being set" | Within-subject design with few samples per subject | Expected; this is MaAsLin 3's recommendation |
| "every sample has its own value of …, so a random intercept for it would model nothing" | One sample per subject in these samples (often inside a subset) | Check your subsetting (§8.2) |
| "covariate … is constant across these samples and is being left out" | Covariate has one value in these samples | Usually a subsetting effect (§8.3) |
| "… fixed-effect parameters but only … samples, which leaves fewer than 2 residual degrees of freedom" | Too many terms for the samples | Drop covariates (or depth), or add samples |
| "only … feature(s) are being tested, fewer than 20, so median_comparison_abundance … is switched OFF" | Too few features for the compositionality correction | Fine for a short feature list; override via `maaslin_args` if you insist |
| "MaAsLin 3 left … feature(s) out of its own FDR correction …" | Flagged fits (§9) | Inspect `error_*` for features of interest; many flags mean the model is too ambitious |
| "… samples are being left out of the model because they carry a missing value …" | NA or `class_to_ignore` in a model term | Check the covariate's completeness (§5.2) |
| "MaAsLin 3 could not be run for … within …" | A subset or comparison could not be fitted (reason follows) | Usually too few samples; the rest of the output is unaffected |
| "the smallest class … has … sample(s) … advise at least 10" | Small classes | Interpret with caution |
| "the ‘nobars’ function has moved to the reformulas package" (R warning) | Comes from MaAsLin 3's code, via lme4 | Harmless; for the MaAsLin 3 maintainers |

In the log, a subject variable passed as `wilcox_paired_by` is named "pairing variable (wilcox_paired_by)", for example `Model: ~ Treatment + Timepoint + log10(sequencing depth) + (1 | pairing variable (wilcox_paired_by))`. The plot titles show its real name. With `run_maaslin3(random_effects = ...)`, the log shows the real name too.

---

## 12. Reporting it in a methods section

`res$info` (or the `Model:` line in every plot title) gives the exact formula. A template:

> Differential abundance was tested with MaAsLin 3 (version X; cite with `citation("maaslin3")` in R) through JAMS (version Y). Features were filtered with JAMS (*describe applyfilters / featcutoff*). Relative abundances (bases assigned to each feature over total bases sequenced) were passed to MaAsLin 3 without further normalisation and log2-transformed. MaAsLin 3 fitted an abundance model (linear, on samples where the feature was present) and a prevalence model (logistic) per feature, with *compareby* as the variable of interest, *covariates* and log10 sequencing depth as fixed-effect covariates, *and a random intercept per subject*. Abundance coefficients were tested against the median coefficient across features (MaAsLin 3's compositionality correction). P-values were adjusted with the Benjamini–Hochberg procedure across the features of each comparison. Fits that MaAsLin 3 flagged for fitting warnings or errors were excluded from the correction and not considered significant. The random seed was 2138.

Adjust it to what you actually ran: `maaslin_model`, whether depth was included, whether median comparison was on (it is off below 20 features), and how subsets were defined.
