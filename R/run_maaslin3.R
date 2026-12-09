#' run_maaslin3(ExpObj = NULL, glomby = NULL, compareby = NULL, adjust_for = NULL, random_effects = NULL, dichotomize_continuous_compareby_threshold = NULL, invertbinaryorder = FALSE, samplesToKeep = NULL, featuresToKeep = NULL, only_allow_CSBs = FALSE, applyfilters = "light", featcutoff = NULL, GenomeCompletenessCutoff = NULL, PPM_normalize_to_bases_sequenced = TRUE, ignoreunclassified = TRUE, class_to_ignore = "N_A", adjust_for_sequencing_depth = TRUE, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, fun_for_l2fc = "geom_mean", numthreads = 1, ...)
#'
#' Runs MaAsLin 3 (Nickols et al., the successor of MaAsLin 2) on a JAMS SummarizedExperiment object and returns the results both in the JAMS statistics layout (the same one calculate_matrix_stats, plot_relabund_heatmap and plot_volcano return) and in MaAsLin 3's own long layout, with every JAMS feature, sample, variable and class name restored.
#'
#' This is the entry point for a full multivariable model. plot_volcano accepts stats_method = "maaslin3" for the same engine with a figure on top.
#'
#' Everything upstream of the statistics is JAMS: object vetting, agglomeration (glomby), sample and feature selection, and, above all, filtration. Features are filtered exclusively by applyfilters, featcutoff and GenomeCompletenessCutoff through filter_experiment, exactly as in every JAMS plotting function. MaAsLin 3's own feature filters are always switched off, and any feature MaAsLin 3 declines to fit is still returned, with NA statistics, and is not counted in the multiple-testing correction.
#'
#' MaAsLin 3 is given unrounded relative abundance (BaseCounts over the total bases sequenced, in parts per million, without the rounding of the PPM assay), with normalization = "NONE" and transform = "LOG". It fits two models per feature: a linear model of log2 abundance where the feature is present, and a logistic model of presence. By default the abundance model is reported (maaslin_model).
#'
#' For a two-class compareby, the reference class is the alphabetically second one, so that a positive l2fc means the feature is higher in the alphabetically first class, as everywhere else in JAMS; invertbinaryorder flips it. A compareby with more than two classes is tested as a whole with MaAsLin 3's group test (an ANOVA-like test returning one p-value per feature and no coefficient). A continuous compareby is entered as a numeric slope, unless dichotomize_continuous_compareby_threshold turns it into High and Low groups as in plot_Ordination, plot_relabund_heatmap and plot_volcano.
#'
#' The padj_ columns are recomputed by JAMS over the comparison variable only, one p-value per feature. MaAsLin 3's own q-value, which is corrected over every association it fitted including those of the covariates, is kept as qval_maaslin.
#'
#' Fits MaAsLin 3 does not trust. MaAsLin 3 records fitting warnings and errors (for instance a mixed model that failed to converge, or too few samples per random-effect group) in its error column, and leaves those p-values out of its own FDR correction, giving them no q-value. JAMS mirrors this exactly: such a feature keeps its raw pval and every MaAsLin 3 column, but gets NA in every padj_ column and is not counted in the multiple-testing denominator; the logical column maaslin_fit_flagged marks it; it is sorted after every unflagged feature; and the JAMS plots never call it significant (grey on a volcano, never selected by showonlypbelow in a heatmap or feature plot). Informational notes in the error column on fits that MaAsLin 3 does keep in its correction (such as warn_prevalence's) do not flag a feature. Read the error_abundance and error_prevalence columns before trusting any flagged association.
#'
#' MaAsLin 3 is an optional dependency (Bioconductor, R 4.4 or later): install it with BiocManager::install("maaslin3").
#'
#' @param ExpObj JAMS-style SummarizedExperiment object.
#' @param glomby String giving the taxonomic level at which to agglomerate counts. Default is NULL (no agglomeration).
#' @param compareby String naming the metadata variable of interest. Mandatory.
#' @param adjust_for Optional vector of metadata variable names entered as fixed-effect covariates. Each is treated as continuous if its values can be read as numbers, take more than two distinct values and phenolabels does not declare it otherwise; otherwise as categorical, with the alphabetically first class as reference. Default is NULL.
#' @param random_effects Optional vector of metadata variable names entered as random intercepts, for example a subject identifier in a longitudinal design. When a random-effect variable averages fewer than 4 samples per group (pairs, for instance) small_random_effects = TRUE is set, as the MaAsLin 3 authors recommend. The plot_volcano argument wilcox_paired_by is accepted as an alias. Default is NULL.
#' @param dichotomize_continuous_compareby_threshold NULL (default: a continuous compareby is entered as a numeric slope), FALSE (treat each distinct numeric value as its own class), a single number, the name of a function such as "median", or a function returning one number (split into High, at or above the threshold, and Low).
#' @param invertbinaryorder Requires a logical value. If TRUE, the sign of l2fc is reversed for a two-class compareby. The coef_abundance and coef_prevalence columns always carry MaAsLin 3's own sign, relative to the class named in Maaslin_reference. Default is FALSE.
#' @param samplesToKeep Vector of sample names to keep. Default is NULL (all samples).
#' @param featuresToKeep Vector of feature names to keep, in the post-agglomeration namespace when glomby is set. As in the plotting functions, naming features sets applyfilters to NULL. Note that testing few features also makes MaAsLin 3's median comparison unstable; below 20 features it is switched off. Default is NULL.
#' @param only_allow_CSBs Requires a logical value. If TRUE, restricts a ConsolidatedGenomeBin object to Consolidated Species Bins. Default is FALSE.
#' @param applyfilters Filtration preset: "light" (default), "moderate", "stringent", "auto", or NULL.
#' @param featcutoff Numeric vector of length 2 (minimum PPM, percentage of samples reaching it). Default is NULL, deferring to applyfilters.
#' @param GenomeCompletenessCutoff Numeric vector of length 2 (minimum completeness, percentage of samples reaching it), taxonomic objects only. Default is NULL, deferring to applyfilters.
#' @param PPM_normalize_to_bases_sequenced Requires a logical value. If TRUE (default), relative abundance is computed against the total bases sequenced (TotalBasesSequenced) rather than against the bases assigned within the analysis.
#' @param ignoreunclassified Requires a logical value. If TRUE (default), the wholly unclassified feature is left out, as in plot_volcano.
#' @param class_to_ignore Values treated as missing in compareby, adjust_for and random_effects; samples carrying them are left out of the model and counted in the log. Default is "N_A".
#' @param adjust_for_sequencing_depth Requires a logical value. If TRUE (default), log10 of metadata(ExpObj)$TotalBasesSequenced is added as a covariate, as MaAsLin 3 recommends because sequencing depth drives detection and therefore the prevalence model. For JAMS16 amplicon objects this is the number of reads rather than bases, which serves equally well.
#' @param maaslin_model Which MaAsLin 3 model supplies the pval column: "abundance" (default), "prevalence" or "joint". All three are always returned in their own columns. Under "joint" the l2fc column is the abundance coefficient, so a feature associated only through its prevalence, with no abundance coefficient, carries an NA l2fc.
#' @param maaslin_args Named list of further arguments for maaslin3::maaslin3(), for example list(median_comparison_abundance = FALSE, standardize = TRUE). Arguments that filter features, that set the model terms, or that set the normalization are refused with a warning naming them. One JAMS setting is also accepted here: seed (default 2138), the random seed set immediately before the MaAsLin 3 call, because MaAsLin 3's median comparison draws random numbers and would otherwise give slightly different abundance p-values on every run; NULL leaves the generator alone. Your own random number state is restored afterwards.
#' @param maaslin_output_dir If NULL (default), MaAsLin 3 writes to a temporary folder which is deleted afterwards. Otherwise its files are kept there, together with JAMS key files mapping its placeholder codes back to feature, sample, variable and class names.
#' @param fun_for_l2fc Function used for the reference-only l2fc_geommean column (the Mann-Whitney-Wilcoxon-style fold change), "geom_mean" by default.
#' @param numthreads Number of threads, passed to MaAsLin 3 where the installed version takes a cores argument. Newer versions parallelise through mirai daemons, which JAMS leaves to the user. Default is 1.
#' @param ... wilcox_paired_by is accepted as an alias of random_effects. Anything else is named in a warning and ignored.
#' @return A list with matstats (JAMS layout, one row per feature, sorted by pval; see Details of calculate_matrix_stats), results (MaAsLin 3's full results for every term and both models, JAMS names restored), and info (version, model formula, samples and group sizes used, settings).
#' @export

run_maaslin3 <- function(ExpObj = NULL, glomby = NULL, compareby = NULL, adjust_for = NULL, random_effects = NULL, dichotomize_continuous_compareby_threshold = NULL, invertbinaryorder = FALSE, samplesToKeep = NULL, featuresToKeep = NULL, only_allow_CSBs = FALSE, applyfilters = "light", featcutoff = NULL, GenomeCompletenessCutoff = NULL, PPM_normalize_to_bases_sequenced = TRUE, ignoreunclassified = TRUE, class_to_ignore = "N_A", adjust_for_sequencing_depth = TRUE, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, fun_for_l2fc = "geom_mean", numthreads = 1, ...){

    #Fail before any expensive work if the engine cannot run
    if (!requireNamespace("maaslin3", quietly = TRUE)){
        stop("MaAsLin 3 is not installed. It is an optional JAMS dependency from Bioconductor, and needs R 4.4 or later. Install it with BiocManager::install(\"maaslin3\") and try again.", call. = FALSE)
    }

    dots <- list(...)
    dotnames <- names(dots)
    if (is.null(dotnames)){
        dotnames <- character(0)
    }
    if ("wilcox_paired_by" %in% dotnames){
        if (!is.null(dots$wilcox_paired_by)){
            flog.warn(paste0("run_maaslin3: wilcox_paired_by = \"", dots$wilcox_paired_by, "\" was passed. MaAsLin 3 has no paired test; the pairing variable is being entered as a random intercept, i.e. added to random_effects."))
            random_effects <- unique(c(random_effects, as.character(dots$wilcox_paired_by)))
        }
        dotnames <- setdiff(dotnames, "wilcox_paired_by")
    }
    dotnames <- dotnames[nzchar(dotnames)]
    if (length(dotnames) > 0){
        flog.warn(paste0("run_maaslin3: the following argument(s) are not used and are being IGNORED: ", paste0(dotnames, collapse = ", "), "."))
    }

    if (as.character(class(ExpObj)[1]) != "SummarizedExperiment"){
        stop("run_maaslin3 can only take a SummarizedExperiment object as input.")
    }
    if (!(is.character(compareby) && (length(compareby) == 1) && !is.na(compareby))){
        stop("compareby must be the name of a single metadata variable.")
    }
    adjust_for <- unique(as.character(adjust_for))
    random_effects <- unique(as.character(random_effects))
    clash <- intersect(c(adjust_for, random_effects), compareby)
    if (length(clash) > 0){
        stop(paste0("The comparison variable \"", compareby, "\" cannot also appear in adjust_for or random_effects."))
    }
    wanted_vars <- c(compareby, adjust_for, random_effects)
    absent_vars <- setdiff(wanted_vars, colnames(colData(ExpObj)))
    if (length(absent_vars) > 0){
        stop(paste0("The following variable(s) are not in the metadata of ExpObj: ", paste0(absent_vars, collapse = ", "), ". Variables available are: ", paste0(colnames(colData(ExpObj)), collapse = ", "), "."))
    }

    #Same dichotomization vetting as plot_Ordination, plot_relabund_heatmap and plot_volcano
    dichot_spec <- dichotomize_continuous_compareby_threshold
    treat_compareby_as_is <- isFALSE(dichot_spec)
    if (treat_compareby_as_is){
        dichot_spec <- NULL
    }
    if (!is.null(dichot_spec)){
        if (is.character(dichot_spec) && (length(dichot_spec) == 1) && !is.na(dichot_spec) && can_be_made_numeric(dichot_spec)){
            dichot_spec <- as.numeric(dichot_spec)
        }
        if (!(is.function(dichot_spec) || (is.numeric(dichot_spec) && (length(dichot_spec) == 1) && is.finite(dichot_spec)) || (is.character(dichot_spec) && (length(dichot_spec) == 1) && !is.na(dichot_spec)))){
            stop("dichotomize_continuous_compareby_threshold must be NULL, FALSE, a single number, the name of a function such as \"median\", or a function returning a single number.")
        }
    }

    obj <- ExpObjVetting(ExpObj = ExpObj, samplesToKeep = samplesToKeep, featuresToKeep = featuresToKeep, only_allow_CSBs = only_allow_CSBs, glomby = glomby, variables_to_fix = wanted_vars, class_to_ignore = class_to_ignore)
    analysis <- metadata(obj)$analysis

    #### Decide what kind of variable compareby is, once, on the whole vetted object ####
    cb_vals <- as.character(colData(obj)[[compareby]])
    cb_usable <- cb_vals[!is.na(cb_vals) & !(cb_vals %in% class_to_ignore)]
    if (length(cb_usable) < 3){
        stop(paste0("Comparison variable \"", compareby, "\" has only ", length(cb_usable), " usable value(s) among the samples selected."))
    }
    cb_is_numeric <- can_be_made_numeric(cb_usable)
    cb_n_distinct <- if (cb_is_numeric) length(unique(as.numeric(cb_usable))) else length(unique(cb_usable))
    cb_declared_type <- NA_character_
    pl <- metadata(obj)$phenolabels
    if (!is.null(pl) && all(c("Var_label", "Var_type") %in% colnames(pl)) && (compareby %in% pl$Var_label)){
        cb_declared_type <- as.character(pl$Var_type[match(compareby, pl$Var_label)])
    }
    cb_is_continuous <- cb_is_numeric && (cb_n_distinct > 2) && (is.na(cb_declared_type) || (cb_declared_type == "continuous"))

    compareby_type <- if (cb_is_continuous) "continuous" else "categorical"
    compareby_col <- compareby
    dichot_msg <- NULL
    if (cb_is_continuous && treat_compareby_as_is){
        compareby_type <- "categorical"
        flog.info(paste0("Comparison variable \"", compareby, "\" looks continuous, but dichotomize_continuous_compareby_threshold = FALSE, so each of its ", cb_n_distinct, " distinct values will be treated as a separate class (ordered as text)."))
    } else if (cb_is_continuous && !is.null(dichot_spec)){
        cb_num <- as.numeric(cb_usable)
        thrinfo <- if (is.numeric(dichot_spec)) resolve_dichotomization_threshold(x = cb_num, threshold = dichot_spec) else resolve_dichotomization_threshold(x = cb_num, threshold = NULL, func_for_threshold = dichot_spec)
        dichot_vals <- dichotomize_variable_in_md(md = data.frame(cbvar = cb_vals, stringsAsFactors = FALSE), column_to_dichotomize = "cbvar", threshold = thrinfo$threshold, class_to_ignore = class_to_ignore, high_label = "High", low_label = "Low")
        compareby_col <- paste0(compareby, "_dichotomized")
        colData(obj)[[compareby_col]] <- dichot_vals
        compareby_type <- "categorical"
        dichot_msg <- paste0(compareby, " dichotomized at ", thrinfo$description, ": High >= ", thrinfo$formatted_threshold, " (n=", sum(dichot_vals == "High"), "); Low < ", thrinfo$formatted_threshold, " (n=", sum(dichot_vals == "Low"), ")")
        flog.info(dichot_msg)
    } else if (cb_is_continuous){
        flog.info(paste0("Comparison variable \"", compareby, "\" holds continuous data (", cb_n_distinct, " distinct numeric values) and will be entered as a numeric slope: the coefficient is the change in log2 abundance per unit of \"", compareby, "\". To compare High against Low groups instead, set dichotomize_continuous_compareby_threshold."))
    } else if (!is.null(dichot_spec)){
        flog.info(paste0("Comparison variable \"", compareby, "\" is categorical; ignoring dichotomize_continuous_compareby_threshold."))
    }

    #### Filtration: JAMS's, and only JAMS's ####
    if (!is.null(featuresToKeep)){
        applyfilters <- NULL
    }
    presetlist <- declare_filtering_presets(SEobj = obj, glomby = glomby, applyfilters = applyfilters, featcutoff = featcutoff, GenomeCompletenessCutoff = GenomeCompletenessCutoff, is16S = ("asv2lkt" %in% names(metadata(obj))), PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced)
    taxonomic_spaces <- c("LKT", "Contig_LKT", "ConsolidatedGenomeBin", "MB2bin", "16S")
    gcc <- if (analysis %in% taxonomic_spaces) presetlist$GenomeCompletenessCutoff else NULL
    currobj <- filter_experiment(SEobj = obj, featcutoff = presetlist$featcutoff, samplesToKeep = NULL, featuresToKeep = NULL, normalization = "relabund", PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced, only_allow_CSBs = FALSE, GenomeCompletenessCutoff = gcc, discard_SDoverMean_below = NULL)
    flog.info(paste0("run_maaslin3: ", nrow(currobj), " feature(s) of ", nrow(obj), " pass JAMS filtration (", paste0(presetlist$filtermsg, collapse = " | "), ")."))

    countmat <- get_unrounded_PPM_matrix(SEobj = currobj, PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced)
    if (ignoreunclassified){
        dunno <- c(paste(analysis, "none", sep = "_"), "LKT__d__Unclassified", "LKT__Unclassified", "hypothetical protein", "putative protein")
        countmat <- countmat[!(rownames(countmat) %in% dunno), , drop = FALSE]
    }
    if (nrow(countmat) < 1){
        stop("No features remain after filtration. Relax applyfilters, featcutoff or GenomeCompletenessCutoff.")
    }

    md <- data.frame(row.names = colnames(currobj))
    for (v in unique(c(compareby_col, adjust_for, random_effects))){
        md[[v]] <- as.character(colData(currobj)[[v]])
    }
    depth <- if (isTRUE(adjust_for_sequencing_depth)) get_sequencing_depth(SEobj = currobj) else NULL

    term_labels <- setNames(unique(c(compareby_col, adjust_for, random_effects)), unique(c(compareby_col, adjust_for, random_effects)))
    mres <- maaslin3_matrix_stats(countmatrix = countmat, metadata_df = md, compareby = compareby_col, adjust_for = adjust_for, random_effects = random_effects, term_labels = term_labels, compareby_type = compareby_type, phenolabels = pl, depth = depth, invertbinaryorder = invertbinaryorder, maaslin_model = maaslin_model, fun_for_l2fc = fun_for_l2fc, maaslin_args = maaslin_args, maaslin_output_dir = maaslin_output_dir, numthreads = numthreads, class_to_ignore = class_to_ignore)

    info <- mres$info
    info$filtration <- presetlist$filtermsg
    info$dichotomization <- dichot_msg
    info$analysis <- if (is.null(glomby)) analysis else glomby
    results <- info$results
    info$results <- NULL

    flog.info(paste0("run_maaslin3: ", sum(mres$matstats$pval <= 0.05, na.rm = TRUE), " of ", nrow(mres$matstats), " feature(s) have ", maaslin_model, " p <= 0.05, and ", sum(mres$matstats$padj_fdr <= 0.1, na.rm = TRUE), " have FDR-adjusted p <= 0.1, for \"", compareby_col, "\" (model ", info$model_formula, ")."))

    return(list(matstats = mres$matstats, results = results, info = info))
}
