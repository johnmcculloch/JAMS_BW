#' maaslin3_matrix_stats(countmatrix = NULL, metadata_df = NULL, compareby = NULL, adjust_for = NULL, random_effects = NULL, term_labels = NULL, compareby_type = "auto", phenolabels = NULL, depth = NULL, invertbinaryorder = FALSE, maaslin_model = "abundance", fun_for_l2fc = "geom_mean", maaslin_args = list(), maaslin_output_dir = NULL, numthreads = 1, class_to_ignore = "N_A", min_features_for_median_comparison = 20, seed = 2138)
#'
#' Internal engine behind stattype = "maaslin3" in calculate_matrix_stats, and behind run_maaslin3. It runs MaAsLin 3 on a feature-by-sample matrix and hands back a data frame obeying the calculate_matrix_stats contract (one row per input feature, every input feature present, rownames = feature names, sorted by ascending pval, pval plus one padj_<method> column per p.adjust method), together with the full MaAsLin 3 results.
#'
#' Design decisions, all deliberate (see MAASLIN_INTEGRATION_EVALUATION.md):
#' (1) Filtration belongs to JAMS (applyfilters / filter_experiment) and to nothing else, so MaAsLin 3 is always run with min_abundance, min_prevalence and min_variance at zero, and any feature MaAsLin 3 still declines to fit (for instance one that is constant) is put back as a row of NA statistics rather than vanishing.
#' (2) The input is expected to be unrounded relative abundance (unrounded PPM, see get_unrounded_PPM_matrix), so MaAsLin 3 runs with normalization = "NONE" and transform = "LOG". Rounded PPM would turn real sub-0.5 PPM signal into zeros, which the prevalence model reads as absence.
#' (3) Direction follows JAMS, not MaAsLin: for a two-class comparison the reference level is the alphabetically SECOND class, so that a positive coefficient (l2fc) means higher in the alphabetically first class, exactly as the Mann-Whitney-Wilcoxon path of calculate_matrix_stats reports it. invertbinaryorder flips it.
#' (4) The padj_ columns are recomputed by adjust_pvalues() over the comparison variable only, one p-value per feature, with untestable features excluded from the denominator. MaAsLin 3's own q-value, which is corrected over every association it fitted (covariates, and both models, included), is kept alongside as qval_maaslin for reconciliation with a standalone MaAsLin 3 run.
#' (5) Feature names, sample names, variable names and class labels are all replaced by plain placeholder codes before MaAsLin 3 sees them, and mapped back afterwards, because MaAsLin 3 builds model formulas from them.
#' (6) Metadata in JAMS is all character. Whether a term is continuous is decided exactly as elsewhere in JAMS: it must be readable as numbers, take more than two distinct values, and not be declared otherwise in phenolabels.
#' (8) Fits MaAsLin 3 flags as unreliable are treated exactly as MaAsLin 3 treats them. MaAsLin 3 records fitting warnings and errors in its error column and leaves those p-values out of its own FDR correction, giving them no q-value. Here a feature that has a p-value but no MaAsLin 3 q-value for the chosen model (MaAsLin 3's own decision, not merely a non-empty error column, which also carries informational notes such as warn_prevalence's on fits it keeps) keeps its raw pval (and every MaAsLin 3 column) but gets NA in every padj_ column and is not counted in the denominator; maaslin_fit_flagged marks it; it is sorted after every unflagged feature, so that it cannot head a top-n heatmap or feature plot; and the JAMS plots never call it significant (grey on a volcano, never selected by showonlypbelow).
#' (7) MaAsLin 3's median comparison (median_comparison_abundance, on by default) draws random numbers, so its abundance p-values differ slightly from run to run unless the random number generator is seeded; the MaAsLin 3 tutorial itself calls set.seed() first. JAMS seeds it (seed, default 2138, the same seed plot_volcano uses; a seed element in maaslin_args overrides it, and NULL leaves the generator alone) immediately before each MaAsLin 3 call, and restores the caller's random number state afterwards. Parallel workers started through mirai daemons have their own generators and are not covered.
#'
#' @keywords internal
#' @noRd

maaslin3_matrix_stats <- function(countmatrix = NULL, metadata_df = NULL, compareby = NULL, adjust_for = NULL, random_effects = NULL, term_labels = NULL, compareby_type = "auto", phenolabels = NULL, depth = NULL, invertbinaryorder = FALSE, maaslin_model = "abundance", fun_for_l2fc = "geom_mean", maaslin_args = list(), maaslin_output_dir = NULL, numthreads = 1, class_to_ignore = "N_A", min_features_for_median_comparison = 20, seed = 2138){

    ####################################################################
    #### Is MaAsLin 3 available at all                             ####
    ####################################################################
    if (!requireNamespace("maaslin3", quietly = TRUE)){
        stop("MaAsLin 3 is not installed. It is an optional JAMS dependency from Bioconductor, and needs R 4.4 or later. Install it with BiocManager::install(\"maaslin3\") and try again.", call. = FALSE)
    }
    maaslin_version <- as.character(utils::packageVersion("maaslin3"))
    maaslin_formals <- names(formals(maaslin3::maaslin3))
    if (!all(c("input_data", "input_metadata", "output", "formula") %in% maaslin_formals)){
        stop(paste0("The installed maaslin3 (version ", maaslin_version, ") does not accept a formula argument, which JAMS relies on to specify the model unambiguously. Please update it with BiocManager::install(\"maaslin3\")."), call. = FALSE)
    }

    ####################################################################
    #### Vet the arguments                                          ####
    ####################################################################
    if (!(is.matrix(countmatrix) && is.numeric(countmatrix))){
        stop("countmatrix must be a numeric matrix with features as rows and samples as columns.")
    }
    if (is.null(rownames(countmatrix)) || is.null(colnames(countmatrix))){
        stop("countmatrix must have feature names as rownames and sample names as colnames.")
    }
    if (anyDuplicated(rownames(countmatrix)) || anyDuplicated(colnames(countmatrix))){
        stop("countmatrix has duplicated feature or sample names. Every result is matched back by name, so names must be unique.")
    }
    if (nrow(countmatrix) < 1){
        stop("countmatrix has no features.")
    }
    if (any(!is.finite(countmatrix))){
        stop("countmatrix contains NA, NaN or infinite values, which MaAsLin 3 cannot model.")
    }
    if (any(countmatrix < 0)){
        stop("countmatrix contains negative values. MaAsLin 3 is run here on relative abundances, in which zero means absent; a CLR or other log-ratio matrix cannot be used, because MaAsLin 3's prevalence model would read every value at or below zero as an absence and its abundance model would discard them.")
    }
    if (!is.data.frame(metadata_df) || is.null(rownames(metadata_df))){
        stop("metadata_df must be a data frame whose rownames are the sample names.")
    }
    if (!(is.character(compareby) && (length(compareby) == 1) && (compareby %in% colnames(metadata_df)))){
        stop("compareby must be the name of a single column of metadata_df.")
    }
    adjust_for <- unique(as.character(adjust_for))
    random_effects <- unique(as.character(random_effects))
    absent_terms <- setdiff(c(adjust_for, random_effects), colnames(metadata_df))
    if (length(absent_terms) > 0){
        stop(paste0("The following model term(s) are not columns of metadata_df: ", paste0(absent_terms, collapse = ", "), "."))
    }
    all_terms <- c(compareby, adjust_for, random_effects)
    if (anyDuplicated(all_terms)){
        stop(paste0("A variable cannot appear more than once in the model (as the comparison variable, a covariate in adjust_for, or a random effect). Duplicated: ", paste0(unique(all_terms[duplicated(all_terms)]), collapse = ", "), "."))
    }
    if (!(length(compareby_type) == 1) || !(compareby_type %in% c("auto", "categorical", "continuous"))){
        stop("compareby_type must be \"auto\", \"categorical\" or \"continuous\".")
    }
    if (!(length(maaslin_model) == 1) || !(maaslin_model %in% c("abundance", "prevalence", "joint"))){
        stop("maaslin_model must be \"abundance\", \"prevalence\" or \"joint\".")
    }
    if (is.null(maaslin_args)){
        maaslin_args <- list()
    }
    if (!is.list(maaslin_args)){
        stop("maaslin_args must be a named list, for example list(standardize = TRUE).")
    }
    if ((length(maaslin_args) > 0) && (is.null(names(maaslin_args)) || any(!nzchar(names(maaslin_args))))){
        stop("Every element of maaslin_args must be named, for example list(standardize = TRUE).")
    }
    #A seed passed through maaslin_args is a JAMS setting, not a maaslin3 argument
    if ("seed" %in% names(maaslin_args)){
        seed <- maaslin_args$seed
        maaslin_args$seed <- NULL
    }
    if (!is.null(seed) && !(is.numeric(seed) && (length(seed) == 1) && is.finite(seed))){
        stop("seed must be NULL or a single number.")
    }
    if (!(fun_for_l2fc %in% c("geom_mean", "sum", "mean", "median"))){
        stop("fun_for_l2fc must be one of \"geom_mean\", \"sum\", \"mean\" or \"median\".")
    }
    invertbinaryorder <- isTRUE(suppressWarnings(as.logical(invertbinaryorder))[1])
    numthreads <- suppressWarnings(as.integer(numthreads)[1])
    if (is.na(numthreads) || (numthreads < 1)){
        numthreads <- 1L
    }

    label_of <- function(v){
        if (!is.null(term_labels) && !is.null(names(term_labels)) && (v %in% names(term_labels))){
            return(as.character(term_labels[[v]]))
        }
        return(v)
    }
    cb_label <- label_of(compareby)

    ####################################################################
    #### Samples: drop anything MaAsLin 3 would drop silently       ####
    ####################################################################
    #MaAsLin 3 removes samples with a missing value in any model term without saying so in
    #the results, which would leave every group size and n reported by JAMS describing a
    #different set of samples from the one actually tested. Do it here, out loud.
    samples <- colnames(countmatrix)
    missing_md <- setdiff(samples, rownames(metadata_df))
    if (length(missing_md) > 0){
        stop(paste0(length(missing_md), " sample(s) of the counts matrix have no row in the metadata, for example ", paste0(utils::head(missing_md, 5), collapse = ", "), "."))
    }
    md <- data.frame(row.names = samples)
    for (v in all_terms){
        md[[v]] <- as.character(metadata_df[samples, v])
    }
    usable <- rep(TRUE, length(samples))
    dropmsgs <- character(0)
    for (v in all_terms){
        bad <- (is.na(md[[v]]) | !nzchar(trimws(md[[v]])) | (md[[v]] %in% class_to_ignore))
        if (any(bad & usable)){
            dropmsgs <- c(dropmsgs, paste0(sum(bad & usable), " for \"", label_of(v), "\""))
        }
        usable <- (usable & !bad)
    }
    dvals <- NULL
    if (!is.null(depth)){
        if (is.null(names(depth))){
            stop("depth must be a numeric vector named by sample.")
        }
        dvals <- suppressWarnings(as.numeric(depth[samples]))
        baddepth <- (is.na(dvals) | !is.finite(dvals) | (dvals <= 0))
        if (any(baddepth & usable)){
            dropmsgs <- c(dropmsgs, paste0(sum(baddepth & usable), " with no usable (positive) sequencing depth"))
        }
        usable <- (usable & !baddepth)
    }
    n_dropped <- sum(!usable)
    if (n_dropped > 0){
        flog.warn(paste0("MaAsLin 3: ", n_dropped, " of ", length(samples), " sample(s) are being left out of the model because they carry a missing value, or a class_to_ignore value (", paste0(class_to_ignore, collapse = ", "), "), in one of its terms: ", paste0(dropmsgs, collapse = "; "), ". Left in, MaAsLin 3 would drop them without saying so, and the group sizes reported would not be the ones tested."))
    }
    samples <- samples[usable]
    md <- md[usable, , drop = FALSE]
    if (!is.null(dvals)){
        dvals <- dvals[usable]
    }
    countmatrix <- countmatrix[ , samples, drop = FALSE]
    if (length(samples) < 3){
        stop(paste0("Only ", length(samples), " sample(s) remain with complete values for every model term, which is too few to fit any model."))
    }

    #Rounded PPM (or raw integer counts) turns real low-abundance signal into zeros, which
    #the prevalence model then reads as absence. Say so, rather than refuse: the caller may know.
    if ((max(countmatrix) > 1) && all(countmatrix == round(countmatrix))){
        flog.info("MaAsLin 3: every value in the matrix handed in is a whole number. If this is rounded PPM, features below 0.5 PPM have been turned into zeros, which MaAsLin 3's prevalence model reads as absences. JAMS callers pass unrounded relative abundance for this reason (see get_unrounded_PPM_matrix).")
    }

    ####################################################################
    #### Type every term, and replace every name with a safe code  ####
    ####################################################################
    declared_type <- function(v){
        lab <- label_of(v)
        if (!is.null(phenolabels) && all(c("Var_label", "Var_type") %in% colnames(phenolabels)) && (lab %in% phenolabels$Var_label)){
            return(as.character(phenolabels$Var_type[match(lab, phenolabels$Var_label)]))
        }
        return(NA_character_)
    }
    #Same rule as plot_relabund_heatmap, plot_Ordination and plot_volcano use for compareby
    is_continuous_term <- function(vals = NULL, v = NULL){
        if (!can_be_made_numeric(vals)){
            return(FALSE)
        }
        ndist <- length(unique(as.numeric(vals)))
        dt <- declared_type(v)
        return((ndist > 2) && (is.na(dt) || (dt == "continuous")))
    }

    sample_codes <- sprintf("S%06d", seq_along(samples))
    feat_codes <- sprintf("F%07d", seq_len(nrow(countmatrix)))
    mmd <- data.frame(row.names = sample_codes)
    term_map <- character(0)
    level_maps <- list()
    model_terms <- character(0)
    readable_terms <- character(0)

    #### The comparison variable ####
    cbvals <- md[[compareby]]
    if (compareby_type == "auto"){
        cb_cont <- is_continuous_term(vals = cbvals, v = compareby)
    } else if (compareby_type == "continuous"){
        if (!can_be_made_numeric(cbvals)){
            stop(paste0("Comparison variable \"", cb_label, "\" was declared continuous, but not all of its values can be read as numbers."))
        }
        cb_cont <- TRUE
    } else {
        cb_cont <- FALSE
    }

    discretenames <- NULL
    group_sizes <- NULL
    reference_class <- NA_character_
    tested_class <- NA_character_
    if (cb_cont){
        test_kind <- "continuous"
        cbnum <- as.numeric(cbvals)
        if (length(unique(cbnum)) < 2){
            stop(paste0("Comparison variable \"", cb_label, "\" is constant across these samples, so it cannot be associated with anything."))
        }
        mmd$JAMSvar <- cbnum
        model_terms <- c(model_terms, "JAMSvar")
        readable_terms <- c(readable_terms, cb_label)
    } else {
        discretenames <- sort(unique(cbvals))
        if (length(discretenames) < 2){
            stop(paste0("Comparison variable \"", cb_label, "\" has ", length(discretenames), " usable class(es) among these samples, and at least two are needed."))
        }
        group_sizes <- table(factor(cbvals, levels = discretenames))
        if (any(group_sizes < 2)){
            stop(paste0("Every class of \"", cb_label, "\" needs at least 2 samples for a model to estimate a difference. Classes here: ", paste0(names(group_sizes), " (n = ", as.integer(group_sizes), ")", collapse = ", "), "."))
        }
        cb_codes <- sprintf("L%02d", seq_along(discretenames))
        names(cb_codes) <- discretenames
        level_maps[["JAMSvar"]] <- setNames(discretenames, cb_codes)
        if (length(discretenames) == 2){
            test_kind <- "binary"
            #The reference is the SECOND class alphabetically, so that a positive coefficient
            #means higher in the FIRST, which is the JAMS convention for l2fc.
            reference_class <- discretenames[2]
            tested_class <- discretenames[1]
            mmd$JAMSvar <- factor(unname(cb_codes[cbvals]), levels = unname(cb_codes[c(2, 1)]))
            model_terms <- c(model_terms, "JAMSvar")
            readable_terms <- c(readable_terms, cb_label)
        } else {
            test_kind <- "group"
            mmd$JAMSvar <- factor(unname(cb_codes[cbvals]), levels = unname(cb_codes))
            model_terms <- c(model_terms, "group(JAMSvar)")
            readable_terms <- c(readable_terms, paste0("group(", cb_label, ")"))
        }
        if (min(group_sizes) < 10){
            flog.info(paste0("MaAsLin 3: the smallest class of \"", cb_label, "\" has ", min(group_sizes), " sample(s). The MaAsLin 3 authors advise at least 10 observations per category before trusting a significant abundance association with a categorical variable."))
        }
    }
    term_map[["JAMSvar"]] <- cb_label

    #### Covariates ####
    covariates_used <- character(0)
    for (i in seq_along(adjust_for)){
        v <- adjust_for[i]
        code <- paste0("JAMScov", i)
        vals <- md[[v]]
        if (is_continuous_term(vals = vals, v = v)){
            numvals <- as.numeric(vals)
            if (length(unique(numvals)) < 2){
                flog.warn(paste0("MaAsLin 3: covariate \"", label_of(v), "\" is constant across these samples and is being left out of the model, since it can explain nothing."))
                next
            }
            mmd[[code]] <- numvals
            covkind <- "continuous"
        } else {
            lv <- sort(unique(vals))
            if (length(lv) < 2){
                flog.warn(paste0("MaAsLin 3: covariate \"", label_of(v), "\" takes a single value (\"", lv[1], "\") across these samples and is being left out of the model, since it can explain nothing."))
                next
            }
            lcodes <- sprintf("L%02d", seq_along(lv))
            names(lcodes) <- lv
            level_maps[[code]] <- setNames(lv, lcodes)
            mmd[[code]] <- factor(unname(lcodes[vals]), levels = unname(lcodes))
            covkind <- paste0("categorical, ", length(lv), " levels, reference \"", lv[1], "\"")
        }
        term_map[[code]] <- label_of(v)
        model_terms <- c(model_terms, code)
        readable_terms <- c(readable_terms, label_of(v))
        covariates_used <- c(covariates_used, paste0(label_of(v), " (", covkind, ")"))
    }

    #### Sequencing depth ####
    depth_used <- FALSE
    if (!is.null(dvals)){
        ldep <- log10(dvals)
        if (length(unique(ldep)) < 2){
            flog.warn("MaAsLin 3: sequencing depth is identical in every sample, so it cannot be used as a covariate and is being left out.")
        } else {
            mmd$JAMSdepth <- ldep
            term_map[["JAMSdepth"]] <- "log10(sequencing depth)"
            model_terms <- c(model_terms, "JAMSdepth")
            readable_terms <- c(readable_terms, "log10(sequencing depth)")
            depth_used <- TRUE
        }
    }

    #### Random effects ####
    random_terms <- character(0)
    small_groups <- FALSE
    for (i in seq_along(random_effects)){
        v <- random_effects[i]
        code <- paste0("JAMSrand", i)
        vals <- md[[v]]
        nlev <- length(unique(vals))
        if (nlev >= length(vals)){
            flog.warn(paste0("MaAsLin 3: every sample has its own value of \"", label_of(v), "\", so a random intercept for it would model nothing. It is being left out of the model."))
            next
        }
        #Coded like every other level, because with small_random_effects = TRUE MaAsLin 3 turns
        #these into fixed-effect dummies whose names are pasted from the level labels.
        rlv <- sort(unique(vals))
        rcodes <- sprintf("R%05d", seq_along(rlv))
        names(rcodes) <- rlv
        level_maps[[code]] <- setNames(rlv, rcodes)
        mmd[[code]] <- factor(unname(rcodes[vals]), levels = unname(rcodes))
        term_map[[code]] <- label_of(v)
        random_terms <- c(random_terms, code)
        readable_terms <- c(readable_terms, paste0("(1 | ", label_of(v), ")"))
        avg_obs <- (length(vals) / nlev)
        #Does the comparison variable change WITHIN groups (before/after in the same mouse), or is it
        #fixed per group (treatment arm of a mouse)? The MaAsLin 3 authors' remedy for small groups,
        #small_random_effects = TRUE, replaces the random intercept by per-group fixed effects in the
        #prevalence model, which is only possible in the first case: in the second those fixed effects
        #are perfectly collinear with the comparison and its prevalence coefficient cannot be estimated.
        cb_varies_within <- any(tapply(cbvals, vals, function(z){ length(unique(z)) > 1 }))
        if (avg_obs < 4){
            if (cb_varies_within){
                small_groups <- TRUE
                flog.info(paste0("MaAsLin 3: \"", label_of(v), "\" has ", nlev, " groups averaging ", round(avg_obs, 2), " sample(s) each, and \"", cb_label, "\" varies within them."))
            } else {
                flog.warn(paste0("MaAsLin 3: \"", cb_label, "\" is constant within every group of \"", label_of(v), "\" (a between-group comparison, such as a treatment fixed per subject), and those groups average only ", round(avg_obs, 2), " sample(s). small_random_effects is deliberately NOT set, because its per-group fixed effects would be perfectly collinear with \"", cb_label, "\" in the prevalence model. For this design the MaAsLin 3 authors recommend averaging or subsetting to one sample per group; logistic random-intercept fits on so few samples per group can be poor, and MaAsLin 3 notes this in the error column."))
            }
        }
    }

    formula_txt <- paste0("~ ", paste0(c(model_terms, if (length(random_terms) > 0) paste0("(1|", random_terms, ")") else NULL), collapse = " + "))
    formula_readable <- paste0("~ ", paste0(readable_terms, collapse = " + "))

    #Refuse a model with no residual degrees of freedom, rather than let MaAsLin 3 return
    #thousands of perfect, meaningless fits. Random effects only make this worse.
    fixed_cols <- intersect(c("JAMSvar", grep("^JAMScov", colnames(mmd), value = TRUE), "JAMSdepth"), colnames(mmd))
    n_params <- ncol(stats::model.matrix(~ ., data = mmd[ , fixed_cols, drop = FALSE]))
    if ((length(samples) - n_params) < 2){
        stop(paste0("The model ", formula_readable, " has ", n_params, " fixed-effect parameters but only ", length(samples), " samples, which leaves fewer than 2 residual degrees of freedom. Drop covariates (adjust_for, adjust_for_sequencing_depth) or add samples."))
    }

    ####################################################################
    #### Assemble the arguments for maaslin3::maaslin3()            ####
    ####################################################################
    input_data <- as.data.frame(t(countmatrix), stringsAsFactors = FALSE)
    rownames(input_data) <- sample_codes
    colnames(input_data) <- feat_codes
    #MaAsLin 3 (1.6.0) fails on a single feature ("argument must be coercible to non-negative integer",
    #first seen with plot_relabund_features(aggregatefeatures = TRUE)): a one-column table is evidently
    #reduced to a vector somewhere inside it. The feature is therefore fitted alongside an identical copy.
    #Features are fitted independently, so the copy changes nothing in the real feature's estimates; and a
    #duplicated p-value leaves Benjamini-Hochberg q-values unchanged, so MaAsLin 3's own q-values are those
    #of a one-feature run. The copy is discarded from every result before anything else reads them.
    padding_code <- NULL
    if (ncol(input_data) == 1){
        padding_code <- "F9999999"
        input_data[[padding_code]] <- input_data[[1]]
        flog.info("MaAsLin 3 cannot fit a single feature on its own, so it is being fitted alongside an identical copy, which changes none of its statistics and is discarded afterwards.")
    }

    n_feat <- nrow(countmatrix)
    use_median <- (n_feat >= min_features_for_median_comparison)

    keep_output <- !is.null(maaslin_output_dir)
    if (keep_output){
        outdir <- as.character(maaslin_output_dir)[1]
        if (!dir.exists(outdir)){
            dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
        }
        if (!dir.exists(outdir)){
            stop(paste0("Could not create maaslin_output_dir \"", outdir, "\"."))
        }
    } else {
        outdir <- tempfile(pattern = "JAMS_maaslin3_")
        dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
        on.exit(unlink(outdir, recursive = TRUE, force = TRUE), add = TRUE)
    }

    jams_args <- list(input_data = input_data, input_metadata = mmd, output = outdir, formula = formula_txt, min_abundance = 0, min_prevalence = 0, min_variance = 0, normalization = "NONE", transform = "LOG", standardize = FALSE, correction = "BH", median_comparison_abundance = use_median, plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, verbosity = "WARN")

    #What the user may and may not change through maaslin_args
    refused_keys <- c("input_data", "input_metadata", "output", "formula", "fixed_effects", "random_effects", "group_effects", "ordered_effects", "strata_effects", "reference", "feature_specific_covariate", "feature_specific_covariate_name", "feature_specific_covariate_record", "unscaled_abundance", "min_abundance", "min_prevalence", "max_prevalence", "min_variance", "normalization")
    user_args <- maaslin_args
    refused_here <- intersect(names(user_args), refused_keys)
    if (length(refused_here) > 0){
        flog.warn(paste0("MaAsLin 3: the following maaslin_args are being IGNORED: ", paste0(refused_here, collapse = ", "), ". Filtration is done exclusively by JAMS (applyfilters, featcutoff and GenomeCompletenessCutoff, through filter_experiment), the input is already JAMS relative abundance (so normalization is always \"NONE\"), and the model terms are set through compareby, adjust_for and the pairing variable."))
        user_args <- user_args[!(names(user_args) %in% refused_keys)]
    }
    if (!is.null(user_args$evaluate_only)){
        if ((identical(user_args$evaluate_only, "abundance") && (maaslin_model != "abundance")) || (identical(user_args$evaluate_only, "prevalence") && (maaslin_model != "prevalence"))){
            stop(paste0("maaslin_args sets evaluate_only = \"", user_args$evaluate_only, "\", but maaslin_model = \"", maaslin_model, "\" needs ", if (maaslin_model == "joint") "both models" else paste0("the ", maaslin_model, " model"), "."))
        }
    }
    if (("median_comparison_abundance" %in% names(user_args)) && isTRUE(as.logical(user_args$median_comparison_abundance)) && !use_median){
        flog.warn(paste0("MaAsLin 3: median_comparison_abundance = TRUE was requested, and is being honoured, over only ", n_feat, " feature(s). It tests each coefficient against the median coefficient across features, on the assumption that most features are not changing; with so few features that median is unstable."))
    } else if (!("median_comparison_abundance" %in% names(user_args)) && !use_median){
        flog.warn(paste0("MaAsLin 3: only ", n_feat, " feature(s) are being tested, fewer than ", min_features_for_median_comparison, ", so median_comparison_abundance (MaAsLin 3's compositionality correction, which tests each abundance coefficient against the median across features) is switched OFF and coefficients are tested against zero. Pass maaslin_args = list(median_comparison_abundance = TRUE) to force it."))
    }
    if (length(user_args) > 0){
        flog.info(paste0("MaAsLin 3: maaslin_args passed through: ", paste0(names(user_args), collapse = ", "), "."))
        if (isTRUE(as.logical(user_args$standardize)) && (cb_cont || length(covariates_used) > 0 || depth_used)){
            flog.info("MaAsLin 3: standardize = TRUE z-scores continuous terms, so a continuous comparison variable's coefficient is per standard deviation rather than per unit.")
        }
    }
    final_args <- jams_args
    for (k in names(user_args)){
        final_args[[k]] <- user_args[[k]]
    }

    #Pairs and other small random-effect groups: the MaAsLin 3 authors' own recommendation for,
    #e.g., subjects sampled once before and once after treatment is a random effect in the
    #abundance model but a fixed effect in the prevalence model, i.e. small_random_effects = TRUE.
    if (small_groups && !("small_random_effects" %in% names(user_args)) && ("small_random_effects" %in% maaslin_formals)){
        final_args$small_random_effects <- TRUE
        flog.info("MaAsLin 3: a random-effect variable averages fewer than 4 samples per group, so small_random_effects = TRUE is being set, as the MaAsLin 3 authors recommend for designs such as one sample before and one after treatment (random intercept in the abundance model, fixed effect in the logistic prevalence model). Override with maaslin_args = list(small_random_effects = FALSE).")
    }

    #Parallelism. Older maaslin3 releases take cores; newer ones parallelise only through mirai
    #daemons, which are session-global, so JAMS does not start or stop them on the user's behalf.
    uses_mirai <- grepl("mirai", paste(utils::packageDescription("maaslin3")$Imports, collapse = " "))
    if (!("cores" %in% names(user_args))){
        if (("cores" %in% maaslin_formals) && !uses_mirai){
            final_args$cores <- numthreads
        } else if (numthreads > 1){
            flog.info(paste0("MaAsLin 3 version ", maaslin_version, " parallelises through mirai daemons rather than a cores argument. JAMS does not change session-wide daemon settings, so numthreads = ", numthreads, " is not applied. To run in parallel, call mirai::daemons(", numthreads, ") before this function, and mirai::daemons(0) afterwards."))
        }
    }

    #Anything the installed version does not know about must not be passed, or it errors.
    unknown <- setdiff(names(final_args), maaslin_formals)
    if (length(unknown) > 0){
        unknown_user <- intersect(unknown, names(user_args))
        if (length(unknown_user) > 0){
            flog.warn(paste0("MaAsLin 3: the installed maaslin3 (version ", maaslin_version, ") has no argument(s) called ", paste0(unknown_user, collapse = ", "), "; they are being ignored."))
        }
        final_args <- final_args[!(names(final_args) %in% unknown)]
    }

    if (keep_output){
        write.table(data.frame(Code = feat_codes, Feature = rownames(countmatrix), stringsAsFactors = FALSE), file = file.path(outdir, "JAMS_feature_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        write.table(data.frame(Code = sample_codes, Sample = samples, stringsAsFactors = FALSE), file = file.path(outdir, "JAMS_sample_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        vk <- data.frame(Code = names(term_map), Variable = unname(term_map), Level_code = NA_character_, Level = NA_character_, stringsAsFactors = FALSE)
        for (code in names(level_maps)){
            vk <- rbind(vk, data.frame(Code = code, Variable = unname(term_map[code]), Level_code = names(level_maps[[code]]), Level = unname(level_maps[[code]]), stringsAsFactors = FALSE))
        }
        write.table(vk, file = file.path(outdir, "JAMS_variable_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        writeLines(c(paste0("MaAsLin 3 version: ", maaslin_version), paste0("Model (JAMS names): ", formula_readable), paste0("Model (as passed to MaAsLin 3): ", formula_txt), paste0("Samples: ", length(samples)), paste0("Features: ", n_feat), paste0("Reported model: ", maaslin_model), paste0("Random seed set before the call: ", if (is.null(seed)) "none" else seed)), con = file.path(outdir, "JAMS_model.txt"))
    }

    ####################################################################
    #### Run                                                         ####
    ####################################################################
    n_models <- if (identical(final_args$evaluate_only, "abundance") || identical(final_args$evaluate_only, "prevalence")) n_feat else (2 * n_feat)
    #Reproducibility: seed immediately before the call, and give the caller back their own random
    #number state afterwards, so that seeding here never changes anything downstream.
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
    on.exit({
        if (had_seed){
            assign(".Random.seed", old_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)){
            rm(".Random.seed", envir = globalenv())
        }
    }, add = TRUE)

    flog.info(paste0("MaAsLin 3 (version ", maaslin_version, "): fitting ", n_feat, " feature(s) over ", length(samples), " sample(s), about ", n_models, " models in all. Model: ", formula_readable, if (test_kind == "binary") paste0(". Reference class \"", reference_class, "\", so a positive coefficient means higher in \"", tested_class, "\"") else "", ". normalization = NONE (JAMS relative abundance), transform = ", final_args$transform, ", standardize = ", final_args$standardize, ", median_comparison_abundance = ", final_args$median_comparison_abundance, ", random seed ", if (is.null(seed)) "not set" else seed, ". Output folder: ", if (keep_output) outdir else "temporary, deleted afterwards", "."))

    #The call is built from symbols bound in a private environment rather than with do.call,
    #which would splice the whole data matrix into the call, so that any warning or traceback
    #raised inside MaAsLin 3 would try to print a deparse of it.
    call_env <- list2env(final_args, parent = environment())
    maaslin_call <- as.call(c(list(quote(maaslin3::maaslin3)), setNames(lapply(names(final_args), as.name), names(final_args))))
    if (!is.null(seed)){
        set.seed(seed)
    }
    #MaAsLin 3 raises "Be sure the data can be TSS normalized when using warn_prevalence without
    #normalization=TSS" as an R warning on EVERY call here, because JAMS deliberately runs it with
    #normalization = "NONE" (the input is already relative abundance against total bases sequenced).
    #warn_prevalence rescales each sample to sum to 1 internally, only to judge whether a prevalence
    #association is merely induced by an abundance one, and that is valid for any non-negative matrix
    #in which every sample has a non-zero total. That one warning is therefore checked here, replaced
    #by a single log line, and kept off the console; every other warning passes through untouched.
    tss_warning_seen <- FALSE
    fit <- tryCatch(withCallingHandlers(eval(maaslin_call, envir = call_env), warning = function(w){
        if (grepl("can be TSS normalized when using warn_prevalence", conditionMessage(w), fixed = TRUE)){
            tss_warning_seen <<- TRUE
            invokeRestart("muffleWarning")
        }
    }), error = function(e){
        stop(paste0("maaslin3::maaslin3() failed for the model ", formula_readable, " over ", length(samples), " samples: ", conditionMessage(e)), call. = FALSE)
    })
    if (tss_warning_seen){
        empty_samples <- samples[colSums(countmatrix) <= 0]
        if (length(empty_samples) == 0){
            flog.info("MaAsLin 3's notice about TSS normalization for warn_prevalence is expected with JAMS input (normalization = \"NONE\" on non-negative relative abundance, every sample with a non-zero total) and was not shown.")
        } else {
            flog.warn(paste0("MaAsLin 3 warned that warn_prevalence needs data that can be TSS normalized, and ", length(empty_samples), " sample(s) have no abundance at all across the features tested (", paste0(utils::head(empty_samples, 5), collapse = ", "), "), so its check of prevalence associations induced by abundance cannot be computed for them. Consider maaslin_args = list(warn_prevalence = FALSE)."))
        }
    }

    ####################################################################
    #### Map the results back onto the calculate_matrix_stats contract ####
    ####################################################################
    get_results <- function(part = NULL){
        r <- fit[[part]]$results
        if (is.null(r)){
            return(NULL)
        }
        r <- as.data.frame(r, stringsAsFactors = FALSE)
        if (!is.null(padding_code) && ("feature" %in% colnames(r))){
            r <- r[as.character(r$feature) != padding_code, , drop = FALSE]
        }
        return(r)
    }
    res_ab <- get_results("fit_data_abundance")
    res_pr <- get_results("fit_data_prevalence")
    if (is.null(res_ab) && is.null(res_pr)){
        stop(paste0("maaslin3 (version ", maaslin_version, ") returned no results table: neither fit_data_abundance$results nor fit_data_prevalence$results was found in its output."))
    }
    needed <- c("feature", "metadata", "value", "coef", "stderr", "pval_individual", "qval_individual", "pval_joint", "qval_joint", "error", "N", "N_not_zero")
    for (r in list(res_ab, res_pr)){
        if (!is.null(r)){
            missing_cols <- setdiff(needed, colnames(r))
            if (length(missing_cols) > 0){
                stop(paste0("The results returned by maaslin3 (version ", maaslin_version, ") lack the column(s) ", paste0(missing_cols, collapse = ", "), ", which JAMS needs. This JAMS code was written against the maaslin3 results layout documented in 2025-2026."))
            }
        }
    }

    pick_rows <- function(r = NULL, modelname = NULL){
        if (is.null(r)){
            return(NULL)
        }
        rr <- r[as.character(r$metadata) == "JAMSvar", , drop = FALSE]
        if ((nrow(r) > 0) && (nrow(rr) < 1)){
            stop(paste0("MaAsLin 3's ", modelname, " results contain ", nrow(r), " row(s), but none refers to the comparison variable \"", cb_label, "\" (metadata values seen: ", paste0(utils::head(unique(as.character(r$metadata)), 10), collapse = ", "), "). JAMS cannot report anything from this", if (test_kind == "group") "; the layout of MaAsLin 3's group-test results may have changed" else "", "."))
        }
        if (test_kind == "binary"){
            tested_code <- names(level_maps[["JAMSvar"]])[match(tested_class, level_maps[["JAMSvar"]])]
            vals_seen <- unique(as.character(rr$value))
            rr <- rr[as.character(rr$value) == tested_code, , drop = FALSE]
            if ((nrow(rr) < 1) && (length(vals_seen) > 0)){
                stop(paste0("MaAsLin 3's ", modelname, " results for \"", cb_label, "\" do not refer to the expected level (\"", tested_class, "\", coded ", tested_code, "); values seen: ", paste0(vals_seen, collapse = ", "), ". The direction of the effect cannot be trusted, so nothing is reported."))
            }
        }
        if (anyDuplicated(as.character(rr$feature))){
            stop(paste0("MaAsLin 3's ", modelname, " results hold more than one row per feature for \"", cb_label, "\", which JAMS cannot reduce to one statistic per feature."))
        }
        return(rr)
    }
    ab <- pick_rows(res_ab, "abundance")
    pr <- pick_rows(res_pr, "prevalence")

    n <- length(feat_codes)
    getcol <- function(r = NULL, name = NULL, numeric = TRUE){
        if (is.null(r) || !(name %in% colnames(r))){
            return(if (numeric) rep(NA_real_, n) else rep(NA_character_, n))
        }
        v <- r[[name]][match(feat_codes, as.character(r$feature))]
        if (numeric){
            return(suppressWarnings(as.numeric(v)))
        }
        return(as.character(v))
    }
    coef_ab <- getcol(ab, "coef")
    stderr_ab <- getcol(ab, "stderr")
    pval_ab <- getcol(ab, "pval_individual")
    qval_ab <- getcol(ab, "qval_individual")
    null_ab <- getcol(ab, "null_hypothesis")
    null_pr <- getcol(pr, "null_hypothesis")
    err_ab <- getcol(ab, "error", numeric = FALSE)
    coef_pr <- getcol(pr, "coef")
    stderr_pr <- getcol(pr, "stderr")
    pval_pr <- getcol(pr, "pval_individual")
    qval_pr <- getcol(pr, "qval_individual")
    err_pr <- getcol(pr, "error", numeric = FALSE)
    pval_joint <- getcol(ab, "pval_joint")
    qval_joint <- getcol(ab, "qval_joint")
    pval_joint[is.na(pval_joint)] <- getcol(pr, "pval_joint")[is.na(pval_joint)]
    qval_joint[is.na(qval_joint)] <- getcol(pr, "qval_joint")[is.na(qval_joint)]
    N_all <- getcol(ab, "N")
    N_all[is.na(N_all)] <- getcol(pr, "N")[is.na(N_all)]
    N_nonzero <- getcol(ab, "N_not_zero")
    N_nonzero[is.na(N_nonzero)] <- getcol(pr, "N_not_zero")[is.na(N_nonzero)]

    pval <- switch(maaslin_model, abundance = pval_ab, prevalence = pval_pr, joint = pval_joint)
    qval_chosen <- switch(maaslin_model, abundance = qval_ab, prevalence = qval_pr, joint = qval_joint)
    #A joint p-value has no coefficient of its own; the abundance coefficient is the effect size reported with it.
    coef_chosen <- switch(maaslin_model, abundance = coef_ab, prevalence = coef_pr, joint = coef_ab)
    stderr_chosen <- switch(maaslin_model, abundance = stderr_ab, prevalence = stderr_pr, joint = stderr_ab)
    #The Wald statistic must be against the null MaAsLin 3 actually tested, which under
    #median_comparison_abundance is the across-feature median, not zero.
    null_chosen <- switch(maaslin_model, abundance = null_ab, prevalence = null_pr, joint = null_ab)
    null_chosen[is.na(null_chosen)] <- 0
    err_chosen <- switch(maaslin_model, abundance = err_ab, prevalence = err_pr, joint = ifelse(is.na(err_ab), err_pr, err_ab))

    n_returned <- sum(feat_codes %in% unique(c(as.character(ab$feature), as.character(pr$feature))))
    if ((n_returned > 0) && all(is.na(pval))){
        stop(paste0("MaAsLin 3 (version ", maaslin_version, ") returned results for ", n_returned, " feature(s) but no ", maaslin_model, " p-value for any of them", if (test_kind == "group") paste0(" for the group test of \"", cb_label, "\"") else "", ". JAMS cannot report anything from this."))
    }

    matstats <- data.frame(pval = pval, row.names = rownames(countmatrix), stringsAsFactors = FALSE)
    if (test_kind != "group"){
        l2 <- coef_chosen
        if ((test_kind == "binary") && invertbinaryorder){
            l2 <- (l2 * -1)
        }
        statv <- ((coef_chosen - null_chosen) / stderr_chosen)
        if ((test_kind == "binary") && invertbinaryorder){
            statv <- (statv * -1)
        }
        matstats$stat <- statv
        matstats$l2fc <- l2
        matstats$absl2fc <- abs(l2)
    } else {
        matstats$stat <- rep(NA_real_, n)
    }

    #### Adjusted p-values: JAMS's own rule, over the comparison variable only ####
    #A p-value MaAsLin 3 itself left out of its FDR correction (it has a p-value but MaAsLin 3 gave it no
    #q-value, which MaAsLin 3 does for fits carrying a warning or error) is left out of this correction too;
    #the raw p-value itself is kept (see design note 8). Defined by MaAsLin 3's own decision rather than by
    #the error column, because that column also carries informational notes (e.g. warn_prevalence's) on
    #fits MaAsLin 3 does keep in its correction.
    fit_flagged <- (!is.na(pval) & is.na(qval_chosen))
    pval_for_fdr <- pval
    pval_for_fdr[fit_flagged] <- NA
    adjdf <- adjust_pvalues(matstats = data.frame(pval = pval_for_fdr), n_flagged = sum(fit_flagged))
    matstats <- cbind(matstats, adjdf)
    matstats$qval_maaslin <- qval_chosen

    #### Direction, exactly as calculate_matrix_stats reports it for the MWW test ####
    if (test_kind == "binary"){
        g1 <- which(cbvals == discretenames[1])
        g2 <- which(cbvals == discretenames[2])
        summarise_group <- function(x = NULL){
            if (fun_for_l2fc == "geom_mean"){
                return(exp(mean(log(x + 1))))
            }
            return(get(fun_for_l2fc)(x))
        }
        s1 <- apply(countmatrix[ , g1, drop = FALSE], 1, summarise_group)
        s2 <- apply(countmatrix[ , g2, drop = FALSE], 1, summarise_group)
        lg <- suppressWarnings(log2(s1 / s2))
        lg[is.na(lg)] <- 0
        if (invertbinaryorder){
            lg <- (lg * -1)
        }
        matstats$l2fc_geommean <- as.numeric(lg)
        up_name <- if (invertbinaryorder) discretenames[2] else discretenames[1]
        down_name <- if (invertbinaryorder) discretenames[1] else discretenames[2]
        matstats$Class_where_increased <- NA_character_
        matstats$Class_where_increased[which(matstats$l2fc == 0)] <- "neither"
        matstats$Class_where_increased[which(matstats$l2fc > 0)] <- up_name
        matstats$Class_where_increased[which(matstats$l2fc < 0)] <- down_name
    }

    #### Everything MaAsLin 3 said, per feature, for traceability ####
    matstats$coef_abundance <- coef_ab
    matstats$stderr_abundance <- stderr_ab
    matstats$pval_abundance <- pval_ab
    matstats$qval_abundance_maaslin <- qval_ab
    matstats$null_hypothesis_abundance <- null_ab
    matstats$error_abundance <- err_ab
    matstats$coef_prevalence <- coef_pr
    matstats$stderr_prevalence <- stderr_pr
    matstats$pval_prevalence <- pval_pr
    matstats$qval_prevalence_maaslin <- qval_pr
    matstats$error_prevalence <- err_pr
    matstats$pval_joint <- pval_joint
    matstats$qval_joint_maaslin <- qval_joint
    matstats$N <- N_all
    matstats$N_not_zero <- N_nonzero
    matstats$Maaslin_reference <- reference_class
    matstats$Method <- rep("MaAsLin3", n)
    matstats$Maaslin_model <- rep(maaslin_model, n)
    matstats$Maaslin_test <- rep(test_kind, n)
    matstats$maaslin_fit_flagged <- fit_flagged

    #Unflagged features first, by p-value; then flagged ones, by p-value; then untestable ones (NA)
    matstats <- matstats[order(is.na(matstats$pval), matstats$maaslin_fit_flagged, matstats$pval, decreasing = FALSE), , drop = FALSE]

    #### Say what happened ####
    n_reinserted <- (n - n_returned)
    if (n_reinserted > 0){
        flog.info(paste0("MaAsLin 3 returned no result for ", n_reinserted, " of ", n, " feature(s), usually because they are constant or absent across these samples. They are kept, with NA statistics, and are excluded from the multiple-testing denominator."))
    }
    n_err <- sum(fit_flagged)
    if (n_err > 0){
        flog.warn(paste0("MaAsLin 3 left ", n_err, " feature(s) out of its own FDR correction although they received ", if (maaslin_model == "abundance") "an " else "a ", maaslin_model, " p-value, because their fit carries a warning or error (see the error_abundance and error_prevalence columns). Mirroring MaAsLin 3, JAMS keeps their raw p-values but EXCLUDES them from its FDR correction too (padj_* is NA), sorts them after every unflagged feature, and never calls them significant in its plots; the column maaslin_fit_flagged marks them. The MaAsLin 3 authors advise checking any such association before trusting it."))
    }
    n_noted <- sum(!fit_flagged & !is.na(pval) & !is.na(err_chosen) & nzchar(err_chosen))
    if (n_noted > 0){
        flog.info(paste0(n_noted, " feature(s) carry a note in MaAsLin 3's error column but were kept in its FDR correction (for example warn_prevalence notes that a prevalence association may only reflect an abundance one); JAMS keeps them too."))
    }
    median_null <- NULL
    if (isTRUE(final_args$median_comparison_abundance) && any(!is.na(null_ab))){
        median_null <- unique(round(null_ab[!is.na(null_ab)], 6))
        flog.info(paste0("MaAsLin 3: abundance coefficients for \"", cb_label, "\" were tested against the across-feature median coefficient, ", paste0(signif(median_null, 4), collapse = ", "), ", rather than against zero (median_comparison_abundance). The coefficients reported are not shifted by it."))
    }

    #### Full results, with every JAMS name restored ####
    restore <- function(r = NULL, modelname = NULL){
        if (is.null(r) || (nrow(r) < 1)){
            return(NULL)
        }
        md_code <- as.character(r$metadata)
        val <- as.character(r$value)
        r$feature <- rownames(countmatrix)[match(as.character(r$feature), feat_codes)]
        r$metadata <- ifelse(md_code %in% names(term_map), unname(term_map[md_code]), md_code)
        newval <- val
        for (i in seq_along(val)){
            lm_i <- level_maps[[md_code[i]]]
            if (!is.null(lm_i) && (val[i] %in% names(lm_i))){
                newval[i] <- unname(lm_i[val[i]])
            } else if (identical(val[i], md_code[i])){
                newval[i] <- r$metadata[i]
            }
        }
        r$value <- newval
        r$name <- ifelse(r$value == r$metadata, r$metadata, paste(r$metadata, r$value))
        if (!("model" %in% colnames(r))){
            r$model <- modelname
        }
        return(r)
    }
    full_results <- dplyr::bind_rows(restore(res_ab, "abundance"), restore(res_pr, "prevalence"))

    info <- list(maaslin3_version = maaslin_version, model_formula = formula_readable, model_formula_as_passed = formula_txt, test = test_kind, maaslin_model = maaslin_model, comparison_variable = cb_label, classes = discretenames, group_sizes = if (is.null(group_sizes)) NULL else setNames(as.integer(group_sizes), names(group_sizes)), reference_class = reference_class, tested_class = tested_class, covariates = covariates_used, sequencing_depth_covariate = depth_used, random_effects = unname(term_map[random_terms]), small_random_effects = isTRUE(final_args$small_random_effects), seed = seed, median_comparison_abundance = isTRUE(final_args$median_comparison_abundance), median_null_abundance = median_null, n_samples = length(samples), samples = samples, features = rownames(countmatrix), n_samples_dropped = n_dropped, n_features = n, n_features_returned = n_returned, n_features_with_fit_warning = n_err, output_dir = if (keep_output) outdir else NULL, args_used = final_args[!(names(final_args) %in% c("input_data", "input_metadata"))], results = full_results)

    return(list(matstats = matstats, info = info))
}


#' get_unrounded_PPM_matrix(SEobj = NULL, PPM_normalize_to_bases_sequenced = TRUE)
#'
#' Internal helper. Returns BaseCounts expressed as parts per million of the per-sample denominator, WITHOUT the rounding filter_experiment applies to its PPM assay. The denominator is metadata(SEobj)$TotalBasesSequenced, or TotalBasesSequencedinAnalysis when PPM_normalize_to_bases_sequenced is FALSE, exactly as in filter_experiment, so the two differ only by rounding. MaAsLin 3 needs the unrounded values, because rounding turns real sub-0.5 PPM signal into zeros that its prevalence model reads as absence.
#' @keywords internal
#' @noRd

get_unrounded_PPM_matrix <- function(SEobj = NULL, PPM_normalize_to_bases_sequenced = TRUE){
    if (!("BaseCounts" %in% names(assays(SEobj)))){
        stop("This SummarizedExperiment object has no BaseCounts assay, so relative abundance cannot be computed.")
    }
    totname <- if (isTRUE(PPM_normalize_to_bases_sequenced)) "TotalBasesSequenced" else "TotalBasesSequencedinAnalysis"
    totbases <- metadata(SEobj)[[totname]]
    if (is.null(totbases)){
        stop(paste0("metadata(SEobj)$", totname, " is missing, so relative abundance cannot be computed."))
    }
    cts <- as.matrix(assays(SEobj)$BaseCounts)
    missing_tot <- setdiff(colnames(cts), colnames(totbases))
    if (length(missing_tot) > 0){
        stop(paste0("metadata(SEobj)$", totname, " has no entry for ", length(missing_tot), " sample(s), for example ", paste0(utils::head(missing_tot, 5), collapse = ", "), "."))
    }
    den <- as.numeric(totbases["NumBases", colnames(cts)])
    ppm <- sweep(cts, 2, den, FUN = "/") * 1000000
    ppm[!is.finite(ppm)] <- 0

    return(ppm)
}


#' get_sequencing_depth(SEobj = NULL)
#'
#' Internal helper. Returns the per-sample sequencing depth recorded in metadata(SEobj)$TotalBasesSequenced, as a numeric vector named by sample, or NULL (with a warning) if the object does not carry it. For metagenomic objects built by make_SummarizedExperiments this is the number of bases sequenced; for JAMS16 amplicon objects (built by make_SummarizedExperiment_from_tables from the dada2 ASV table) it is the number of reads, since there BaseCounts holds read counts. Used as log10(depth), the covariate is unaffected by the unit: reads and bases differ by a constant factor only when read length is constant, and either way it measures how deeply each sample was sampled, which is what MaAsLin 3 recommends adjusting for.
#' @keywords internal
#' @noRd

get_sequencing_depth <- function(SEobj = NULL){
    totbases <- metadata(SEobj)$TotalBasesSequenced
    if (is.null(totbases)){
        flog.warn("metadata(SEobj)$TotalBasesSequenced is missing, so sequencing depth cannot be added to the MaAsLin 3 model as a covariate. Proceeding without it.")
        return(NULL)
    }
    samples <- colnames(SEobj)
    missing_tot <- setdiff(samples, colnames(totbases))
    if (length(missing_tot) > 0){
        flog.warn(paste0("metadata(SEobj)$TotalBasesSequenced has no entry for ", length(missing_tot), " sample(s), so sequencing depth cannot be used as a covariate. Proceeding without it."))
        return(NULL)
    }
    depth <- as.numeric(totbases["NumBases", samples])
    names(depth) <- samples
    unit <- if (identical(metadata(SEobj)$analysis, "16S")) "reads (JAMS16 amplicon object)" else "bases sequenced"
    flog.info(paste0("Sequencing depth for the MaAsLin 3 covariate is taken from metadata(SEobj)$TotalBasesSequenced, in ", unit, ", and entered as log10(depth). Range: ", format(min(depth), big.mark = ",", scientific = FALSE), " to ", format(max(depth), big.mark = ",", scientific = FALSE), "."))

    return(depth)
}
