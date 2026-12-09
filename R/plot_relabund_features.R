#' plot_relabund_features(ExpObj = NULL, glomby = NULL, samplesToKeep = NULL, featuresToKeep = NULL, only_allow_CSBs = FALSE, aggregatefeatures = FALSE, aggregatefeatures_label = "Sum_of_wanted_features", subsetby = NULL, compareby = NULL, wilcox_paired_by = NULL, compareby_order = NULL, invertbinaryorder = FALSE, colourby = NULL, shapeby = NULL, fillby = NULL, connectby = NULL, facetby = NULL, wrap_facet = FALSE, overlay_boxplot = FALSE, applyfilters = "light", featcutoff = NULL, GenomeCompletenessCutoff = NULL, ntop = NULL, minabscorrcoeff = 0.4, adjustpval = TRUE, padjmeth = "fdr", showonlypbelow = NULL, showonlypadjusted = FALSE, maxl2fc = NULL, minl2fc = 1, addtit = NULL, PPM_normalize_to_bases_sequenced = TRUE, log2tran_main_plot = FALSE, log2tran_strat_plot = FALSE, statsonlog = FALSE, y_axis_range = NULL, cdict = NULL, stratify_by_taxlevel = NULL, maxnumplots = NULL, signiflabel = "p.format", max_pairwise_cats = 4, dump_interpro_descriptions_to_plot = FALSE, numthreads = 1, stats_method = "JAMS", adjust_for = NULL, adjust_for_sequencing_depth = TRUE, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, nperm = 99, ignoreunclassified = TRUE, class_to_ignore = "N_A", maxnumtaxa = 20, horizontal = TRUE, plot_points_on_taxonomy = FALSE, use_cladogram_for_stratification = TRUE, return_taxon_stratification_df = FALSE, return_plots = FALSE, rescale_axis_quantiles = NULL, fun_for_l2fc = "geom_mean", ...)
#'
#' Generates relative abundance plots per feature annotated by the metadata using as input a SummarizedExperiment object
#'
#' When compareby = NULL, a single boxplot is drawn per feature showing the spread of relative abundance across ALL samples in the (sub)set, with no statistical comparison. If stratify_by_taxlevel is also set, the taxon-stratified boxplot(s) are likewise drawn across all samples as a single group. This is useful for inspecting which taxa contribute to a functional feature within a single group.
#'
#' With stats_method = "maaslin3", the statistics in each panel's subtitle come from MaAsLin 3 instead of the Mann-Whitney-Wilcoxon test, ANOVA or Spearman correlation, on exactly the same features and samples (see run_maaslin3 for how JAMS runs MaAsLin 3). Two classes are tested with the abundance model, whose coefficient takes the usual JAMS sign (positive means higher in the alphabetically first class, or the second with invertbinaryorder = TRUE); more than two classes use MaAsLin 3's group test; a numeric compareby is entered as a slope per unit and drawn as a scatter plot. The pairwise Wilcoxon brackets that ggpubr otherwise draws on each boxplot are omitted under MaAsLin 3, because they would show a different test's p-values next to the MaAsLin 3 ones; the subtitle carries the MaAsLin 3 p-value, FDR-adjusted p-value, MaAsLin 3's own q-value, coefficient and model.
#'
#' @param stats_method String choosing the statistics: "JAMS" (the default) or "maaslin3". "maaslin3" needs the optional Bioconductor package maaslin3 (R 4.4 or later). A feature whose MaAsLin 3 fit carries a warning or error, and which MaAsLin 3 therefore leaves out of its own FDR correction (no q-value), is treated the same way here: its raw p-value is kept, but it gets NA adjusted p-values and is not counted in the denominator, it is marked in the column maaslin_fit_flagged, and it is never called significant. In feature plots such features are ordered after every unflagged feature, never selected by showonlypbelow, and their subtitle carries MaAsLin 3's warning.
#' @param adjust_for Optional vector of metadata variable names entered as fixed-effect covariates in the MaAsLin 3 model. Only used when stats_method = "maaslin3". Default is NULL.
#' @param adjust_for_sequencing_depth Requires a logical value. Only used when stats_method = "maaslin3". If TRUE (the default), log10 of metadata(ExpObj)$TotalBasesSequenced is added to the model as a covariate (reads rather than bases for JAMS16 objects).
#' @param maaslin_model String naming the MaAsLin 3 model whose p-value is reported and used by showonlypbelow: "abundance" (default), "prevalence" or "joint". Under "prevalence" or "joint", and for a numeric compareby, the default minl2fc is stood down, since the coefficient is then not a log2 fold change of abundance; an explicit minl2fc is honoured. Only used when stats_method = "maaslin3".
#' @param maaslin_args Named list of further arguments for maaslin3::maaslin3(), plus the JAMS setting seed (default 2138). Arguments that filter features, set the model terms or set the normalization are refused with a warning. Only used when stats_method = "maaslin3".
#' @param maaslin_output_dir If NULL (the default), MaAsLin 3 writes to a temporary folder which is deleted afterwards; otherwise its files for each subset are kept in a sub-folder of this folder. Only used when stats_method = "maaslin3".
#' @export

plot_relabund_features <- function(ExpObj = NULL, glomby = NULL, samplesToKeep = NULL, featuresToKeep = NULL, only_allow_CSBs = FALSE, aggregatefeatures = FALSE, aggregatefeatures_label = "Sum_of_wanted_features", subsetby = NULL, compareby = NULL, wilcox_paired_by = NULL, compareby_order = NULL, invertbinaryorder = FALSE, colourby = NULL, shapeby = NULL, fillby = NULL, connectby = NULL, facetby = NULL, wrap_facet = FALSE, overlay_boxplot = FALSE, applyfilters = "light", featcutoff = NULL, GenomeCompletenessCutoff = NULL, ntop = NULL, minabscorrcoeff = 0.4, adjustpval = TRUE, padjmeth = "fdr", showonlypbelow = NULL, showonlypadjusted = FALSE, maxl2fc = NULL, minl2fc = 1, addtit = NULL, PPM_normalize_to_bases_sequenced = TRUE, log2tran_main_plot = FALSE, log2tran_strat_plot = FALSE, statsonlog = FALSE, y_axis_range = NULL, cdict = NULL, stratify_by_taxlevel = NULL, maxnumplots = NULL, signiflabel = "p.format", max_pairwise_cats = 4, dump_interpro_descriptions_to_plot = FALSE, numthreads = 1, stats_method = "JAMS", adjust_for = NULL, adjust_for_sequencing_depth = TRUE, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, nperm = 99, ignoreunclassified = TRUE, class_to_ignore = "N_A", maxnumtaxa = 20, horizontal = TRUE, plot_points_on_taxonomy = FALSE, use_cladogram_for_stratification = TRUE, show_prevalence_in_cladogram = TRUE, return_taxon_stratification_df = FALSE, return_plots = FALSE, rescale_axis_quantiles = NULL, fun_for_l2fc = "geom_mean", ...){

    #Account for JAMS2 spaces
    taxonomic_spaces <- c("LKT", "Contig_LKT", "ConsolidatedGenomeBin", "MB2bin", "16S")

    #SINGLE_GROUP: Decide whether we are in single-group (no comparison) mode.
    single_group <- is.null(compareby)
    if (single_group){
        flog.info("compareby is NULL: plotting a single boxplot per feature across all samples with no statistical comparison.")
        #A dummy label used for the constant grouping on the x-axis.
        single_group_label <- "All_samples"
    }

    #### Which statistics engine (same vocabulary and rules as plot_volcano and plot_relabund_heatmap) ####
    #Missingness is recorded before any argument is reassigned, since missing() turns FALSE after assignment.
    adjust_depth_given <- !missing(adjust_for_sequencing_depth)
    maaslin_model_given <- !missing(maaslin_model)
    minl2fc_given <- !missing(minl2fc)
    minabscorrcoeff_given <- !missing(minabscorrcoeff)
    stats_method <- as.character(stats_method)[1]
    if (is.na(stats_method) || !(tolower(stats_method) %in% c("jams", "maaslin3"))){
        stop("stats_method must be \"JAMS\" (the default) or \"maaslin3\".")
    }
    use_maaslin <- (tolower(stats_method) == "maaslin3")
    if (is.null(maaslin_args)){
        maaslin_args <- list()
    }
    adjust_for <- unique(as.character(adjust_for))
    adjust_for_sequencing_depth <- !isFALSE(suppressWarnings(as.logical(adjust_for_sequencing_depth))[1])
    if (use_maaslin && single_group){
        flog.warn("stats_method = \"maaslin3\" needs a compareby; with compareby = NULL there is nothing to test, so it is being ignored.")
        use_maaslin <- FALSE
    }
    if (!use_maaslin){
        inert_maaslin <- character(0)
        if (length(adjust_for) > 0){
            inert_maaslin <- c(inert_maaslin, "adjust_for")
        }
        if (length(maaslin_args) > 0){
            inert_maaslin <- c(inert_maaslin, "maaslin_args")
        }
        if (!is.null(maaslin_output_dir)){
            inert_maaslin <- c(inert_maaslin, "maaslin_output_dir")
        }
        if (maaslin_model_given){
            inert_maaslin <- c(inert_maaslin, "maaslin_model")
        }
        if (adjust_depth_given){
            inert_maaslin <- c(inert_maaslin, "adjust_for_sequencing_depth")
        }
        if (length(inert_maaslin) > 0){
            flog.warn(paste0("plot_relabund_features: ", paste0(inert_maaslin, collapse = ", "), " only apply when stats_method = \"maaslin3\", and are being IGNORED."))
        }
        adjust_for <- character(0)
    } else {
        if (!requireNamespace("maaslin3", quietly = TRUE)){
            stop("stats_method = \"maaslin3\" was requested, but the maaslin3 package is not installed. It is an optional JAMS dependency from Bioconductor and needs R 4.4 or later: install it with BiocManager::install(\"maaslin3\"), or use stats_method = \"JAMS\" (the default).")
        }
        if (!(length(maaslin_model) == 1) || !(maaslin_model %in% c("abundance", "prevalence", "joint"))){
            stop("maaslin_model must be \"abundance\", \"prevalence\" or \"joint\".")
        }
        if (!is.list(maaslin_args)){
            stop("maaslin_args must be a named list, for example list(median_comparison_abundance = FALSE).")
        }
        absent_cov <- setdiff(adjust_for, colnames(colData(ExpObj)))
        if (length(absent_cov) > 0){
            stop(paste0("adjust_for names variable(s) not present in the metadata: ", paste0(absent_cov, collapse = ", "), "."))
        }
        clash <- intersect(adjust_for, c(compareby, wilcox_paired_by))
        if (length(clash) > 0){
            stop(paste0("adjust_for cannot contain the comparison variable or the pairing variable (", paste0(clash, collapse = ", "), ")."))
        }
        if (minabscorrcoeff_given && !is.null(minabscorrcoeff)){
            flog.info("Under stats_method = \"maaslin3\" a numeric compareby gives a slope, not a correlation coefficient, so minabscorrcoeff has nothing to act on; use minl2fc to filter on the coefficient.")
        }
        flog.info("Under stats_method = \"maaslin3\" the pairwise Wilcoxon brackets are not drawn on the boxplots, because they would show a different test's p-values next to the MaAsLin 3 ones; each subtitle carries the MaAsLin 3 statistics instead.")
    }

    #SINGLE_GROUP: Do not pass a NULL compareby to variables_to_fix (it would be dropped anyway, but be explicit).
    variables_to_fix <- c(compareby, subsetby, colourby, shapeby, adjust_for)

    #Vet experiment object
    obj <- ExpObjVetting(ExpObj = ExpObj, samplesToKeep = samplesToKeep, featuresToKeep = NULL, only_allow_CSBs = only_allow_CSBs, glomby = glomby, variables_to_fix = variables_to_fix, class_to_ignore = class_to_ignore)

    analysis <- metadata(obj)$analysis
    if (!is.null(glomby)){
        analysisname <- glomby
    } else {
        analysisname <- analysis
    }

    #Sequencing depth for MaAsLin 3's depth covariate, read once from the vetted object
    depth_vec <- NULL
    if (use_maaslin && adjust_for_sequencing_depth){
        depth_vec <- get_sequencing_depth(SEobj = obj)
    }

    #Naming features explicitly stands the filtration preset down, exactly as
    #plot_relabund_heatmap and plot_volcano do. A user who asks for a named list of features has
    #already said which features they want, and a fitted threshold quietly removing some of them
    #is never the intention. This matters far more since JAMS 2.3.4, when applyfilters stopped
    #defaulting to NULL here and started defaulting to "light".
    if (!is.null(featuresToKeep)){
        applyfilters <- NULL
    }

    presetlist <- declare_filtering_presets(SEobj = obj, glomby = glomby, applyfilters = applyfilters, featcutoff = featcutoff, GenomeCompletenessCutoff = GenomeCompletenessCutoff, PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced)

    #Effect-size thresholds are not filtration presets. applyfilters decides which features are
    #real; minl2fc, maxl2fc and minabscorrcoeff decide which of the real ones are worth showing.
    #They travel in presetlist only because the code below has always read them from there.
    #When the user has named the features, though, those thresholds must stand down: naming a
    #feature is an explicit request to see it, and silently dropping it for a fold change under
    #two would be indefensible. This mirrors plot_relabund_heatmap, which nulls applyfilters for
    #the same reason, and matters now that minl2fc and minabscorrcoeff have non-NULL defaults.
    if (!is.null(featuresToKeep) || (aggregatefeatures == TRUE)){
        if (!is.null(minl2fc) || !is.null(maxl2fc) || !is.null(minabscorrcoeff)){
            flog.info("Specific features were requested, so the effect-size thresholds (minl2fc, maxl2fc, minabscorrcoeff) are being stood down for this call: every feature asked for will be shown, whatever its effect size.")
        }
        minl2fc <- NULL
        maxl2fc <- NULL
        minabscorrcoeff <- NULL
    }
    presetlist$minl2fc <- minl2fc
    presetlist$maxl2fc <- maxl2fc
    presetlist$minabscorrcoeff <- minabscorrcoeff

    if (!(is.null(subsetby))){
        subset_points <- sort(unique(colData(obj)[, which(colnames(colData(obj)) == subsetby)]))
    } else {
        subset_points <- "none"
    }

    #Initialize Graphics list
    gvec <- list()
    plotcount <- 1

    #Remember what the user actually asked for. The stratification block inside the subset loop
    #sets stratify_by_taxlevel to NULL when it degrades gracefully, and that assignment would
    #otherwise persist into every later subset.
    stratify_by_taxlevel_requested <- stratify_by_taxlevel

    #subset by metadata column
    for (sp in 1:length(subset_points)){

        if (!(is.null(subsetby))){
            samplesToKeep <- rownames(colData(obj))[which(colData(obj)[ , subsetby] == subset_points[sp])]
            flog.info(paste("Plotting within", subset_points[sp]))
            subsetname <- subset_points[sp]
        } else {
            samplesToKeep <- rownames(colData(obj))
            subsetname <- "no_sub"
        }

        #See if there are enough samples and features to go ahead
        proceed <- TRUE
        curr_pt <- colData(obj)[samplesToKeep, ]

        if ((dim(curr_pt)[1] * dim(curr_pt)[2]) < 2){
            #There are less than 2 cells, a plot is meaningless.
            proceed <- FALSE
        }

        if (proceed){

            hmtypemsg <- "Relative Abundance Plot"
            asPA <- FALSE
            hmasPA <- FALSE
            #SINGLE_GROUP: Only interrogate compareby for stat type when there is a compareby.
            if (single_group){
                stattype <- "variance"
            } else if (can_be_made_numeric(curr_pt[ , compareby])){
                stattype <- "spearman"
            } else {
                stattype <- "auto"
            }

            currobj <- filter_experiment(SEobj = obj, featcutoff = presetlist$featcutoff, samplesToKeep = samplesToKeep, featuresToKeep = NULL, only_allow_CSBs = FALSE, normalization = "relabund", PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced, GenomeCompletenessCutoff = presetlist$GenomeCompletenessCutoff)

        } else {

            flog.info("Unable to make plots with the current metadata for this comparison.")
            return(NULL)

        }

        #There must be at least one feature requested in the object

        if (is.null(featuresToKeep)){

            wantedfeatures <- rownames(currobj)

        } else {

            #Just be sure
            featuresToKeep <- unique(featuresToKeep)
            wantedfeatures <- featuresToKeep[featuresToKeep %in% rownames(currobj)]

            if(length(wantedfeatures) < 1){
                #abort, nothing is left over
                flog.info("None of the wanted features were found in SummarizedExperiment object when using the current filtration parameters.")
                return(NULL)
            }

            if (length(wantedfeatures) < length(featuresToKeep)){
                #warn that some features were not found
                flog.warn(paste("Some of the wanted features were not found in SummarizedExperiment object when using the current filtration parameters. Only", paste0(length(wantedfeatures), "/", length(featuresToKeep)), "are still present."))
            }

        }

        if (length(wantedfeatures) > 0){

            #Compose an appropriate title for the plot
            if (length(unique(subset_points)) > 1){
                maintit <- paste(hmtypemsg, analysisname, paste("within", subset_points[sp]), sep = " | ")
            } else {
                maintit <- paste(hmtypemsg, analysisname, sep = " | ")
            }
            if (!is.null(addtit)) {
                maintit <- paste(addtit, maintit, sep = "\n")
            }

            #Get counts matrix
            countmat <- as.matrix(assays(currobj)$PPM)
            #MaAsLin 3 is given the same features and samples, but unrounded (the PPM assay is rounded to
            #whole PPM, and its zeros would be read as absences by the prevalence model). It is kept aligned
            #with countmat, row for row, through every subsetting and the aggregation below; the plots
            #themselves are still drawn from countmat.
            countmat_maaslin <- NULL
            maaslin_info <- NULL
            if (use_maaslin){
                countmat_maaslin <- get_unrounded_PPM_matrix(SEobj = currobj, PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced)[rownames(countmat), colnames(countmat), drop = FALSE]
            }

            if (ignoreunclassified == TRUE){
                dunno <- c(paste(analysis, "none", sep = "_"), "LKT__d__Unclassified", "LKT__Unclassified")
                rowsToKeep <- which(!(rownames(countmat) %in% dunno))
                countmat <- countmat[rowsToKeep, , drop = FALSE]
                if (!is.null(countmat_maaslin)){
                    countmat_maaslin <- countmat_maaslin[rownames(countmat), , drop = FALSE]
                }
                if (nrow(countmat) < 1){
                    #abort, nothing is left over
                    flog.info("None of the wanted features were found in SummarizedExperiment object when using the current filtration parameters.")
                    return(NULL)
                }
            }

            #Eliminate non-relevant features if not adjusting p-value
            #SINGLE_GROUP: With no stats there is no p-value adjustment; cull to wantedfeatures directly.
            if (single_group || adjustpval == FALSE){
                keepnow <- wantedfeatures[wantedfeatures %in% rownames(countmat)]
                countmat <- countmat[keepnow, , drop = FALSE]
                if (!is.null(countmat_maaslin)){
                    countmat_maaslin <- countmat_maaslin[keepnow, , drop = FALSE]
                }
            }

            if ("GenomeCompleteness" %in% names(assays(currobj))){
                genomecompletenessdf <- as.matrix(assays(currobj)$GenomeCompleteness)
            } else {
                genomecompletenessdf <- NULL
            }

            #Aggregate if appropriate
            if (aggregatefeatures == TRUE){
                #If aggregating features, then cull to wantedfeatures now and aggregate
                wantedfeatures <- wantedfeatures[wantedfeatures %in% rownames(countmat)]
                countmat <- countmat[wantedfeatures, , drop = FALSE]
                originalwantedfeatures <- wantedfeatures
                #Count matrix should not be in log2 at this point
                aggcountmat <- colSums(countmat)
                aggcountmat <- t(as.matrix(aggcountmat))
                rownames(aggcountmat) <- aggregatefeatures_label
                countmat <- aggcountmat
                if (!is.null(countmat_maaslin)){
                    aggmaaslin <- t(as.matrix(colSums(countmat_maaslin[wantedfeatures, , drop = FALSE])))
                    rownames(aggmaaslin) <- aggregatefeatures_label
                    countmat_maaslin <- aggmaaslin
                }

                #Also aggregate Genome Completeness, if applicable
                if ("GenomeCompleteness" %in% names(assays(currobj))){
                    genomecompletenessdf <- genomecompletenessdf[wantedfeatures, , drop = FALSE]
                    agggenomecompletenessdf <- colSums(genomecompletenessdf)
                    agggenomecompletenessdf <- t(as.matrix(agggenomecompletenessdf))
                    rownames(agggenomecompletenessdf) <- aggregatefeatures_label
                    genomecompletenessdf <- agggenomecompletenessdf
                }

                #Also get mean percentage from contigs, if applicable
                if ("PctFromCtgs" %in% names(assays(currobj))){
                    PctFromCtgsdf <- PctFromCtgsdf[wantedfeatures, , drop = FALSE]
                    aggPctFromCtgsdf <- colMeans(PctFromCtgsdf)
                    aggPctFromCtgsdf <- t(as.matrix(aggPctFromCtgsdf))
                    rownames(aggPctFromCtgsdf) <- aggregatefeatures_label
                    PctFromCtgsdf <- aggPctFromCtgsdf
                }

                wantedfeatures <- aggregatefeatures_label
            }

            matrixSamples <- colnames(countmat)
            matrixRows <- rownames(countmat)

            #Calculate matrix stats and get new matrix.

            #SINGLE_GROUP: In single-group mode there is nothing to compare. Build a minimal
            #matstats data frame by variance so downstream ordering / ntop / titles still work,
            #and construct a constant classesdf so the plotting scaffolding is unchanged.
            if (single_group){

                classesdf <- data.frame(Sample = colnames(countmat), cl = rep(single_group_label, ncol(countmat)), stringsAsFactors = FALSE)
                rownames(classesdf) <- classesdf$Sample
                discretenames <- single_group_label

                #Variance-based matstats purely for feature ordering; no p-values involved.
                #uselog is FALSE, never log2tran_main_plot: countmat is plain PPM at this point
                #(log2tran_main_plot only sets the pseudo-log y axis of the drawing, further
                #down). Passing the display flag as uselog made calculate_matrix_stats "undo" a
                #log transform that had never been applied, i.e. test 2^PPM - 1, which is Inf for
                #any value of 1024 PPM or more.
                matstats <- calculate_matrix_stats(countmatrix = countmat, uselog = FALSE, statsonlog = FALSE, stattype = "variance", classesdf = NULL)

            } else {

                if (use_maaslin){
                    #A random intercept needs no one-sample-per-class pairing, so make_classes_df's pairing
                    #(which exists for the signed-rank test) is bypassed and the grouping column added directly.
                    classesdf <- make_classes_df(curr_pt = colData(currobj), compareby = compareby, wilcox_paired_by = NULL)
                    if (!is.null(wilcox_paired_by)){
                        classesdf$wilcox_pairs <- as.character(colData(currobj)[rownames(classesdf), wilcox_paired_by])
                        flog.info(paste0("MaAsLin 3 will carry a random intercept for each value of ", wilcox_paired_by, "."))
                    }
                    discretenames <- sort(unique(classesdf$cl))
                } else {
                    if (!is.null(wilcox_paired_by)){
                        flog.info(paste("Will attempt to pair samples by", wilcox_paired_by, "for Mann-Whitney-Wilcoxon test"))
                    }

                    classesdf <- make_classes_df(curr_pt = colData(currobj), compareby = compareby, wilcox_paired_by = wilcox_paired_by)

                    discretenames <- sort(unique(classesdf$cl))
                    if ("wilcox_pairs" %in% colnames(classesdf)){
                        flog.info(paste("Mann-Whitney-Wilcoxon test between", discretenames[1], "and", discretenames[2], "will be paired by", wilcox_paired_by))
                    }
                }

                if (use_maaslin){
                    covdf <- NULL
                    if (length(adjust_for) > 0){
                        covdf <- data.frame(row.names = rownames(classesdf))
                        for (cv in adjust_for){
                            covdf[[cv]] <- as.character(colData(currobj)[rownames(classesdf), cv])
                        }
                    }
                    maaslin_dir_here <- NULL
                    if (!is.null(maaslin_output_dir)){
                        maaslin_dir_here <- file.path(maaslin_output_dir, gsub("[^A-Za-z0-9_.-]+", "_", paste(analysisname, compareby, subsetname, sep = "_")))
                    }
                    #The same choice the default path makes: a numeric compareby is continuous (Spearman by
                    #default, a slope under MaAsLin 3), anything else categorical.
                    matstats <- tryCatch(calculate_matrix_stats(countmatrix = countmat_maaslin, uselog = FALSE, statsonlog = FALSE, stattype = "maaslin3", classesdf = classesdf, invertbinaryorder = invertbinaryorder, numthreads = numthreads, fun_for_l2fc = fun_for_l2fc, covariatesdf = covdf, compareby_label = compareby, phenolabels = metadata(obj)$phenolabels, depth = depth_vec, maaslin_model = maaslin_model, maaslin_args = maaslin_args, maaslin_output_dir = maaslin_dir_here, maaslin_compareby_type = if (stattype == "spearman") "continuous" else "categorical", class_to_ignore = class_to_ignore), error = function(e){
                        simpleError(conditionMessage(e))
                    })
                    if (inherits(matstats, "error")){
                        #One subset MaAsLin 3 cannot fit must not take the others down with it.
                        flog.warn(paste0("MaAsLin 3 could not be run for \"", compareby, "\" within ", subsetname, ", so no plots are drawn for it: ", conditionMessage(matstats)))
                        next
                    }
                    maaslin_info <- attr(matstats, "maaslin3_info")
                    attr(matstats, "maaslin3_info") <- NULL
                } else {
                    #uselog = FALSE for the reason given in the single-group branch above: with
                    #log2tran_main_plot = TRUE the old call tested 2^PPM - 1 and then un-logged it a
                    #second time inside the fold-change calculation. threshPA is not passed because
                    #this function has no such argument and never reaches the presence/absence test.
                    matstats <- calculate_matrix_stats(countmatrix = countmat, uselog = FALSE, statsonlog = FALSE, stattype = stattype, classesdf = classesdf, invertbinaryorder = invertbinaryorder, numthreads = numthreads, fun_for_l2fc = fun_for_l2fc)
                }
            }

            ffeatmsg <- paste0("Number of features assessed = ", nrow(matstats))
            #A copy for the subtitles: discretenames itself is reused further down for the colour classes
            #of colourby, which used to make "increased in ..." name a colour class instead.
            compare_classes <- discretenames

            #Cull to only features wanted
            wantedfeatures <- wantedfeatures[wantedfeatures %in% rownames(matstats)]
            matstats <- matstats[wantedfeatures, , drop = FALSE]
            #Reorder matrix by p-value
            #SINGLE_GROUP: variance matstats has no pval column; order by SD instead.
            if (single_group){
                if ("SD" %in% colnames(matstats)){
                    matstats <- matstats[order(matstats$SD, decreasing = TRUE), , drop = FALSE]
                }
            } else {
                #Under MaAsLin 3, fits MaAsLin 3 left out of its FDR correction go after every unflagged feature
                if ("maaslin_fit_flagged" %in% colnames(matstats)){
                    matstats <- matstats[order(is.na(matstats$pval), matstats$maaslin_fit_flagged, matstats$pval), , drop = FALSE]
                } else {
                    matstats <- matstats[order(matstats$pval), , drop = FALSE]
                }
            }
            topcats <- nrow(matstats)
            if (!(is.null(ntop))) {
                topcats <- min(topcats, ntop)
            }

            #SINGLE_GROUP: p-value based row selection is meaningless without a comparison.
            if (!single_group && !is.null(showonlypbelow)){
                if (showonlypadjusted == TRUE) {
                    sigmeas <- paste("padj", padjmeth, sep = "_")
                } else {
                    sigmeas <- "pval"
                }
                #...and are never selected as significant, whatever their raw p-value (they have no adjusted one)
                flagged_rows <- if ("maaslin_fit_flagged" %in% colnames(matstats)) (matstats$maaslin_fit_flagged %in% TRUE) else rep(FALSE, nrow(matstats))
                rowcutoff <- which((matstats[ , sigmeas] < showonlypbelow) & !flagged_rows)
            } else {
                rowcutoff <- 1:nrow(matstats)
            }

            #Limit number of features to requested number or number available
            rowcutoff <- rowcutoff[1:(min(topcats, length(rowcutoff)))]

            if (any(c(is.na(rowcutoff), (length(rowcutoff) == 0)))){
                #abort, nothing is left over
                flog.warn("None of the wanted features were found in SummarizedExperiment object when using the current p-value filtration parameters.")

                return(NULL)
            }

            matstats <- matstats[rowcutoff, , drop = FALSE]

            #Under MaAsLin 3 the default minl2fc only makes sense for the abundance coefficient of a
            #categorical comparison; a slope per unit, or a prevalence or joint coefficient, is something else.
            #An explicit minl2fc is honoured. This mirrors plot_relabund_heatmap and plot_volcano.
            minl2fc_here <- presetlist$minl2fc
            if (use_maaslin && !minl2fc_given && !is.null(minl2fc_here) && (identical(maaslin_info$test, "continuous") || (maaslin_model != "abundance"))){
                flog.info(paste0("MaAsLin 3 ", if (identical(maaslin_info$test, "continuous")) "slope per unit" else paste0(maaslin_model, " model coefficient"), ": the default minl2fc = ", minl2fc_here, " is stood down. Pass minl2fc explicitly to filter on the coefficient."))
                minl2fc_here <- NULL
            }

            #Filter by l2fc if applicable
            #SINGLE_GROUP: no l2fc exists without a two-class comparison; skip.
            if (!single_group && all(c((!is.null(minl2fc_here)), ("absl2fc" %in% colnames(matstats))))){

                matstats <- subset(matstats, absl2fc >= minl2fc_here)

                if (nrow(matstats) < 1){
                    #abort, nothing is left over
                    flog.warn("None of the wanted features were found in the SummarizedExperiment object when using the current log2 foldchange filtration parameters.")

                    return(NULL)
                }
            }

            #Filter by correlation coefficient, if applicable
            #SINGLE_GROUP: no correlation without a continuous compareby; skip.
            if (!single_group && all(c((!is.null(presetlist$minabscorrcoeff)), ("abscorrel" %in% colnames(matstats))))){
                matstats <- subset(matstats, abscorrel >= presetlist$minabscorrcoeff)

                if (nrow(matstats) < 1){
                    #abort, nothing is left over
                    flog.warn("None of the wanted features were found in the SummarizedExperiment object when using the current absolute correlation coefficient filtration parameters.")

                    return(NULL)
                }
            }

            #Redefine countmat to include only features matching filtering criteria
            countmat <- countmat[rownames(matstats), , drop = FALSE]

            if ("GenomeCompleteness" %in% names(assays(currobj))){
                #Subset by row name; the comma before drop = FALSE is essential so this stays
                #a matrix. Without it, R treats "drop" as a column index and, when matstats has
                #few rows, collapses genomecompletenessdf to a vector. t(as.matrix()) then makes
                #a 1-row matrix and assigning rownames(matstats) (length > 1) onto it throws
                #"length of 'dimnames' [1] not equal to array extent".
                genomecompletenessdf <- genomecompletenessdf[rownames(matstats), , drop = FALSE]
            } else {
                genomecompletenessdf <- NULL
            }

        } else {

            #abort, nothing is left over
            flog.warn("None of the wanted features were found in SummarizedExperiment object when using the current filtration parameters.")

            return(NULL)
        }

        #Now, for the tricky bit of stratifying by taxa
        stratify_by_taxlevel <- stratify_by_taxlevel_requested
        if (!is.null(stratify_by_taxlevel)){
            if (stratify_by_taxlevel == TRUE){
                stratify_by_taxlevel <- "LKT"
            }

            if (stratify_by_taxlevel == FALSE){
                stratify_by_taxlevel <- NULL
            }

            if (aggregatefeatures == TRUE){
                featnamesforsubset <- originalwantedfeatures
            } else {
                featnamesforsubset <- rownames(countmat)
            }

            #See if current SummarizedExperiment object allows for stratification by taxa. Both
            #halves of the payload are required: the matrices in metadata hold the values, but
            #the row pointers live in the SparseIndex assay, and retrieve_features_by_taxa needs
            #both. Checking only for the matrix used to let an object with half the payload
            #through to a much less informative failure deeper in.
            if (all(c("allfeaturesbytaxa_matrix") %in% names(metadata(currobj))) && ("SparseIndex" %in% names(assays(currobj)))){
                taxsplit_list <- retrieve_features_by_taxa(FuncExpObj = currobj, glomby = stratify_by_taxlevel, only_allow_CSBs = only_allow_CSBs, PPM_normalize_to_bases_sequenced = PPM_normalize_to_bases_sequenced, assay_for_matrix = "BaseCounts", wantedfeatures = featnamesforsubset, wantedsamples = colnames(countmat), asPPM = TRUE, append_metatada = TRUE, PPMthreshold = 0, include_samples_with_zero = TRUE, return_taxonomy_table = TRUE)
                taxsplit <- taxsplit_list$taxsplit

                #SINGLE_GROUP: assign a constant Compareby so the stratified plotting works unchanged.
                if (single_group){
                    taxsplit$Compareby <- single_group_label
                } else {
                    taxsplit$Compareby <- taxsplit[ , which(colnames(taxsplit) == compareby)]
                }

                LKTcolumns <- colnames(taxsplit)[!(colnames(taxsplit) %in% unique(c(colnames(curr_pt), c("Sample", "Accession", "Compareby"))))]

                #Fix taxsplit, if aggregating
                if (aggregatefeatures == TRUE){
                    aggtaxsplit <- NULL
                    for (smpl in unique(taxsplit$Sample)){
                        taxsplitsmpl <- subset(taxsplit, Sample == smpl)
                        taxvalues <- as.matrix(taxsplitsmpl[ , LKTcolumns])
                        aggtaxvalues <- colSums(taxvalues)
                        aggtaxvalues <- t(as.matrix(aggtaxvalues))
                        rownames(aggtaxvalues) <- aggregatefeatures_label
                        aggtaxvalues <- as.data.frame(aggtaxvalues)
                        aggtaxsplitsmpl <- cbind((taxsplitsmpl[1, colnames(taxsplitsmpl)[!(colnames(taxsplitsmpl) %in% LKTcolumns)]]), aggtaxvalues)
                        aggtaxsplitsmpl[which(colnames(aggtaxsplitsmpl) == "Accession")] <- aggregatefeatures_label
                        aggtaxsplit <- rbind(aggtaxsplit, aggtaxsplitsmpl)
                    }
                    taxsplit <- aggtaxsplit
                }

            } else {
                #Degrade gracefully: draw the unstratified plots rather than dying. Previously
                #this branch warned and then fell straight through to code which used taxsplit,
                #so the warning was immediately followed by "object 'taxsplit' not found".
                flog.warn("Current SummarizedExperiment object does not contain the necessary data for stratifying this function by taxonomy (this requires a functional analysis built with the JAMSbeta -u option). Proceeding without taxonomic stratification.")
                stratify_by_taxlevel <- NULL
            }
        }

        flog.info("Plotting results...")
        flog.info(paste("There are", nrow(countmat), "features to plot."))

        for (feat in rownames(countmat)){
            dat <- data.frame(Sample = classesdf$Sample, PPM = as.numeric(countmat[feat, classesdf$Sample]), Compareby = classesdf$cl, stringsAsFactors = FALSE)
            rownames(dat) <- dat$Sample

            #if there is an explicit order to compareby then set it to that
            if (!single_group && !is.null(compareby_order)){
                dat$Compareby <- factor(dat$Compareby, levels = compareby_order)
            }

            if (!is.null(shapeby)){
                dat$Shape <- curr_pt[rownames(dat) , shapeby]
            }

            if (!is.null(fillby)){
                dat$Fill <- curr_pt[rownames(dat) , fillby]
            }

            if (!is.null(connectby)){
                dat$Connect <- curr_pt[rownames(dat) , connectby]
            }

            if (!is.null(colourby)){
                if (colourby == "GenomeCompleteness"){
                    pctgencompdf <- t(genomecompletenessdf) * 100
                    dat$Colour <- pctgencompdf[rownames(dat), feat]
                    #cap to 400%
                    dat$Colour[which(dat$Colour > 400)] <- 400
                } else if (colourby == "PctFromCtgs"){
                    pctctgsdf <- t(PctFromCtgsdf)
                    dat$Colour <- pctctgsdf[rownames(dat), feat]
                } else {
                    dat$Colour <- curr_pt[rownames(dat) , colourby]
                }
            }

            #Start building a plot
            p <- ggplot(dat, aes(x = Compareby, y = PPM))

            #SINGLE_GROUP: force a boxplot path; there is no spearman/pearson scatter without compareby.
            if (!single_group && ((matstats$Method[1] %in% c("spearman", "pearson")) || identical(maaslin_info$test, "continuous"))){
                #Make a scatterplot
                p <- p + geom_point()
                #Not under MaAsLin 3: this is a plain linear fit to raw PPM, zeros included, which can slope the
                #opposite way to the MaAsLin 3 coefficient (log2 abundance where present) printed above it.
                if (!use_maaslin){
                    p <- p + geom_smooth(method = lm, aes(group=1), se = FALSE)
                }
                if (!(is.null(shapeby))){
                    p <- p + aes(shape = Shape)
                    p <- add_shape_to_plot_safely(p = p, shapevec = dat$Shape, shapeby = shapeby, cdict = cdict)
                }
                rotang <- 0

            } else {
                #Code for a boxplot
                if (length(compare_classes) < nrow(curr_pt)){
                    jitfact <- -( 0.3 / nrow(colData(currobj))) * (length(compare_classes)) + 0.25
                } else {
                    jitfact <- 0
                }

                if (!overlay_boxplot){
                    p <- p + geom_boxplot(outlier.shape = NA)
                }

                #Jitter only if not connecting samples across boxplot
                if (!is.null(connectby)){
                    jitfact <- 0
                }

                if (!(is.null(shapeby))){
                    p <- p + geom_jitter(position = position_jitter(width = jitfact, height = 0.0), aes(shape = Shape))
                    p <- add_shape_to_plot_safely(p = p, shapevec = dat$Shape, shapeby = shapeby, cdict = cdict)
                } else {
                    p <- p + geom_jitter(position = position_jitter(width = jitfact, height = 0.0))
                }

                if (overlay_boxplot){
                    p <- p + geom_boxplot(outlier.shape = NA)
                }

                #SINGLE_GROUP: only add significance comparisons when there is a real comparison.
                #Not under MaAsLin 3: these brackets are always Wilcoxon, and would contradict the subtitle.
                if (use_maaslin){
                    #nothing: the MaAsLin 3 statistics are in the subtitle
                } else if (!single_group && (length(compare_classes) > 1) && (length(compare_classes) <= max_pairwise_cats)){
                    if (is.null(signiflabel)){
                        signiflabel <- "p.format"
                    }
                    #Add pval
                    my_comparisons <- combn(compare_classes, m = 2, simplify = FALSE)
                    p <- p + stat_compare_means(method = "wilcox.test", comparisons = my_comparisons, label = signiflabel)
                } else if (!single_group){
                    flog.warn("There are too many combinations to plot significance.")
                }
                rotang <- 90
            }

            if (!is.null(fillby)){
                p <- p + aes(fill = Fill)
                #if there is a colour dictionary, then use that
                if (!(is.null(cdict))){
                    ct <- cdict[[fillby]]
                    groupcols <- setNames(as.character(ct$Colour), as.character(ct$Name))
                    p <- p + scale_fill_manual(values = groupcols)
                }
            }

            if (!is.null(colourby)){
                p <- p + aes(colour = Colour)

                if (colourby == "GenomeCompleteness"){
                    p <- p + scale_fill_gradientn(aesthetics = "colour", colours = c("white", "forestgreen", "blue", "firebrick1", "black"),  values = scales::rescale(c(0, 100, 200, 300, 400), to = c(0, (400/max(dat$Colour)))))
                } else {
                    if (is.numeric(dat$Colour)){
                        p <- p + scale_color_gradient(low = "blue", high = "red")
                    } else {
                        #if there is a colour dictionary, then use that
                        if (!(is.null(cdict))){
                            ct <- cdict[[colourby]]
                            groupcols <- setNames(as.character(ct$Colour), as.character(ct$Name))
                            p <- p + scale_color_manual(values = groupcols)
                        } else {
                            #Use colour table if available
                            if ("ctable" %in% names(metadata(currobj))){
                                colour_classes <- sort(unique(dat$Colour))
                                colourshave <- colour_classes[colour_classes %in% rownames(metadata(currobj)$ctable)]
                                cores <- as.vector(rainbow(length(colour_classes)))
                                names(cores) <- colour_classes
                                cores[colourshave] <- metadata(currobj)$ctable[colourshave, "Hex"]
                                p <- p + scale_color_manual(values = cores)
                            }
                        }
                    }
                }
            }

            if (!is.null(connectby)){
                p <- p + geom_line(aes(group=Connect))
            }

            #Deal with titles and legends
            if (!is.null(facetby)){
                if (wrap_facet){
                    p <- p + facet_wrap( ~ Facetby)
                } else {
                    p <- p + facet_grid( ~ Facetby)
                }
            }

            p <- p + theme_minimal()
            #Build plot title
            #SINGLE_GROUP: no statistics to report; build a descriptive spread-only subtitle.
            if (single_group){
                nsampmsg <- paste0("n = ", ncol(countmat), " samples (single group, no comparison)")
                stattit <- paste(nsampmsg, ffeatmsg, sep = " | ")
            } else if (use_maaslin){
                #MaAsLin 3: the model, both kinds of adjusted p-value, and the coefficient with its meaning
                up_class <- if (isTRUE(as.logical(invertbinaryorder))) compare_classes[2] else compare_classes[1]
                mdesc <- paste0("MaAsLin 3, ", maaslin_model, " model", if (identical(maaslin_info$test, "group")) ", group test" else "")
                stattit <- paste(mdesc, paste0("pval=", signif(matstats[feat, "pval"], 3)), paste0("padj_fdr=", signif(matstats[feat, "padj_fdr"], 3)), paste0("qval_maaslin=", signif(matstats[feat, "qval_maaslin"], 3)), sep = " | ")
                model_txt <- maaslin_info$model_formula
                if (!is.null(wilcox_paired_by)){
                    model_txt <- gsub("pairing variable (wilcox_paired_by)", wilcox_paired_by, model_txt, fixed = TRUE)
                }
                stattit <- paste(stattit, paste0("Model: ", model_txt, " | n = ", maaslin_info$n_samples, " | ", ffeatmsg), sep = "\n")
                #MaAsLin 3 flags fits it does not trust in its error column, and leaves them out of its own FDR
                #correction (hence qval_maaslin = NA). Say so on the panel rather than let the p-value stand alone.
                errcols <- switch(maaslin_model, abundance = "error_abundance", prevalence = "error_prevalence", joint = c("error_abundance", "error_prevalence"))
                errtxt <- unlist(lapply(intersect(errcols, colnames(matstats)), function(ec){ as.character(matstats[feat, ec]) }))
                errtxt <- errtxt[!is.na(errtxt) & nzchar(errtxt)]
                if (length(errtxt) > 0){
                    errtxt <- paste(unique(errtxt), collapse = "; ")
                    if (nchar(errtxt) > 110){
                        errtxt <- paste0(substr(errtxt, 1, 107), "...")
                    }
                    if (isTRUE(matstats[feat, "maaslin_fit_flagged"])){
                        stattit <- paste(stattit, paste0("MaAsLin 3 fit warning; excluded from the FDR correction, as MaAsLin 3 excludes it from its own: ", errtxt), sep = "\n")
                    } else {
                        stattit <- paste(stattit, paste0("MaAsLin 3 note: ", errtxt), sep = "\n")
                    }
                }
                if ("l2fc" %in% colnames(matstats)){
                    coefword <- if (maaslin_model == "prevalence") "prevalence coefficient (log-odds)" else "coefficient (log2)"
                    if (identical(maaslin_info$test, "continuous")){
                        coefmeaning <- paste0("positive means ", if (maaslin_model == "prevalence") "more often present" else "more abundant", " as ", compareby, " increases (slope per unit)")
                    } else {
                        coefmeaning <- paste("positive means increased in", up_class)
                    }
                    stattit <- paste(stattit, paste0("MaAsLin 3 ", coefword, "=", signif(matstats[feat, "l2fc"], 3), " | ", coefmeaning), sep = "\n")
                }
            } else {
                overallpmeth <- matstats[feat, "Method"]
                overallp <- paste0("pval=", round(matstats[feat, "pval"], 4))
                overalladjp <- paste0("padj_fdr=", round(matstats[feat, "padj_fdr"], 4))
                if("stat" %in% colnames(matstats)){
                    overallstat <- paste0("stat=", round(matstats[feat, "stat"], 4))
                } else {
                    overallstat <- NULL
                }
                stattit <- paste(overallpmeth, overallp, overalladjp, overallstat, ffeatmsg, sep = " | ")

                if ("correl" %in% colnames(matstats)){
                    correlstat <- paste0("corr_coeff=", round(matstats[feat, "correl"], 3))
                    stattit <- paste(stattit, correlstat, sep = "\n")
                }

                if ("l2fc" %in% colnames(matstats)){
                    l2fcmsg <- paste0("Log2FC=", round(matstats[feat, "l2fc"], 3))
                    #Respect invertbinaryorder, which calculate_matrix_stats applies to the sign of l2fc
                    l2fcmeaning <- paste("Positive l2fc means increased in", if (isTRUE(as.logical(invertbinaryorder))) compare_classes[2] else compare_classes[1])
                    l2fcmsg <- paste(l2fcmsg, l2fcmeaning, sep = " | ")
                    stattit <- paste(stattit, l2fcmsg, sep = "\n")
                }
            }

            #Add description to feature, if applicable
            if (!(analysis %in% taxonomic_spaces)){
                featdesc <- rowData(currobj)[feat, "Description"]
                featname <- paste(feat, featdesc)
            } else {
                featname <- feat
            }

            msgs <- c(maintit, featname, stattit)
            plotit <- paste0(msgs, collapse = "\n")

            p <- p + ggtitle(plotit)

            if (!(is.null(colourby))){
                p <- p + labs(colour = colourby)
            }

            if (!(is.null(shapeby))){
                p <- p + labs(shape = shapeby)
            }

            if (log2tran_main_plot == TRUE){
                ytit <- "Relative Abundance in PPM"
                p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(base = 2), breaks = scales::trans_breaks("log2", function(x) {((2 ^ x) - 1)}), labels = scales::trans_format("log2", function(x) {((2 ^ x) - 1)}))
            } else {
                ytit <- "Relative Abundance in PPM"
                if (!is.null(y_axis_range)){
                    p <- p + expand_limits(y=c(0, y_axis_range))
                }
            }

            #SINGLE_GROUP: label the x-axis meaningfully when there is no compareby.
            xtit <- if (single_group) single_group_label else compareby
            p <- p + labs(x = xtit, y = ytit)
            p <- p + theme(axis.text.x = element_text(angle = rotang, size = rel(1), colour = "black"))
            p <- p + theme(plot.title = element_text(size = 10))

            if (!return_plots){
                #print plot on the fly
                print(p)
            }

            gvec[[plotcount]] <- p
            names(gvec)[plotcount] <- paste(maintit, feat, sep = " | ")
            plotcount <- plotcount + 1

            if (all(c(dump_interpro_descriptions_to_plot, analysis == "Interpro"))){
                data(InterproDict)
                infotable <- as.data.frame(t(as.data.frame(InterproDict[feat, c("Abstract", "Citations")])))
                if (nchar(paste0(InterproDict[feat, c("Abstract", "Citations")], collapse = "")) > 2500){
                    fontsize <- 7
                } else {
                    fontsize <- 10
                }
                print_table(tb = infotable, tabletitle = paste0(InterproDict[feat, c("Accession", "Description")], collapse = " "), fontsize = fontsize, numrows = 20)
            }

            if (!is.null(stratify_by_taxlevel)){

                currtaxsplit <- subset(taxsplit, Accession == feat)
                #Maintain only relevant columns
                annot_cols <- c("Compareby", "Shape", "Fill", "Connect", "Colour")[c("Compareby", "Shape", "Fill", "Connect", "Colour") %in% colnames(currtaxsplit)]
                LKTcolumns <- colnames(currtaxsplit)[!(colnames(currtaxsplit) %in% unique(c(colnames(curr_pt), "Accession", annot_cols)))]
                LKTsToKeep <- names(which(colSums(currtaxsplit[ , LKTcolumns]) > 0))
                currtaxsplit <- currtaxsplit[ , c("Sample", "Accession", annot_cols, LKTsToKeep)]

                #Determine how the stratified information is going to be plot
                if (use_cladogram_for_stratification != TRUE){
                    p <- NULL
                    dat <- NULL
                    currtaxsplitgrp <- currtaxsplit
                    LKTcolumns <- colnames(currtaxsplitgrp)[!(colnames(currtaxsplitgrp) %in% unique(c(colnames(curr_pt), c("Sample", "Accession", "Compareby", "Shape", "Fill", "Connect", "Colour"))))]

                    #Eliminate empties
                    LKTsToKeep <- names(which(colSums(currtaxsplitgrp[ , LKTcolumns]) > 0))
                    currtaxsplitgrp <- currtaxsplitgrp[ , c("Sample", LKTsToKeep)]
                    dat <- currtaxsplitgrp %>% gather(Taxon, PPM, 2:ncol(currtaxsplitgrp))

                    #Start building a plot
                    dat <- left_join(dat, as.data.frame(curr_pt), by = "Sample")

                    #SINGLE_GROUP: constant Compareby when there is no compareby variable.
                    if (single_group){
                        dat$Compareby <- single_group_label
                    } else {
                        dat$Compareby <- dat[ , which(colnames(dat) == compareby)]
                    }

                    #if there is an explicit order to compareby then set it to that
                    if (!single_group && !is.null(compareby_order)){
                        dat$Compareby <- factor(dat$Compareby, levels = compareby_order)
                    }

                    if (!(is.null(shapeby))){
                        dat$Shape <- dat[ , which(colnames(dat) == shapeby)]
                    }
                    if (!(is.null(colourby))){
                        dat$Colour <- dat[ , which(colnames(dat) == colourby)]
                    }

                    #Order and aggregate if more than 30
                    tally <- aggregate(PPM ~ Taxon, data = dat, FUN = "sum")
                    tally <- tally[order(tally$PPM, decreasing = TRUE), ]

                    if (return_taxon_stratification_df){
                        gvec[[plotcount]] <- as.data.frame(dat)
                        names(gvec)[plotcount] <- paste("Taxonomic_stratification_of", feat, sep = "_")
                        plotcount <- plotcount + 1
                    }

                    orddat <- NULL
                    for (Txn in tally$Taxon[1:min(maxnumtaxa, nrow(tally))]){
                        datsplit <- subset(dat, Taxon == Txn)
                        orddat <- rbind(orddat, datsplit)
                    }
                    #Aggregate if there are leftovers
                    if (nrow(tally) > maxnumtaxa){
                        TaxaToAgg <- tally[maxnumtaxa:nrow(tally), ]$Taxon
                        datremainder <- subset(dat, Taxon %in% TaxaToAgg)
                        remaindertally <- aggregate(PPM ~ Sample, data = datremainder, FUN = "sum")
                        remaindertally$Taxon <- "Other_Taxa"
                        datremainder$Taxon <- NULL
                        datremainder$PPM <- NULL
                        datremainder <- datremainder[!(duplicated(datremainder)), ]
                        aggremainder <- left_join(remaindertally, datremainder, by = "Sample")
                        orddat <- rbind(orddat, aggremainder[ , colnames(orddat)])
                    }

                    dat <- orddat

                    dat$Taxon <- factor(dat$Taxon, levels = unique(dat$Taxon))

                    if (!(is.null(colourby))){
                        dat$Colour <- dat[ , which(colnames(dat) == colourby)]
                    }

                    p <- ggplot(dat, aes(x = Taxon, y = PPM))

                    if (!overlay_boxplot){
                            p <- p + geom_boxplot(outlier.shape = NA)
                    }

                    #Rescale to exclude outliers
                    if (!is.null(rescale_axis_quantiles)){
                        p <- p + scale_y_continuous(limits = quantile(dat$PPM, rescale_axis_quantiles))
                    }

                    if ((length(unique(dat$Taxon))) < (nrow(dat))){
                        jitfact <- -( 0.3 / (nrow(dat))) * (length(unique(dat$Taxon))) + 0.25
                    } else {
                        jitfact <- 0
                    }

                    if (plot_points_on_taxonomy == TRUE){
                        if (!(is.null(shapeby))){
                            p <- p + geom_jitter(position = position_jitter(width = jitfact, height = 0.0), aes(shape = Shape))
                            p <- add_shape_to_plot_safely(p = p, shapevec = dat$Shape, shapeby = shapeby, cdict = cdict)
                        } else {
                            p <- p + geom_jitter(position = position_jitter(width = jitfact, height = 0.0))
                        }
                    }

                    if (overlay_boxplot){
                            p <- p + geom_boxplot(outlier.shape = NA)
                    }

                    if (!is.null(colourby)){
                        p <- p + aes(colour = Colour)

                        if (colourby == "GenomeCompleteness"){
                            p <- p + scale_fill_gradientn(aesthetics = "colour", colours = c("white", "forestgreen", "blue", "firebrick1", "black"),  values = scales::rescale(c(0, 100, 200, 300, 400), to = c(0, (400/max(dat$Colour)))))
                        } else {
                            if (is.numeric(dat$Colour)){
                                p <- p + scale_color_gradient(low = "blue", high = "red")
                            } else {
                                #if there is a colour dictionary, then use that
                                if (!(is.null(cdict))){
                                    ct <- cdict[[colourby]]
                                    groupcols <- setNames(as.character(ct$Colour), as.character(ct$Name))
                                    p <- p + scale_color_manual(values = groupcols)
                                } else {
                                    #Use colour table if available
                                    if ("ctable" %in% names(metadata(currobj))){
                                        colour_classes <- sort(unique(dat$Colour))
                                        colourshave <- colour_classes[colour_classes %in% rownames(metadata(currobj)$ctable)]
                                        cores <- as.vector(rainbow(length(colour_classes)))
                                        names(cores) <- colour_classes
                                        cores[colourshave] <- metadata(currobj)$ctable[colourshave, "Hex"]
                                        p <- p + scale_color_manual(values = cores)
                                    }
                                }
                            }
                        }
                    }

                    if (horizontal == TRUE){
                        p <- p + coord_flip()
                    }

                    #SINGLE_GROUP: no need to facet by a constant single group.
                    if (!single_group){
                        if (wrap_facet){
                            p <- p + facet_wrap( ~ Compareby)
                        } else {
                            p <- p + facet_grid( ~ Compareby)
                        }
                    }

                    p <- p + theme_minimal()
                    p <- p + theme(panel.background = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_rect(colour = "black", fill = NA, linewidth = 1))
                    plotitstrat <- paste0(c(maintit, featname), collapse = "\n")

                    p <- p + ggtitle(plotitstrat)

                    if (!(is.null(colourby))){
                        p <- p + labs(colour = colourby)
                    }

                    if (!(is.null(shapeby))){
                        p <- p + labs(shape = shapeby)
                    }

                    if (log2tran_strat_plot == TRUE){
                        ytit <- "Relative Abundance in PPM"
                        p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(base = 2))

                    } else {
                        ytit <- "Relative Abundance in PPM"
                    }
                    p <- p + labs(x = "Contributing Taxon", y = ytit)

                    p <- p + theme(axis.text.x = element_text(colour = "black", angle = rotang, size = rel(0.85)))
                    p <- p + theme(plot.title = element_text(size = 10))

                } else {
                    #use cladogram stratification plotting function
                    plotitstrat <- paste0(c(maintit, featname), collapse = "\n")
                    data(PhyCols)
                    p <- plot_taxsplit_tree(taxsplit_df = currtaxsplit, strat_tt = taxsplit_list$taxtable, layout = "rectangular", taxon_hilight_palette = PhyCols, low_col = "#fbfbfc", high_col = "#1b0178", show_prevalence = show_prevalence_in_cladogram, plotitstrat = plotitstrat)
                }#End if statement for plotting as boxplot or cladogram

                if (!return_plots){
                    #print plot on the fly
                    print(p)
                }
                #Bank plot to gvec
                gvec[[plotcount]] <- p
                names(gvec)[plotcount] <- paste(maintit, feat, stratify_by_taxlevel, sep = " | ")
                plotcount <- plotcount + 1
            }#End conditional of stratifying by taxonomy
        }#End loop for plotting each feature
    }#End loop for each subset

    if (return_plots){
        #Return plots, as nothing was printed
        return(gvec)
    }
}