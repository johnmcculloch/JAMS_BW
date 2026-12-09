#' calculate_matrix_stats(countmatrix = NULL, uselog = NULL, statsonlog = TRUE, stattype = NULL, classesdf = NULL, invertbinaryorder = FALSE, fun_for_l2fc = "geom_mean", threshPA = 0, numthreads = 1, nperm = 10000, paired = FALSE, covariatesdf = NULL, compareby_label = NULL, phenolabels = NULL, depth = NULL, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, maaslin_compareby_type = "auto", class_to_ignore = "N_A")
#'
#' Returns a data frame with the statistics for a feature count matrix, one row per feature, ordered by highest variance or by ascending p-value. Every row of countmatrix comes back, carrying NA statistics where no test was possible; such rows are excluded from the multiple-testing denominator. Used internally by plot_relabund_heatmap, plot_relabund_features, plot_volcano and plot_correlation_heatmap.
#'
#' @param countmatrix Numeric matrix, features as rows and samples as columns.
#' @param uselog Logical. Whether countmatrix is in log2(x + 1) space.
#' @param statsonlog Logical. If uselog is TRUE and statsonlog is FALSE, the matrix is transformed back from log2 before testing.
#' @param stattype One of "variance", "auto", "PA", "binary", "anova", "permanova", "spearman", "pearson" or "maaslin3". "auto" chooses variance (no classesdf), ANOVA (more than two classes, or a continuous variable) or the Mann-Whitney-Wilcoxon test (two classes). "maaslin3" hands the comparison to MaAsLin 3 (see maaslin3_matrix_stats) and requires the optional Bioconductor package maaslin3.
#' @param classesdf Data frame from make_classes_df, with columns Sample and cl, and optionally wilcox_pairs (whose presence requests a paired test, or, under stattype "maaslin3", a random intercept per pair).
#' @param invertbinaryorder Logical. By default a positive l2fc means the feature is higher in the alphabetically first class. TRUE reverses this.
#' @param fun_for_l2fc Either "geom_mean" (geometric mean of value + 1) or the name of a function used to summarise each group for the log2 fold change.
#' @param threshPA Value at or above which a feature is considered present, for stattype "PA". Default is 0, meaning any value above zero.
#' @param numthreads Number of threads, used by the PERMANOVA test and passed to MaAsLin 3 where the installed version accepts it.
#' @param nperm Number of permutations for the PERMANOVA test.
#' @param paired Unused. Retained so that existing calls do not break; pairing is requested through a wilcox_pairs column in classesdf.
#' @param covariatesdf stattype "maaslin3" only. Optional data frame, rownames being sample names, whose columns are added to the model as fixed-effect covariates. Must not contain columns called cl or wilcox_pairs.
#' @param compareby_label stattype "maaslin3" only. The name of the comparison variable, used in log messages and in the full MaAsLin 3 results instead of "cl".
#' @param phenolabels stattype "maaslin3" only. Optional phenolabels table (metadata(SEobj)$phenolabels) used to honour declared variable types when deciding whether a covariate is continuous.
#' @param depth stattype "maaslin3" only. Optional numeric vector of sequencing depth named by sample. If given, log10(depth) is added to the model as a covariate.
#' @param maaslin_model stattype "maaslin3" only. Which MaAsLin 3 model supplies the pval column: "abundance" (default), "prevalence", or "joint".
#' @param maaslin_args stattype "maaslin3" only. Named list of further arguments for maaslin3::maaslin3(). Arguments that would filter features, or that JAMS sets itself, are refused with a warning.
#' @param maaslin_output_dir stattype "maaslin3" only. If NULL (default), MaAsLin 3 writes to a temporary folder which is deleted afterwards. Otherwise its output files are kept in this folder.
#' @param maaslin_compareby_type stattype "maaslin3" only. "auto" (default) decides whether the comparison variable is continuous by the usual JAMS rule (readable as numbers and more than two distinct values); "categorical" or "continuous" force it, which callers that have already decided (plot_volcano) use.
#' @param class_to_ignore stattype "maaslin3" only. Values treated as missing in the comparison variable and covariates. Default is "N_A".
#' @export

calculate_matrix_stats <- function(countmatrix = NULL, uselog = NULL, statsonlog = TRUE, stattype = NULL, classesdf = NULL, invertbinaryorder = FALSE, fun_for_l2fc = "geom_mean", threshPA = 0, numthreads = 1, nperm = 10000, paired = FALSE, covariatesdf = NULL, compareby_label = NULL, phenolabels = NULL, depth = NULL, maaslin_model = "abundance", maaslin_args = list(), maaslin_output_dir = NULL, maaslin_compareby_type = "auto", class_to_ignore = "N_A"){

    #MaAsLin 3 is a separate engine with its own typing, filtering and output mapping, so it is
    #dispatched before any of the logic below touches classesdf (which would, for instance,
    #coerce numeric-looking class labels to numbers).
    if (identical(stattype, "maaslin3")){
        if (is.null(classesdf)){
            stop("stattype = \"maaslin3\" needs a classesdf naming the comparison variable. See make_classes_df.")
        }
        #MaAsLin 3 applies its own log transform, so a log2 matrix is always transformed back,
        #whatever statsonlog says; statsonlog only has meaning for the JAMS tests.
        if (isTRUE(uselog)){
            flog.info("stattype = \"maaslin3\": transforming the log2 matrix back to linear values, since MaAsLin 3 applies its own log transform. statsonlog is ignored.")
            countmatrix <- convert_matrix_log2(mat = countmatrix, transformation = "from_log2")
        }
        md <- data.frame(cl = as.character(classesdf$cl), row.names = rownames(classesdf), stringsAsFactors = FALSE)
        random_effects <- NULL
        if ("wilcox_pairs" %in% colnames(classesdf)){
            md$wilcox_pairs <- as.character(classesdf$wilcox_pairs)
            random_effects <- "wilcox_pairs"
        }
        covariates <- NULL
        if (!is.null(covariatesdf)){
            if (any(c("cl", "wilcox_pairs") %in% colnames(covariatesdf))){
                stop("covariatesdf must not contain columns called cl or wilcox_pairs; those names are reserved for the comparison variable and the pairing variable.")
            }
            missing_cov_samples <- setdiff(rownames(md), rownames(covariatesdf))
            if (length(missing_cov_samples) > 0){
                stop(paste0("covariatesdf has no row for ", length(missing_cov_samples), " sample(s) of classesdf, e.g. ", paste0(utils::head(missing_cov_samples, 5), collapse = ", "), "."))
            }
            for (cv in colnames(covariatesdf)){
                md[[cv]] <- as.character(covariatesdf[rownames(md), cv])
            }
            covariates <- colnames(covariatesdf)
        }
        term_labels <- c(cl = if (is.null(compareby_label)) "cl" else as.character(compareby_label)[1], wilcox_pairs = "pairing variable (wilcox_paired_by)")
        mres <- maaslin3_matrix_stats(countmatrix = countmatrix, metadata_df = md, compareby = "cl", adjust_for = covariates, random_effects = random_effects, term_labels = term_labels, compareby_type = maaslin_compareby_type, phenolabels = phenolabels, depth = depth, invertbinaryorder = invertbinaryorder, maaslin_model = maaslin_model, fun_for_l2fc = fun_for_l2fc, maaslin_args = maaslin_args, maaslin_output_dir = maaslin_output_dir, numthreads = numthreads, class_to_ignore = class_to_ignore)
        matstats <- mres$matstats
        attr(matstats, "maaslin3_info") <- mres$info

        return(matstats)
    }

    #Test for silly stuff
    if ((stattype %in% c("binary", "permanova", "anova", "PA")) && (is.null(classesdf))){
        stop("If rows are to be selected by highest significant difference between classes in a discrete category, you must determine the category using the argument *classesdf*. See the documentation for make_classes_df")
    }

    #Decide if we are comparing anything
    if (!(is.null(classesdf))){
        #Decide if variable is continuous or discrete
        if (can_be_made_numeric(classesdf$cl)){
            numclass <- "continuous"
            classesdf$cl <- as.numeric(classesdf$cl)
        } else {
            #Determine if there are two or more classes
            numclass <- length(unique(classesdf$cl))
        }
        classesvector <- classesdf$cl
        #Ensure same order of samples on counts matrix and classesdf. Should be the same already, but better safe than sorry.
        if (nrow(countmatrix) > 1){
            countmatrix <- countmatrix[ , rownames(classesdf)]
        }

    } else {
        #No comparing, use variance
        numclass <- 0
        classesvector <- NULL
    }

    #If auto, decide what to do
    if (stattype %in% c("auto", "PA")){
        if (is.null(classesdf)){
            stattype <- "variance"
        } else {
            #A continuous (numeric) variable is tested by aov() on its numeric values, which is a
            #one-degree-of-freedom linear regression, and reported as "anova". This used to happen
            #only by accident, through the character comparison "continuous" > 2 (TRUE because
            #digits sort before letters). The outcome is unchanged; it is now explicit.
            if (identical(numclass, "continuous")){
                stattype <- "anova"
            } else if (numclass > 2){
                stattype <- "anova"
            } else if (numclass == 2) {
                if (stattype != "PA"){
                    stattype <- "binary"
                }
            } else {
                stattype <- "variance"
            }
        }
    }

    if (all(c((uselog == TRUE), (statsonlog == FALSE)))){
        flog.info("Transforming log2 counts back to raw counts for calculating stats.")
        #log2 transform if applicable
        countmatrix <- convert_matrix_log2(mat = countmatrix, transformation = "from_log2")
    }

    #Every testing branch below ends in adjust_pvalues() (defined after this function), whose
    #multiple-testing denominator is the number of features that actually yielded a p-value.

    #Calculate matrix stats and get new matrix.
    if (stattype == "variance"){

        flog.info("Calculating variance across samples.")
        featStatsSD <- apply(countmatrix, 1, sd)
        featStatsMAD <- apply(countmatrix, 1, mad)
        matstats <- data.frame(SD = as.vector(unlist(featStatsSD)), MAD = as.vector(unlist(featStatsMAD)))
        rownames(matstats) <- rownames(countmatrix)
        matstats <- matstats[order(matstats$SD, decreasing = TRUE), ]
        matstats$Method <- rep("variance", nrow(matstats))
        #Add rank variance to matrix names
        matstats$Rank <- sapply(1:nrow(matstats), function(x) { getOrdinalNumber1(x) })

    } else if (stattype == "binary"){
        if (numclass == 2){
            flog.info("Calculating p-values with Mann-Whitney-Wilcoxon test.")
            flog.info(paste("Log2 fold change will be calculated with the", fun_for_l2fc, "of values within each group."))
        } else {
            stop("To calculate p-values with Mann-Whitney-Wilcoxon test, the comparison variable must have exactly two classes.")
        }

        discretenames <- sort(unique(classesdf$cl))
        pair_wilcox_test <- ("wilcox_pairs" %in% colnames(classesdf))

        #When using paired give a global warning that it may be impossible to calculate exact p-values when there are zeroes, and suppress the warnings for each event.
        if (pair_wilcox_test){
            flog.warn("Using paired test")
            suppressWarnings(comparisons <- lapply(1:nrow(countmatrix), function(rw) { wilcox.test(x = countmatrix[rw, classesdf$Sample[which(classesdf$cl == discretenames[1])]], y = countmatrix[rw, classesdf$Sample[which(classesdf$cl == discretenames[2])]], paired = pair_wilcox_test, exact = TRUE) }))
        } else {
            flog.warn("Using unpaired test")
            #comparisons <- lapply(1:nrow(countmatrix), function(rw) { wilcox.test(x = countmatrix[rw, classesdf$Sample[which(classesdf$cl == discretenames[1])]], y = countmatrix[rw, classesdf$Sample[which(classesdf$cl == discretenames[2])]], paired = pair_wilcox_test) })
            #Revert to formula notation, as it is much, much, much faster, unless the df has less than 2 rows (like when agregating features in plot_relabund_features)
            if (nrow(countmatrix) > 1){
                comparisons <- lapply(1:nrow(countmatrix), function(rw) { wilcox.test(as.numeric(countmatrix[rw, classesdf$Sample]) ~ classesdf$cl) })
            } else {
                #Counts is a single row
                comparisons <- list()
                comparisons[[1]] <- wilcox.test(as.numeric(countmatrix[ , rownames(classesdf)]) ~ classesdf$cl)
            }
        }

        mwstat <- sapply(1:length(comparisons), function(x) { unname(comparisons[[x]]$statistic) } )
        mwpval <- sapply(1:length(comparisons), function(x) { unname(comparisons[[x]]$p.value) } )

        #Get Log2 Fold Change (l2fc)
        getl2fc <- function(countsvec = NULL, classesvector = NULL, discretenames= NULL, method = NULL, countsinlog = NULL){
            #If counts are in log space, transform them back
            if (countsinlog == TRUE){
                countsvecNL <- as.numeric(sapply(countsvec, function (x) { ((2 ^ x) - 1) }))
            } else {
                countsvecNL <- as.numeric(countsvec)
            }
            countsvecG1 <- countsvecNL[which(classesvector == discretenames[1])]
            countsvecG2 <- countsvecNL[which(classesvector == discretenames[2])]
            if(method == "geom_mean"){
                statscountsvecG1 <- exp(mean(log(as.numeric(countsvecG1 + 1))))
                statscountsvecG2 <- exp(mean(log(as.numeric(countsvecG2 + 1))))
            } else {
                statscountsvecG1 <- get(method)(countsvecG1)
                statscountsvecG2 <- get(method)(countsvecG2)
            }

            #Same arithmetic as gtools::foldchange2logratio(gtools::foldchange(num, denom), base = 2), inlined to drop gtools.
            fc <- ifelse(statscountsvecG1 < statscountsvecG2, -statscountsvecG2 / statscountsvecG1, statscountsvecG1 / statscountsvecG2)
            l2fc <- log(ifelse(fc < 0, 1 / -fc, fc), base = 2)
            if (is.na(l2fc)){
                l2fc <- 0
            }

            return(l2fc)
        }

        l2fc <- sapply(1:nrow(countmatrix), function(x) { getl2fc(countsvec = countmatrix[x, ], classesvector = classesvector, discretenames = discretenames, countsinlog = uselog, method = fun_for_l2fc) })

        if (invertbinaryorder == TRUE){
            l2fc <- (l2fc * -1)
        }
        matstats <- data.frame(pval = as.vector(unlist(mwpval)), stat = as.vector(unlist(mwstat)), l2fc = l2fc)
        rownames(matstats) <- rownames(countmatrix)
        matstats$absl2fc <- abs(matstats$l2fc)

        #Adjust p-values
        adjdf <- adjust_pvalues(matstats = matstats)
        matstats <- cbind(matstats, adjdf)
        matstats <- matstats[order(matstats$pval, decreasing = FALSE), ]
        matstats$Method <- rep("MannWhitneyWilcoxon", nrow(matstats))

        #Add binary directionality information
        matstats$Class_where_increased <- NA
        matstats$Class_where_increased[which(matstats$l2fc == 0)] <- "neither"
        matstats$Class_where_increased[which(matstats$l2fc > 0)] <- discretenames[1:2][c(!invertbinaryorder, invertbinaryorder)]
        matstats$Class_where_increased[which(matstats$l2fc < 0)] <- discretenames[1:2][c(invertbinaryorder, !invertbinaryorder)]

    } else if (stattype %in% c("anova", "permanova")){
        require(parallel)

        if (stattype == "permanova"){
            flog.info("Calculating p-values with permanova. Please be patient...")
            flog.info(paste("Calculating p-values with PERMANOVA using", nperm, "permutations on", numthreads, "threads. Please be patient..."))
            #vegan::adonis() is defunct since vegan 2.7-1 (2025); adonis2(by = "terms") gives the same per-term test.
            mwpval <- sapply(1:nrow(countmatrix), function(x) { vegan::adonis2(countmatrix[x,] ~ classesvector, parallel = numthreads, permutations = nperm, by = "terms")$`Pr(>F)`[1] } )
            #adonis2 is only asked for the p-value here; the statistic column must still exist.
            mwstat <- rep(NA_real_, length(mwpval))
        } else if (stattype == "anova") {
            flog.info("Calculating p-values with ANOVA.")
            comparisons <- lapply(1:nrow(countmatrix), function(x) { summary(aov(countmatrix[x,] ~ classesvector))[[1]] })
            mwstat <- sapply(1:length(comparisons), function(x) { as.numeric(comparisons[[x]]["classesvector", "F value"]) } )
            mwpval <- sapply(1:length(comparisons), function(x) { as.numeric(comparisons[[x]]["classesvector", "Pr(>F)"]) } )
        }

        #Untestable rows (constant or empty across the comparison) keep their NA p-value. They used
        #to be set to 1 here, BEFORE adjust_pvalues(), which made them count as tested hypotheses
        #and re-inflated the multiple-testing denominator on exactly the path (ANOVA, including a
        #continuous compareby) that the 2026-11-19 fix was meant to cover. NA rows sort last.
        matstats <- data.frame(Feature = rownames(countmatrix), pval = as.vector(unlist(mwpval)), stat = as.vector(unlist(mwstat)))

        rownames(matstats) <- rownames(countmatrix)
        #Adjust p-values
        adjdf <- adjust_pvalues(matstats = matstats)
        matstats <- cbind(matstats, adjdf)
        matstats$Feature <- NULL
        matstats <- matstats[order(matstats$pval, decreasing = FALSE), ]
        matstats$Method <- rep(stattype, nrow(matstats))

    } else if (stattype == "PA"){
        if (numclass == 2){
            flog.info(paste("Calculating p-values for presence/absence testing with Fisher's exact test. Threshold for presence is any value >", threshPA))
        } else {
            stop("To calculate p-values for presence/absence testing, the comparison variable must have exactly two classes.")
        }

        discretenames <- sort(unique(classesvector))
        nClass1 = sum(classesvector == discretenames[1])
        nClass2 = sum(classesvector == discretenames[2])

        getPAstats <- function(rownum = NULL, countmatrix = NULL, nClass1 = NULL, nClass2 = NULL, classesvector = NULL, threshPA = threshPA){
            PAvec <- countmatrix[rownum, ]
            if (threshPA != 0){
                PAvec[which(PAvec < threshPA)] <- 0
                PAvec[which(PAvec >= threshPA)] <- 1
            } else {
                PAvec[which(PAvec > 0)] <- 1
            }
            contingencytable <- matrix(ncol = 2, nrow = 2, data = 0)
            contingencytable[1, 1] = sum(PAvec[classesvector == discretenames[1]])
            contingencytable[1, 2] = sum(PAvec[classesvector == discretenames[2]])
            contingencytable[2, 1] = (nClass1 - contingencytable[1, 1])
            contingencytable[2, 2] = (nClass2 - contingencytable[1, 2])
            fisht <- fisher.test(contingencytable, alternative = "two.sided", conf.int = TRUE, conf.level = 0.95)
            fishmat <- cbind(OddsRatio = fisht$estimate, OR95lwr = fisht$conf.int[1], OR95upr = fisht$conf.int[2], pval = fisht$p.value)
            rownames(fishmat) <- rownames(countmatrix)[rownum]

            return(fishmat)
        }

        comparisons <- lapply(1:nrow(countmatrix), function(x) { getPAstats(rownum = x, countmatrix = countmatrix, nClass1 = nClass1, nClass2 = nClass2, classesvector = classesvector, threshPA = threshPA) })
        matstats <- do.call(rbind, comparisons)
        matstats <- as.data.frame(matstats)

        #Adjust p-values
        adjdf <- adjust_pvalues(matstats = matstats)
        matstats <- cbind(matstats, adjdf)
        matstats <- matstats[order(matstats$pval, decreasing = FALSE), ]
        if (invertbinaryorder == TRUE){
            matstats$OddsRatio <- (1 / matstats$OddsRatio)
            matstats$OR95lwr <- (1 / matstats$OR95lwr)
            matstats$OR95upr <- (1 / matstats$OR95upr)
        }
        matstats$Method <- rep("fisher", nrow(matstats))

    } else if (stattype %in% c("spearman", "pearson")){

        corstat <- stattype
        #Either correlate to variable or do pairwise feature comparison
        if (is.null(classesvector)){
            use_method <- "pairwise.complete.obs"
            flog.info(paste("Calculating pairwise correlation coefficients of all features using", use_method))
            tcountmatrix <- t(countmatrix)
            matstats <- stats::cor(tcountmatrix, method = corstat, use = use_method)
        } else {
            comparisons <- lapply(1:nrow(countmatrix), function(x) { cor.test(countmatrix[x, ], classesvector, method = corstat) })
            mwstat <- sapply(1:length(comparisons), function(x) { unname(comparisons[[x]]$estimate) } )
            mwpval <- sapply(1:length(comparisons), function(x) { unname(comparisons[[x]]$p.value) } )

            matstats <- data.frame(correl = mwstat, pval = mwpval)
            matstats$abscorrel <- abs(matstats$correl)
            rownames(matstats) <- rownames(countmatrix)
            #Adjust p-values
            adjdf <- adjust_pvalues(matstats = matstats)
            matstats <- cbind(matstats, adjdf)
            matstats <- matstats[order(matstats$pval, decreasing = FALSE), ]
            matstats$Method <- rep(corstat, nrow(matstats))
        }
    }

    return(matstats)
}


#' adjust_pvalues(matstats = NULL)
#'
#' Internal helper shared by calculate_matrix_stats() and maaslin3_matrix_stats(). Returns a data frame with one padj_<method> column for every method in p.adjust.methods, computed over matstats$pval with the multiple-testing denominator set to the number of features that actually yielded a p-value. See the comment block inside for why. maaslin3_matrix_stats() passes p-values from fits MaAsLin 3 flagged as NA, and their number as n_flagged, purely so that the log says why they are missing.
#' @keywords internal
#' @noRd
#THE MULTIPLE-TESTING DENOMINATOR MUST BE THE NUMBER OF TESTS ACTUALLY PERFORMED.
#
#Every branch below ends in p.adjust(matstats$pval, method = x, n = ...). The n passed used to
#be length(matstats$pval), i.e. one slot for every ROW, including rows whose statistic could
#not be computed and came back NA. R's p.adjust excludes NA p-values from the correction but
#honours whatever n it is given, so those rows were silently inflating every adjusted p-value.
#A row that could not be tested is not a hypothesis, and must not be counted as one.
#
#THIS IS NOT A SMALL CORRECTION. The commonest untestable row is a feature that is absent from
#every sample of the comparison, and such rows are abundant in two ordinary situations which
#compound each other. First, an object accumulates features that are zero throughout whenever
#samples are dropped from it - ExpObjVetting(samplesToKeep), filter_sample_by_class_to_ignore
#and filter_experiment all take a pure column slice and leave behind every feature that
#belonged only to the samples that went. A 178-sample multi-cohort human stool object built
#this way was 68.8% such rows (32124 of 46691). Second, and independently, the subsetby loops
#in plot_relabund_heatmap and plot_volcano, and every panel of compare_within_subsets, pin
#featcutoff = c(0, 0) so that the feature set stays comparable across subsets - which means no
#filtration removes the rows that are empty within the subset being tested.
#
#Measured on that object, the factor by which the Benjamini-Hochberg denominator was inflated:
#  178 samples -> 3.3x     80 -> 5.1x     40 -> 7.1x     20 -> 10.9x     10 -> 16.2x
#Every adjusted p-value in every subset panel was too large by that much, and the smaller the
#subset the worse it got, which is the opposite of what anyone would assume.
#
#THE ROWS THEMSELVES ARE DELIBERATELY NOT DELETED. The old commented-out guard that used to
#sit here, #rowsToKeep <- which(rowSums(countmatrix) > 0), was right to be disabled and must
#not be reinstated. The matrix handed in is usually PPM (plot_relabund_heatmap:321) and getPPM
#rounds to whole PPM, so a real feature carrying thousands of bases but sitting under 0.5 PPM
#in every sample is an all-zero PPM row; deleting those would impose a silent half-PPM
#abundance floor on every heatmap, volcano and correlation plot in the package. It is also
#meaningless on a CLR matrix, where an absent feature is not zero at all and a present one can
#sum below zero. And it would delete rows from matstats, which callers index by name:
#plot_relabund_features would silently drop explicitly requested features, and plot_volcano's
#drop_features_absent_in_all_samples switch would become a no-op in its FALSE direction while
#its log still claimed parity with the heatmap. Correcting n fixes the defect and changes
#nothing else - every row still comes back, carrying its NA where no test was possible.
adjust_pvalues <- function(matstats = NULL, n_flagged = 0){
    n_tested <- sum(!is.na(matstats$pval))
    n_untestable <- (nrow(matstats) - n_tested)
    if (n_untestable > 0){
        if (n_tested < 1){
            flog.warn(paste0("calculate_matrix_stats: not one of the ", nrow(matstats), " features yielded a computable p-value. No correction can be made and every adjusted p-value will be NA. This normally means the comparison is degenerate - check for constant or empty features."))

            n_tested <- nrow(matstats)
        } else {
            flog.warn(sprintf("calculate_matrix_stats: %d of %d features (%.1f%%) yielded no computable p-value, almost always because they are absent, or constant, across every sample in this comparison. They are reported with NA statistics but are EXCLUDED from the multiple-testing denominator, which is therefore %d and not %d. Counting them would have inflated every adjusted p-value by a factor of %.2f. Rows that are empty throughout accumulate whenever samples are dropped from an object, so they are commonest in subset panels.", n_untestable, nrow(matstats), ((100 * n_untestable) / nrow(matstats)), n_tested, nrow(matstats), (nrow(matstats) / n_tested)))
            if (n_flagged > 0){
                flog.warn(paste0("calculate_matrix_stats: ", n_flagged, " of those ", n_untestable, " did yield a p-value, but from a fit MaAsLin 3 flagged as unreliable. As in MaAsLin 3's own correction, they are excluded from the multiple-testing denominator; their raw p-values are kept."))
            }
        }
    }
    adjlist <- lapply(p.adjust.methods, function(x){ p.adjust(matstats$pval, method = x, n = n_tested) })
    names(adjlist) <- paste("padj", p.adjust.methods, sep = "_")

    return(as.data.frame(adjlist))
}
