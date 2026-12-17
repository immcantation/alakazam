# Gene usage analysis

#### Calculation functions ####

#' Tabulates V(D)J allele, gene or family usage within each locus. 
#'
#' Determines the count and relative abundance of V(D)J alleles, genes or families within
#' groups. If sequences from multiple loci are present, the frequency is calculated within 
#' each locus.
#'
#' @param    data    data.frame with AIRR-format or Change-O style columns.
#' @param    gene    column containing allele assignments. Only the first allele in the
#'                   column will be considered when \code{mode} is "gene", "family" or
#'                   "allele". The value will be used as it is with \code{mode="asis"}.
#' @param    groups  columns containing grouping variables. If \code{NULL} do not group.
#' @param    copy    name of the \code{data} column containing copy numbers for each
#'                   sequence. If this value is specified, then total copy abundance
#'                   is determined by the sum of copy numbers within each gene.
#'                   This argument is ignored if \code{clone} is specified.
#' @param    clone   name of the \code{data} column containing clone identifiers for each
#'                   sequence. If this value is specified, then one gene will be considered
#'                   for each clone. Note, this is accomplished by using the most
#'                   common gene within each \code{clone} identifier. As such,
#'                   ambiguous alleles within a clone will not be accurately represented.
#' @param    mode    one of \code{c("gene", "family", "allele", "asis")} defining
#'                   the degree of specificity regarding allele calls. Determines whether
#'                   to return counts for genes (calling \code{getGene}),
#'                   families (calling \code{getFamily}), alleles (calling
#'                   \code{getAllele}) or using the value as it is in the column
#'                   \code{gene}, without any processing.
#' @param    fill    logical of \code{c(TRUE, FALSE)} specifying when if groups (when specified)
#'                   lacking a particular gene should be counted as 0 if TRUE or not (omitted).
#' @param    first   if TRUE return only the first allele/gene/family call for computing the frequency; if FALSE return all calls delimited by commas.
#' @param    collapse  if TRUE check for duplicates and return only unique allele/gene/family assignments per sequence; if
#'                   FALSE return all assignments (faster). Has no effect if first=TRUE.
#' @param   remove_na    removes rows with \code{NA} values in the gene column if \code{TRUE} and issues a warning.
#'                        Otherwise, keeps those rows and considers \code{NA} as a gene in the final counts
#'                        and relative abundances.
#' @param   cell_id  name of the \code{data} column containing the cell identifiers for each sequence.
#' @param   split_ambiguous  if \code{TRUE}, ambiguous calls delimited by commas
#'                   (e.g. \code{"IGHV1-2*02,IGHV1-69*01"}) are split and each call is
#'                   counted with a fractional weight of \code{1/n}, so that every sequence
#'                   still contributes a total of 1. When \code{collapse=TRUE}, \code{n} is
#'                   the number of unique calls after extracting the allele, gene or family
#'                   (e.g. \code{"IGHV1-2*02,IGHV1-2*04"} counts as 1 for IGHV1-2 in
#'                   \code{mode="gene"}); when \code{collapse=FALSE}, \code{n} is the total
#'                   number of calls and repeated calls add up their weights.
#'                   Setting this to \code{TRUE} overrides \code{first}. When \code{clone}
#'                   is specified, the weighted counts are used to pick the most common
#'                   gene within each clone, and ties split the clone equally among the
#'                   tied genes. With \code{split_ambiguous=TRUE}, count columns are
#'                   fractional (numeric) values.
#'
#' @return   A data.frame summarizing family, gene or allele counts and frequencies
#'           with columns:
#'           \itemize{
#'             \item \code{locus}:        locus of the gene (IGH, IGK, IGL, TRA, TRB, TRD, TRG). Note that frequencies are calculated within each locus.
#'             \item \code{gene}:         name of the family, gene or allele.
#'             \item \code{seq_count}:    total number of sequences for the gene in the locus.
#'             \item \code{locus_count}:  total number of sequences in the locus.
#'             \item \code{seq_freq}:     frequency of the gene as a fraction of the total
#'                                        number of sequences within each grouping.
#'             \item \code{copy_count}:   sum of the copy counts in the \code{copy} column.
#'                                        for each gene. Only present if the \code{copy}
#'                                        argument is specified.
#'             \item \code{locus_copy_count}: sum of the copy counts in the \code{copy} column.
#'                                        for all gene in the locus. Only present if the 
#'                                        \code{copy} argument is specified.
#'             \item \code{copy_freq}:    frequency of the gene as a fraction of the total
#'                                        copy number within each group. Only present if
#'                                        the \code{copy} argument is specified.
#'             \item \code{clone_count}:  total number of clones for the gene. Only present if
#'                                        the \code{clone} argument is specified.
#'             \item \code{clone_freq}:   frequency of the gene as a fraction of the total
#'                                        number of clones within each grouping. Only present if
#'                                        the \code{clone} argument is specified.
#'           }
#'           Additional columns defined by the \code{groups} argument will also be present.
#'
#' @examples
#' # Without copy numbers
#' genes <- countGenes(ExampleDb, gene = "v_call", groups = "sample_id", mode = "family")
#' genes <- countGenes(ExampleDb, gene = "v_call", groups = "sample_id", mode = "gene")
#' genes <- countGenes(ExampleDb, gene = "v_call", groups = "sample_id", mode = "allele")
#'
#' # With copy numbers and multiple groups
#' genes <- countGenes(ExampleDb,
#'     gene = "v_call", groups = c("sample_id", "c_call"),
#'     copy = "duplicate_count", mode = "family"
#' )
#'
#' # Count by clone
#' genes <- countGenes(ExampleDb,
#'     gene = "v_call", groups = c("sample_id", "c_call"),
#'     clone = "clone_id", mode = "family"
#' )
#'
#' # Count absent genes
#' genes <- countGenes(ExampleDb,
#'     gene = "v_call", groups = "sample_id",
#'     mode = "allele", fill = TRUE
#' )
#'
#' # Split ambiguous calls into fractional counts
#' genes <- countGenes(ExampleDb,
#'     gene = "v_call", groups = "sample_id",
#'     mode = "gene", split_ambiguous = TRUE
#' )
#'
#' @export
countGenes <- function(data, gene, groups = NULL, copy = NULL, clone = NULL, fill = FALSE, first = TRUE, collapse = TRUE,
                       mode = c("gene", "allele", "family", "asis"), cell_id = "cell_id", remove_na = TRUE,
                       split_ambiguous = FALSE) {

    ## DEBUG
    # data=ExampleDb; gene="c_call"; groups=NULL; mode="gene"; clone="clone_id"
    # data=subset(db, clond_id == 3138)
    # Hack for visibility of dplyr variables
    # . <- NULL

    # Check input
    mode <- match.arg(mode)
    check <- checkColumns(data, c(gene, groups, copy))
    if (check != TRUE) {
        warning(check) # instead of throwing an error and potentially disrupting a workflow
    }

    # Don't allow a copy column for single-cell data as it doesn't make sense to count copies
    if (cell_id %in% names(data) & !is.null(copy)) {
        stop("Copy column specification not allowed for single-cell or mixed bulk and single-cell data.
        A cell_id column is present in the dataframe single-cell or mixed bulk and single-cell data is assumed.")
    }

    # Handle NAs
    if (remove_na) {
        bool_na <- is.na(data[, gene])
        if (any(bool_na)) {
            if (!all(bool_na)) {
                msg <- paste0(
                    "NA(s) found in ", sum(bool_na), " row(s) of the ", gene,
                    " column and excluded from tabulation"
                )
                warning(msg)
            }
            data <- data[!bool_na, ]
        }
    }

    # Extract gene, allele or family assignments
    if (mode != "asis") {
        gene_func <- switch(mode,
            allele = getAllele,
            gene = getGene,
            family = getFamily
        )
        data[[gene]] <- gene_func(data[[gene]],
            first = first & !split_ambiguous,
            collapse = collapse
        )
    }

    # Weight of each row in the counts. Integer 1 unless ambiguous calls are split,
    # so that the count columns keep their integer type by default.
    weight_col <- ".count_weight"
    if (split_ambiguous) {
        data <- splitAmbiguousCalls(data, gene, weight_col, collapse = collapse)
    } else {
        data[[weight_col]] <- rep(1L, nrow(data))
    }

    # Tabulate abundance
    if (cell_id %in% names(data)) {
        # Handle single-cell and mixed bulk and single-cell data
        data_sc <- data %>% dplyr::filter(!is.na(!!rlang::sym(cell_id)))
        data_sc[[cell_id]] <- as.character(data_sc[[cell_id]])
        data_blk <- data %>% dplyr::filter(is.na(!!rlang::sym(cell_id)))
        if (nrow(data_blk) > 0) {
            warning(paste0(
                "Mixed bulk and single-cell data detected.\n",
                "Sequences with '", cell_id, "' NA will be counted individually towards the total number of sequences.\n",
                "Consider filtering these sequences first for heavy or light chains. \n"
            ))
            data_blk[[cell_id]] <- paste0("bulk_", 1:nrow(data_blk)) # dummy cell_id for bulk data
        }
        data <- bind_rows(data_sc, data_blk)

        if (is.null(clone)) {
            # Tabulate sequence abundance
            cell_num <- data %>%
                dplyr::select(!!!rlang::syms(c(groups, cell_id))) %>%
                dplyr::distinct() %>%
                dplyr::group_by(!!!rlang::syms(c(groups))) %>%
                dplyr::summarize(cell_count = n()) %>%
                dplyr::ungroup() %>%
                dplyr::select(!!!rlang::syms(c(groups, "cell_count")))
            gene_tab_count <- data %>%
                dplyr::select(!!!rlang::syms(c(groups, gene, cell_id, weight_col))) %>%
                dplyr::group_by(!!!rlang::syms(c(groups, gene, cell_id))) %>%
                dplyr::summarize(!!weight_col := max(!!rlang::sym(weight_col)), .groups = "drop") %>%
                dplyr::group_by(!!!rlang::syms(c(groups, gene))) %>%
                dplyr::summarize(seq_count = sum(!!rlang::sym(weight_col)))
            if (nrow(cell_num) > 1) {
                gene_tab <- gene_tab_count %>%
                    dplyr::left_join(cell_num, by = groups) %>%
                    dplyr::mutate(seq_freq = !!rlang::sym("seq_count") / !!rlang::sym("cell_count")) %>%
                    dplyr::arrange(desc(!!rlang::sym("seq_count")))
            } else {
                gene_tab <- gene_tab_count %>%
                    dplyr::mutate(seq_freq = !!rlang::sym("seq_count") / cell_num[["cell_count"]]) %>%
                    dplyr::arrange(desc(!!rlang::sym("seq_count")))
            }
        } else {
            # Get unique count per cell and
            # Find count of genes within each clone and keep first with maximum count
            gene_tab <- data %>%
                dplyr::group_by(!!!rlang::syms(c(groups, gene, cell_id))) %>%
                dplyr::distinct() %>%
                dplyr::group_by(!!!rlang::syms(c(groups, clone, gene))) %>%
                dplyr::mutate(clone_gene_count = sum(!!rlang::sym(weight_col))) %>%
                dplyr::ungroup() %>%
                pickCloneGene(c(groups, clone), gene, split_ambiguous) %>%
                dplyr::group_by(!!!rlang::syms(c(groups, gene))) %>%
                dplyr::summarize(clone_count = sum(!!rlang::sym("clone_weight"))) %>%
                dplyr::mutate(clone_freq = !!rlang::sym("clone_count") / sum(!!rlang::sym("clone_count"), na.rm = TRUE)) %>%
                dplyr::arrange(!!rlang::sym("clone_count"))
        }
    } else {
        if (is.null(copy) & is.null(clone)) {
            # Tabulate sequence abundance by locus
            if (!"locus" %in% colnames(data)){
              data$locus <- substr(data[[gene]], 1, 3)
            }
            locus_tab <- data %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus")))) %>%
                dplyr::summarize(locus_count = sum(!!rlang::sym(weight_col)), .groups = "drop")
            gene_tab_count <- data %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus", gene)))) %>%
                dplyr::summarize(seq_count = sum(!!rlang::sym(weight_col)), .groups = "drop")
            if (nrow(locus_tab) > 1) {
                gene_tab <- gene_tab_count %>%
                    dplyr::left_join(locus_tab, by = unique(c(groups, "locus"))) %>%
                    dplyr::mutate(seq_freq = !!rlang::sym("seq_count") / !!rlang::sym("locus_count")) %>%
                    dplyr::arrange(desc(!!rlang::sym("seq_count")))
            } else {
                gene_tab <- gene_tab_count %>%
                    dplyr::mutate(seq_freq = !!rlang::sym("seq_count") / locus_tab$locus_count) %>%
                    dplyr::arrange(desc(!!rlang::sym("seq_count")))
            }
        } else if (!is.null(clone) & is.null(copy)) {
            # test if no clone IDs are given
            if (all(is.na(data[[clone]]))) {
                stop("No clone IDs are present in the data.")
            } else if (any(is.na(data[[clone]]))) {
                num_na_clone <- sum(is.na(data[[clone]]))
                warning(paste0(
                    "Found ", num_na_clone, " sequences without clonal assignments. ",
                    "These sequences will be removed before counting clone frequencies."
                ))
                data <- data %>%
                    dplyr::filter(!is.na(!!rlang::sym(clone)))
            }
            # get locus
            if (!"locus" %in% colnames(data)){
               data$locus <- substr(data[[gene]], 1, 3)
            }
            # Find count of genes within each clone and keep first with maximum count
            clone_gene_tab <- data %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus", clone, gene)))) %>%
                dplyr::mutate(clone_gene_count = sum(!!rlang::sym(weight_col))) %>%
                dplyr::ungroup() %>%
                pickCloneGene(unique(c(groups, "locus", clone)), gene, split_ambiguous)
            locus_tab <- clone_gene_tab %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus")))) %>%
                dplyr::summarize(locus_clone_count = sum(!!rlang::sym("clone_weight")), .groups = "drop")
            gene_tab_count <- clone_gene_tab %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus", gene)))) %>%
                dplyr::summarize(clone_count = sum(!!rlang::sym("clone_weight")), .groups = "drop")
            if (nrow(locus_tab) > 1) {
                gene_tab <- gene_tab_count %>%
                    dplyr::left_join(locus_tab, by = unique(c(groups, "locus"))) %>%
                    dplyr::mutate(clone_freq = !!rlang::sym("clone_count") / !!rlang::sym("locus_clone_count")) %>%
                    dplyr::arrange(desc(!!rlang::sym("clone_count")))
            } else {
                gene_tab <- gene_tab_count %>%
                    dplyr::mutate(clone_freq = !!rlang::sym("clone_count") / locus_tab$locus_clone_count) %>%
                    dplyr::arrange(desc(!!rlang::sym("clone_count")))
            }
        } else {
            if (!is.null(clone) & !is.null(copy)) {
                warning(
                    "Specifying both 'copy' and 'clone' columns is not meaningful. ",
                    "The 'clone' argument will be ignored."
                )
            }
            # get locus
            if (!"locus" %in% colnames(data)){
              data$locus <- substr(data[[gene]], 1, 3)
            }
            # Tabulate copy abundance by locus and gene
            locus_tab <- data %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus")))) %>%
                dplyr::summarize(
                    locus_count = sum(!!rlang::sym(weight_col)),
                    locus_copy_count = sum(!!rlang::sym(copy) * !!rlang::sym(weight_col), na.rm = TRUE), .groups = "drop"
                )
            gene_tab_count <- data %>%
                dplyr::group_by(!!!rlang::syms(unique(c(groups, "locus", gene)))) %>%
                dplyr::summarize(
                    seq_count = sum(!!rlang::sym(weight_col)),
                    copy_count = sum(!!rlang::sym(copy) * !!rlang::sym(weight_col), na.rm = TRUE), .groups = "drop"
                )
            if (nrow(locus_tab) > 1) {
                gene_tab <- gene_tab_count %>%
                    dplyr::left_join(locus_tab, by = unique(c(groups, "locus"))) %>%
                    dplyr::mutate(
                        seq_freq = !!rlang::sym("seq_count") / !!rlang::sym("locus_count"),
                        copy_freq = !!rlang::sym("copy_count") / !!rlang::sym("locus_copy_count")
                    ) %>%
                    dplyr::arrange(desc(!!rlang::sym("copy_count")))
            } else {
                gene_tab <- gene_tab_count %>%
                    dplyr::mutate(
                        seq_freq = !!rlang::sym("seq_count") / locus_tab$locus_count,
                        copy_freq = !!rlang::sym("copy_count") / locus_tab$locus_copy_count
                    ) %>%
                    dplyr::arrange(desc(!!rlang::sym("copy_count")))
            }
        }
    }

    # If a gene is present in one GROUP but not another, will fill the COUNT and FREQ with 0s
    if (fill) {
        gene_tab <- gene_tab %>%
            ungroup() %>%
            tidyr::complete(!!!rlang::syms(as.list(c(groups, gene))),
                fill = list(seq_count = 0, seq_freq = 0, copy_count = 0, copy_freq = 0, clone_count = 0, clone_freq = 0)
            )
        # fill in the loci
        gene_tab$locus <- substr(gene_tab[[gene]], 1, 3)
        # TODO: correct locus count, locus copy count, locus clone count if needed?
    }

    # Rename gene column
    gene_tab <- gene_tab %>% dplyr::rename(dplyr::all_of(c("gene" = gene)))

    return(gene_tab)
}


#### Annotation functions ####

#' Get Ig segment allele, gene and family names
#'
#' \code{getSegment} performs generic matching of delimited segment calls with a custom
#' regular expression. \link{getAllele}, \link{getGene} and \link{getFamily} extract
#' the allele, gene and family names, respectively, from a character vector of
#' immunoglobulin (Ig) or TCR segment allele calls in IMGT format.
#'
#' @param     segment_call    character vector containing segment calls delimited by commas.
#' @param     segment_regex   string defining the segment match regular expression.
#' @param     first           if \code{TRUE} return only the first call in
#'                            \code{segment_call}; if \code{FALSE} return all calls
#'                            delimited by commas.
#' @param     collapse        if \code{TRUE} check for duplicates and return only unique
#'                            segment assignments; if \code{FALSE} return all assignments
#'                            (faster). Has no effect if \code{first=TRUE}.
#' @param     strip_d         if \code{TRUE} remove the "D" from the end of gene annotations
#'                            (denoting a duplicate gene in the locus);
#'                            if \code{FALSE} do not alter gene names.
#' @param     omit_nl         if \code{TRUE} remove non-localized (NL) genes from the result.
#'                            Only applies at the gene or allele level.
#' @param     sep             character defining both the input and output segment call
#'                            delimiter.
#'
#' @return    A character vector containing allele, gene or family names.
#'
#' @references
#'   \url{https://www.imgt.org/}
#'
#' @seealso  \link{countGenes}
#'
#' @examples
#' # Light chain examples
#' kappa_call <- c(
#'     "Homsap IGKV1D-39*01 F,Homsap IGKV1-39*02 F,Homsap IGKV1-39*01",
#'     "Homsap IGKJ5*01 F"
#' )
#'
#' getAllele(kappa_call)
#' getAllele(kappa_call, first = FALSE)
#' getAllele(kappa_call, first = FALSE, strip_d = FALSE)
#'
#' getGene(kappa_call)
#' getGene(kappa_call, first = FALSE)
#' getGene(kappa_call, first = FALSE, strip_d = FALSE)
#'
#' getFamily(kappa_call)
#' getFamily(kappa_call, first = FALSE)
#' getFamily(kappa_call, first = FALSE, collapse = FALSE)
#' getFamily(kappa_call, first = FALSE, strip_d = FALSE)
#'
#' getLocus(kappa_call)
#' getChain(kappa_call)
#'
#' # Heavy chain examples
#' heavy_call <- c(
#'     "Homsap IGHV1-69*01 F,Homsap IGHV1-69D*01 F",
#'     "Homsap IGHD1-1*01 F",
#'     "Homsap IGHJ1*01 F"
#' )
#'
#' getAllele(heavy_call, first = FALSE)
#' getAllele(heavy_call, first = FALSE, strip_d = FALSE)
#'
#' getGene(heavy_call, first = FALSE)
#' getGene(heavy_call, first = FALSE, strip_d = FALSE)
#'
#' getFamily(heavy_call)
#' getLocus(heavy_call)
#' getChain(heavy_call)
#'
#' # Filtering non-localized genes
#' nl_call <- c(
#'     "IGHV3-NL1*01,IGHV3-30-3*01,IGHV3-30*01",
#'     "Homosap IGHV3-30*01 F,Homsap IGHV3-NL1*01 F",
#'     "IGHV1-NL1*01"
#' )
#'
#' getAllele(nl_call, first = FALSE, omit_nl = TRUE)
#' getGene(nl_call, first = FALSE, omit_nl = TRUE)
#' getFamily(nl_call, first = FALSE, omit_nl = TRUE)
#'
#' # Temporary designation examples
#' tmp_call <- c("IGHV9S3*01", "IGKV10S12*01")
#'
#' getAllele(tmp_call)
#' getGene(tmp_call)
#' getFamily(tmp_call)
#'
#' @export
getSegment <- function(segment_call, segment_regex, first = TRUE, collapse = TRUE,
                       strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    # Define boundaries of individual segment calls
    edge_regex <- paste0("[^", sep, "]*")

    # Remove NL genes
    if (omit_nl) {
        # Clean segment_call to keep only the name (remove species)
        allele_regex <- "((IG[HKL]|TR[ABDG])[VDJADEGMC][A-R0-9\\(\\)]*[-/\\w]*[-\\*]*[\\.\\w]+)"
        segment_call <- gsub(paste0(edge_regex, "(", allele_regex, ")", edge_regex), "\\1",
            segment_call,
            perl = T
        )
        # non-localized regex
        nl_regex <- paste0(
            "(IG[HKL]|TR[ABDG])[VDJADEGMC][0-9]+-NL[0-9]([-/\\w]*[-\\*][\\.\\w]+)*(",
            sep, "|$)"
        )
        # delete non-localized calls
        segment_call <- gsub(nl_regex, "", segment_call, perl = TRUE)
    }

    # Extract calls
    r <- gsub(paste0(edge_regex, "(", segment_regex, ")", edge_regex), "\\1",
        segment_call,
        perl = T
    )

    # Strip D from gene names if required
    if (strip_d) {
        strip_regex <- paste0("(?<=[A-Z0-9][0-9])D(?=\\*|-|", sep, "|$)")
        r <- gsub(strip_regex, "", r, perl = TRUE)
    }

    # Collapse to unique set if required
    if (first) {
        r <- gsub(paste0(sep, ".*$"), "", r)
    } else if (collapse) {
        r <- sapply(strsplit(r, sep), function(x) {
            if (length(x) == 1 && is.na(x)) NA_character_ else paste(unique(x), collapse = sep)
        })
    }

    return(r)
}


#' @rdname getSegment
#' @export
getAllele <- function(segment_call, first = TRUE, collapse = TRUE,
                      strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    allele_regex <- "((IG[HKL]|TR[ABDG])[VDJADEGMC][A-R0-9\\(\\)]*[-/\\w]*[-\\*]*[\\.\\w]+)"
    r <- getSegment(segment_call, allele_regex,
        first = first, collapse = collapse,
        strip_d = strip_d, omit_nl = omit_nl, sep = sep
    )

    return(r)
}


#' @rdname getSegment
#' @export
getGene <- function(segment_call, first = TRUE, collapse = TRUE,
                    strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    gene_regex <- "((IG[HKL]|TR[ABDG])[VDJADEGMC][A-R0-9\\(\\)]*[-/\\w]*)"
    r <- getSegment(segment_call, gene_regex,
        first = first, collapse = collapse,
        strip_d = strip_d, omit_nl = omit_nl, sep = sep
    )

    return(r)
}


#' @rdname getSegment
#' @export
getFamily <- function(segment_call, first = TRUE, collapse = TRUE,
                      strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    family_regex <- "((IG[HKL]|TR[ABDG])[VDJADEGMC][A-R0-9\\(\\)]*)"
    r <- getSegment(segment_call, family_regex,
        first = first, collapse = collapse,
        strip_d = strip_d, omit_nl = omit_nl, sep = sep
    )

    return(r)
}


#' @rdname getSegment
#' @export
getLocus <- function(segment_call, first = TRUE, collapse = TRUE,
                     strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    locus_regex <- "((IG[HLK]|TR[ABDG]))"
    r <- getSegment(segment_call, locus_regex,
        first = first, collapse = collapse,
        strip_d = strip_d, omit_nl = omit_nl, sep = sep
    )

    return(r)
}


#' @rdname getSegment
#' @export
getChain <- function(segment_call, first = TRUE, collapse = TRUE,
                     strip_d = TRUE, omit_nl = FALSE, sep = ",") {
    r <- getLocus(segment_call,
        first = first, collapse = collapse,
        strip_d = strip_d, omit_nl = omit_nl, sep = sep
    )
    r <- gsub("(IGH)|(TR[BD])", "VH", r)
    r <- gsub("(IG[KL])|(TR[AG])", "VL", r)

    return(r)
}

#### Utility functions ####

# Split ambiguous comma-delimited calls into one row per call with fractional weights
#
# Input:
#   data:       data.frame.
#   gene:       name of the column with (possibly ambiguous) calls.
#   weight_col: name of the weight column to add.
#   collapse:   if TRUE, each unique call gets weight 1/(number of unique calls);
#               if FALSE, each call gets 1/(number of calls), and repeated calls
#               are merged by summing their weights.
#   sep:        call delimiter.
#
# Returns:
#   data.frame with one row per unique call within each input row and a weight column.
#   Weights within each input row sum to 1. NA calls are kept with weight 1.
splitAmbiguousCalls <- function(data, gene, weight_col, collapse = TRUE, sep = ",") {
    values <- as.character(data[[gene]])
    calls <- lapply(values, function(v) {
        x <- trimws(strsplit(v, sep, fixed = TRUE)[[1]])
        x <- x[!is.na(x) & x != ""]
        # NA or empty values are kept as they are
        if (length(x) == 0) {
            return(list(call = v, weight = 1))
        }
        ux <- unique(x)
        w <- if (collapse) {
            rep(1 / length(ux), length(ux))
        } else {
            as.numeric(table(factor(x, levels = ux))) / length(x)
        }
        list(call = ux, weight = w)
    })
    n <- vapply(calls, function(x) length(x$call), integer(1))
    data <- data[rep(seq_len(nrow(data)), n), , drop = FALSE]
    data[[gene]] <- unlist(lapply(calls, `[[`, "call"), use.names = FALSE)
    data[[weight_col]] <- unlist(lapply(calls, `[[`, "weight"), use.names = FALSE)
    rownames(data) <- NULL
    return(data)
}

# Keep the most common gene within each clone and assign the clone weight
#
# Input:
#   data:     data.frame with a clone_gene_count column.
#   by:       columns identifying a clone (grouping variables and clone id).
#   gene:     name of the gene column.
#   split:    if FALSE, keep the first gene with the maximum count (weight 1).
#             If TRUE, keep all genes tied for the maximum count and split the
#             clone equally among them.
#
# Returns:
#   data.frame with one row per kept clone and gene, with a clone_weight column.
pickCloneGene <- function(data, by, gene, split = FALSE) {
    data <- data %>%
        dplyr::group_by(!!!rlang::syms(by))
    if (split) {
        data <- data %>%
            dplyr::distinct(!!rlang::sym(gene), .keep_all = TRUE) %>%
            dplyr::filter(abs(!!rlang::sym("clone_gene_count") -
                max(!!rlang::sym("clone_gene_count"))) < 1e-8) %>%
            dplyr::mutate(clone_weight = 1 / dplyr::n())
    } else {
        data <- data %>%
            dplyr::slice(which.max(!!rlang::sym("clone_gene_count"))) %>%
            dplyr::mutate(clone_weight = 1L)
    }
    data %>% dplyr::ungroup()
}

# Get all VJ(L) combinations from one or more chains of the same type
#
# Input:
# V annotation, J annotation, and optionally junction length of
# one of more chains of the same type
# - v: V annotation
# - j: J annotation
# - l: junction length (optional)
# - sep_chain: character separting multiple chains
# - sep_anno: character separating multiple/ambiguous annotations within each chain
# - first: to be passed to getGene()
#
# Output:
# A vector containing all unique VJ(L) combinations represented
#
# Assumption:
# 1) number of chains match across v, j, l
# 2) if length value is supplied, each chain has a single length value
#
# Example input
# v <- "Homsap IGLV2-20*09 F,Homsap IGLV3-30*09 F;Homsap IGKV1-27*01 F;Homsap IGKV1-25*01 F,Homsap IGKV1-25*38 F,Homsap IGKV1-32*02 F"
# j <- "Homsap IGLJ3*02 F;Homsap IGKJ5*02 F;Homsap IGKJ3*03 F,Homsap IGKJ9*03 F"
# l <- "36;39;60"
# getAllVJL(v, j, l, ";", ",", FALSE)
# - 3 light chains
# - number of V annotations per chain: 2/1/3
# - number of J annotations per chain: 1/1/2
# - Expected supremum of the number of VJL combinations: 2*1 + 1*1 + 3*2 = 9
# - Note that this is the supremum because the ACTUAL number (7) CAN be lower due to presence
#   of different alleles from the SAME gene (since computation is performed at the gene level)
getAllVJL <- function(v, j, l, sep_chain, sep_anno, first) {
    # is l NULL?
    l_NULL <- is.null(l)

    # are there multiple chains?
    # assumes that number of chains match across v, j, l
    # (pre-checked in groupGenes)
    multi_chain <- stringi::stri_detect_fixed(str = v, pattern = sep_chain)

    # are there multiple annotations per chain?
    multi_anno_v <- stringi::stri_detect_fixed(str = v, pattern = sep_anno)
    multi_anno_j <- stringi::stri_detect_fixed(str = j, pattern = sep_anno)

    # separate chains
    # gets a vector of strings
    # each vector entry corresponds to a chain
    if (multi_chain) {
        v <- stringi::stri_split_fixed(str = v, pattern = sep_chain)[[1]]
        j <- stringi::stri_split_fixed(str = j, pattern = sep_chain)[[1]]

        if (!l_NULL) {
            l <- stringi::stri_split_fixed(str = l, pattern = sep_chain)[[1]]
        }
    }

    # separate annotations
    # gets a list
    # each list entry has a vector of one or more strings
    if (multi_anno_v) {
        v <- stringi::stri_split_fixed(str = v, pattern = sep_anno)
        # take care of 'first' here because getGene will not split by ","
        if (first) {
            v <- lapply(v, function(x) {
                x[1]
            })
        }
    }
    if (multi_anno_j) {
        j <- stringi::stri_split_fixed(str = j, pattern = sep_anno)
        if (first) {
            j <- lapply(j, function(x) {
                x[1]
            })
        }
    }

    # get gene
    # gets a list
    # each list entry corresponds to a chain, and is a vector of one or more strings
    v <- sapply(v, getGene, collapse = TRUE, simplify = FALSE, USE.NAMES = FALSE)
    j <- sapply(j, getGene, collapse = TRUE, simplify = FALSE, USE.NAMES = FALSE)

    # if there is multiple chains and/or multiple annotations
    if (multi_chain | (multi_anno_v & first) | (multi_anno_j & first)) {
        # gets a list
        # each list entry is a vector of one or more strings
        # do if/else outside sapply so it only gets evaluated once
        if (!l_NULL) {
            exp <- sapply(1:length(v), function(i) {
                # eg_df <- expand.grid(v[[i]], j[[i]], l[i])
                # eg_vec <- apply(eg_df, 1, stringi::stri_paste, collapse="@")
                n_v <- length(v[[i]])
                n_j <- length(j[[i]])
                eg_vec <- stringi::stri_paste(rep.int(v[[i]], times = n_j),
                    rep(j[[i]], each = n_v),
                    rep.int(l[i], times = n_v * n_j),
                    sep = "@"
                )
                return(eg_vec)
            }, simplify = FALSE, USE.NAMES = FALSE)
        } else {
            exp <- sapply(1:length(v), function(i) {
                # eg_df = expand.grid(v[[i]], j[[i]])
                # eg_vec = apply(eg_df, 1, stringi::stri_paste, collapse="@")
                n_v <- length(v[[i]])
                n_j <- length(j[[i]])
                eg_vec <- stringi::stri_paste(rep.int(v[[i]], times = n_j),
                    rep(j[[i]], each = n_v),
                    sep = "@"
                )
                return(eg_vec)
            }, simplify = FALSE, USE.NAMES = FALSE)
        }

        # concat and convert to vector; keep distinct values
        exp <- unique(unlist(exp, use.names = FALSE))
    } else {
        n_v <- length(v[[1]])
        n_j <- length(j[[1]])

        if (!l_NULL) {
            exp <- stringi::stri_paste(rep.int(v[[1]], times = n_j),
                rep(j[[1]], each = n_v),
                rep.int(l[1], times = n_v * n_j),
                sep = "@"
            )
        } else {
            exp <- stringi::stri_paste(rep.int(v[[1]], times = n_j),
                rep(j[[1]], each = n_v),
                sep = "@"
            )
        }
    }

    return(exp)
}

# Check if the input data has heavy chains
#
# Input:
# a data.frame containing the AIRR or Change-O data for a clone. See Details
# for the list of required columns and their default values.
#
# locus: The column specifying the sequence locus.
#
# Output:
# A logical vector indicating if the row entry is a heavy chain or not.
isHeavyChain <- function(data, locus = "locus") {
    check <- data[[locus]] %in% c("IGH", "TRB", "TRD")
    return(check)
}

# Check if the input data has light chains
#
# Input:
# a data.frame containing the AIRR or Change-O data for a clone. See Details
# for the list of required columns and their default values.
#
# locus: The column specifying the sequence locus.
#
# Output:
# A logical vector indicating if the row entry is a light chain or not.
isLightChain <- function(data, locus = "locus") {
    check <- data[[locus]] %in% c("IGK", "IGL", "TRA", "TRG")
    return(check)
}

# Check for common single cell problems
#
# Input:
# a data.frame containing the AIRR or Change-O data for a clone. See Details
# for the list of required columns and their default values.
#
# locus: The column specifying the sequence locus.
#
# cell_id: The column specifying the sequence cell id.
# Output:
# A data.frame containing the AIRR or Change-O data.
singleCellValidation <- function(data, locus = "locus", cell_id = "cell_id") {
    heavy <- data[isHeavyChain(data, locus = locus), ]
    light <- data[isLightChain(data, locus = locus), ]

    # check for multiple heavy chains
    heavy_count <- table(heavy[[cell_id]])
    multi_heavy_cells <- names(heavy_count[heavy_count > 1])
    if (length(multi_heavy_cells) != 0) {
        stop(paste(
            "Only one heavy chain is allowed per cell. Remove cells with",
            "multiple heavy chains."
        ))
    }
    heavy <- heavy[!heavy[[cell_id]] %in% multi_heavy_cells, ]

    # check for unpaired light chains
    pairedIndx <- light[[cell_id]] %in% heavy[[cell_id]]
    if (FALSE %in% pairedIndx) {
        stop("Unpaired light chains were found in the data. Please remove them.")
        light <- light[pairedIndx, ]
    }
    data <- rbind(heavy, light)
    return(data)
}

#' Group sequences by gene assignment
#'
#' \code{groupGenes} will group rows by shared V and J gene assignments,
#' and optionally also by junction lengths. IGH:IGK/IGL, TRB:TRA, and TRD:TRG
#' paired single-cell BCR/TCR sequencing and unpaired bulk sequencing
#' (IGH, TRB, TRD chain only) are supported. In the case of ambiguous (multiple)
#' gene assignments, the grouping may be specified to be a union across all
#' ambiguous V and J gene pairs, analogous to single-linkage clustering
#' (i.e., allowing for chaining).
#'
#' @param    data          data.frame containing sequence data.
#' @param    v_call        name of the column containing the heavy/long chain
#'                         V-segment allele calls.
#' @param    j_call        name of the column containing the heavy/long chain
#'                         J-segment allele calls.
#' @param    junc_len      name of column containing the junction length.
#'                         If \code{NULL} then 1-stage partitioning is perform
#'                         considering only the V and J genes is performed.
#'                         See Details for further clarification.
#' @param    sequence_alignment name of the column containing the sequence alignment.
#' @param    cell_id       name of the column containing cell identifiers or barcodes.
#'                         If specified, grouping will be performed in single-cell mode
#'                         with the behavior governed by the \code{locus} and
#'                         \code{only_heavy} arguments. If set to \code{NULL} then the
#'                         bulk sequencing data is assumed.
#' @param    locus         name of the column containing locus information.
#'                         Only applicable to single-cell data.
#'                         Ignored if \code{cell_id=NULL}.
#' @param    only_heavy    This is deprecated. Only heavy chains will be used in clustering.
#'                         Use only the IGH (BCR) or TRB/TRD (TCR) sequences
#'                         for grouping. Only applicable to single-cell data.
#'                         Ignored if \code{cell_id=NULL}.
#' @param    split_light   A deprecated parameter. This would split clones by the light chain.
#'                         For similar function use dowser::resolveLightChains
#' @param    first         if \code{TRUE} only the first call of the gene assignments
#'                         is used. if \code{FALSE} the union of ambiguous gene
#'                         assignments is used to group all sequences with any
#'                         overlapping gene calls.
#'
#' @return   Returns a modified data.frame with disjoint union indices
#'           in a new \code{vj_group} column.
#'
#'           If \code{junc_len} is supplied, the grouping this \code{vj_group}
#'           will have been based on V, J, and junction length simultaneously. However,
#'           the output column name will remain \code{vj_group}.
#'
#'           The output \code{v_call}, \code{j_call}, \code{cell_id}, and \code{locus}
#'           columns will be converted to type \code{character} if they were of type
#'           \code{factor} in the input \code{data}.
#'
#' @details
#' To invoke single-cell mode the \code{cell_id} argument must be specified and the \code{locus}
#' column must be correct. Otherwise, \code{groupGenes} will be run with bulk sequencing assumptions,
#' using all input sequences regardless of the values in the \code{locus} column.
#'
#' Values in the \code{locus} column must be one of \code{c("IGH", "IGK", "IGL")} for BCR
#' or \code{c("TRA", "TRB", "TRD", "TRG")} for TCR sequences. Otherwise, the function returns an
#' error message and stops.
#'
#' Under single-cell mode with paired chained sequences, there was a choice of whether
#' grouping should be done by (a) using IGH (BCR) or TRB/TRD (TCR) sequences only or
#' (b) using IGH plus IGK/IGL (BCR) or TRB/TRD plus TRA/TRG (TCR).
#' This was governed by the \code{only_heavy} argument, now deprecated.
#'
#' Specifying \code{junc_len} will force \code{groupGenes} to perform a 1-stage partitioning of the
#' sequences/cells based on V gene, J gene, and junction length simultaneously.
#' If \code{junc_len=NULL} (no column specified), then \code{groupGenes} performs only the first
#' stage of a 2-stage partitioning in which sequences/cells are partitioned in the first stage
#' based on V gene and J gene, and then in the second stage further splits the groups based on
#' junction length (the second stage must be performed independently, as this only returns the
#' first stage results).
#'
#' In the input \code{data}, the \code{v_call}, \code{j_call}, \code{cell_id}, and \code{locus}
#' columns, if present, must be of type \code{character} (as opposed to \code{factor}).
#'
#' It is assumed that ambiguous gene assignments are separated by commas.
#'
#' All rows containing \code{NA} values in any of the \code{v_call}, \code{j_call}, and \code{junc_len}
#' (if \code{junc_len != NULL}) columns will be removed. A warning will be issued when a row
#' containing an \code{NA} is removed.
#'
#' @section Expectations for single-cell data:
#'
#' Single-cell paired chain data assumptions:
#'   \itemize{
#'      \item every row represents a sequence (chain).
#'      \item heavy/long and light/short chains of the same cell are linked by \code{cell_id}.
#'      \item the value in \code{locus} column indicates whether the chain is the heavy/long or light/short chain.
#'      \item each cell possibly contains multiple heavy/long and/or light/short chains.
#'      \item every chain has its own V(D)J annotation, in which ambiguous V(D)J
#'            annotations, if any, are separated by a comma.
#'   }
#'
#' Single-cell example:
#'   \itemize{
#'      \item A cell has 1 heavy chain and 2 light chains.
#'      \item There should be 3 rows corresponding to this cell.
#'      \item One of the light chains may have an ambiguous V annotation which looks like \code{"Homsap IGKV1-39*01 F,Homsap IGKV1D-39*01 F"}.
#'   }
#'
#' @examples
#' # Group by genes
#' db <- groupGenes(ExampleDb)
#' head(db$vj_group)
#'
#' @export
groupGenes <- function(data, v_call = "v_call", j_call = "j_call", junc_len = NULL,
                    sequence_alignment = NULL, cell_id = NULL, split_light = FALSE,
                    locus = "locus", only_heavy = TRUE, first = FALSE) {
    # CGJ 6/24/24 -- onlyHeavy warning
    # Deprecation/Removal of only_heavy = FALSE
    if (!only_heavy) {
        warning("only_heavy = FALSE is deprecated. Running as if only_heavy = TRUE")
        only_heavy <- TRUE
    }

    if (split_light) {
      warning(paste(
        "split_light = TRUE is deprecated.",
        "Please use alakazam::groupLightGenes() for light chain based grouping."))
      split_light <- FALSE
    }

    # CGJ 6/24/24 mixed data check -- with the lc options removed we want it to go
    # through the SC pathway
    # Let the user know that data seems to have single cell sequences, but they didn't set up
    # the function to run in single cell mode
    if (is.null(cell_id) & "cell_id" %in% colnames(data) & !is.null(locus)) {
        nmissing <- sum(is.na(data$cell_id))
        if (nmissing < nrow(data) & nmissing > 0) {
            # cell_id values are partially missing
            stop(paste(
                "A cell_id column was found in the data, but was not specified.",
                "Additionally, the data appears to have paired and unpaired cell data.",
                "This data type requires the single cell workflow, please specify the cell_id and rerun."
            ))
        } else if (nmissing == 0) {
            # all cell_id values are present
            stop(paste(
                "A cell_id column was found in the data, but was not specified.",
                "This data type requires the single cell workflow, please specify the cell_id and rerun."
            ))
        } else {
            # all cell_id values are missing
            warning(paste(
                "A cell_id column was found in the data, but was not specified. All values are NA."
            ))
        }
    }

    # Check base input
    # CGJ 4/12/24 added locus to this check to not repeat later
    check <- checkColumns(data, c(v_call, j_call, junc_len, sequence_alignment, locus))
    if (check != TRUE) {
        stop(paste(
            "A column or some combination of columns v_call, j_call,",
            "junc_len, sequence_alignment, and locus were not found in the data"
        ))
    }
    # CGJ 4/12/24
    # check for factors here rather than after the indexing/one-to-one annotation check
    # NULL will disappear when doing c()
    # c(NULL,NULL) gives NULL still
    cols_for_grouping <- c(v_call, j_call, junc_len)
    # cols cannot be factor
    if (any(sapply(cols_for_grouping, function(x) {
        class(data[[x]]) == "factor"
    }))) {
        stop(
            "one or more of { ", v_call, ", ", j_call,
            ifelse(is.null(junc_len), " ", ", "), junc_len,
            "} is factor. Must be character.\nIf using read.table(), make sure to set stringsAsFactors=FALSE.\n"
        )
    }

    # if necessary, cast select columns to character (factor not allowed later on)
    if (!is(data[[v_call]], "character")) {
        data[[v_call]] <- as.character(data[[v_call]])
    }
    if (!is(data[[j_call]], "character")) {
        data[[j_call]] <- as.character(data[[j_call]])
    }

    # e.g.: "Homsap IGHV3-7*01 F,Homsap IGHV3-6*01 F;Homsap IGHV1-4*01 F"
    separator_within_seq <- ","
    separator_between_seq <- ";"

    # single-cell mode? CGJ 6/24/24 -- SC mode is not needed?
    # Initialize mixed
    mixed <- FALSE
    single_cell <- FALSE
    if (!is.null(cell_id) & !is.null(locus)) {
        # single cell fields exist
        if (sum(is.na(data[[cell_id]])) == 0) {
            # all rows have cell_id data
            single_cell <- TRUE

            if (!is(data[[cell_id]], "character")) {
                data[[cell_id]] <- as.character(data[[cell_id]])
            }
            if (!is(data[[locus]], "character")) {
                data[[locus]] <- as.character(data[[locus]])
            }

            # check locus column
            valid_loci <- c("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG")
            check <- !all(unique(data[[locus]]) %in% valid_loci)
            if (check) {
                stop("The locus column contains invalid loci annotations.")
            }
        } else if (any(!is.na(data[[cell_id]]))) {
            # some rows have cell_id data, and some NA
            single_cell <- TRUE
            mixed <- TRUE

            if (!is(data[[cell_id]], "character")) {
                data[[cell_id]] <- as.character(data[[cell_id]])
            }
            if (!is(data[[locus]], "character")) {
                data[[locus]] <- as.character(data[[locus]])
            }

            # check locus column
            valid_loci <- c("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG")
            check <- !all(unique(data[[locus]]) %in% valid_loci)
            if (check) {
                stop("The locus column contains invalid loci annotations.")
            }
        }
    }

    # only set if `single_cell` & `only_heavy`
    v_call_light <- NULL
    j_call_light <- NULL
    junc_len_light <- NULL

    # single-cell mode
    if (single_cell) {
        # make a copy
        data_orig <- data
        # regardless of using heavy only, or using both heavy and light
        # for each cell
        # - index wrt data of heavy chain
        # - index wrt data of light chain(s)
        cell_id_uniq <- unique(data[[cell_id]])
        if (mixed) {
            cell_seq_idx <- sapply(cell_id_uniq, function(x) {
                if (is.na(x)) {
                    # heavy chain
                    idx_h <- which(is.na(data[[cell_id]]) & data[[locus]] %in% c("IGH", "TRB", "TRD"))
                } else {
                    # heavy chain
                    idx_h <- which(data[[cell_id]] == x & data[[locus]] %in% c("IGH", "TRB", "TRD"))
                }
                # light chain
                idx_l <- which(data[[cell_id]] == x & data[[locus]] %in% c("IGK", "IGL", "TRA", "TRG"))
                return(list(heavy = idx_h, light = idx_l))
            }, USE.NAMES = FALSE, simplify = FALSE)
        } else {
            cell_seq_idx <- sapply(cell_id_uniq, function(x) {
                # heavy chain
                idx_h <- which(data[[cell_id]] == x & data[[locus]] %in% c("IGH", "TRB", "TRD"))
                # light chain
                idx_l <- which(data[[cell_id]] == x & data[[locus]] %in% c("IGK", "IGL", "TRA", "TRG"))

                return(list(heavy = idx_h, light = idx_l))
            }, USE.NAMES = FALSE, simplify = FALSE)
        }


        # use heavy chains only
        # Straightforward subsetting like below won't work in cases
        #     where multiple HCs are present for a cell
        # CGJ 6/16/23
        # subset to heavy only -- for both B and T cells
        data <- data_orig[isHeavyChain(data_orig, locus = locus), ]

        # Check for cells with two heavy chains
        # singleCellValdiation 4/12/24
        if (!mixed) {
            data <- singleCellValidation(data, locus = locus, cell_id = cell_id)
        }

        # flatten data
        cols <- c(cell_id, v_call, j_call, junc_len)
        data <- data.frame(matrix(NA, nrow = length(cell_seq_idx), ncol = length(cols)))
        colnames(data) <- cols

        for (i_cell in 1:length(cell_seq_idx)) {
            i_cell_h <- cell_seq_idx[[i_cell]][["heavy"]]

            data[[cell_id]][i_cell] <- cell_id_uniq[i_cell]

            # heavy chain V, J, junc_len
            # If the cell doesn't have heavy chain data, the gene
            # calls assigned with paste0 will be "" (empty strings)
            data[[v_call]][i_cell] <- paste0(data_orig[[v_call]][i_cell_h],
                collapse = separator_between_seq
            )
            data[[j_call]][i_cell] <- paste0(data_orig[[j_call]][i_cell_h],
                collapse = separator_between_seq
            )
            if (!is.null(junc_len)) {
                data[[junc_len]][i_cell] <- paste0(data_orig[[junc_len]][i_cell_h],
                    collapse = separator_between_seq
                )
            }
        }
    }

    # if(mixed){
    # remove the entry(s) from data and cell_seq_idx that are cells with only light chains
    # indx <- which(data[[v_call]] == "")
    # data <- data[-indx,]
    # cell_seq_idx <- cell_seq_idx[-indx]
    # }

    # one-to-one annotation-to-chain correspondence for both V and J (heavy)
    # for each cell/row, number of between_seq separators in heavy V annotation and in heavy J annotation must match
    # (in theory, there should be 1 heavy chain per cell; but 10x can return cell with >1 heavy chains and
    #  you never know if the user will supply this cell as input)
    n_separator_btw_seq_v_heavy <- stringi::stri_count_fixed(str = data[[v_call]], pattern = separator_between_seq)
    n_separator_btw_seq_j_heavy <- stringi::stri_count_fixed(str = data[[j_call]], pattern = separator_between_seq)
    if (any(n_separator_btw_seq_v_heavy != n_separator_btw_seq_j_heavy, na.rm = TRUE)) {
        stop("Requirement not met: one-to-one annotation-to-chain correspondence for both V and J (heavy)")
    }


    # NULL will disappear when doing c()
    # c(NULL,NULL) gives NULL still
    cols_for_grouping_heavy <- c(v_call, j_call, junc_len)
    cols_for_grouping_light <- c(v_call_light, j_call_light, junc_len_light)

    # Check NA(s) in columns
    bool_na <- rowSums(is.na(data[, c(cols_for_grouping_heavy, cols_for_grouping_light)])) > 0
    # Check for empty strings as well. They happen
    # if a single cell cell_id only has light chain data.
    # If not removed, the group identifiers can have numbering not correlative e.g G2, G3, and no G1.
    bool_empty <- rowSums(data[, c(cols_for_grouping_heavy, cols_for_grouping_light)] == "") > 0
    # consider empty as NA
    bool_na <- bool_na | bool_empty
    if (any(bool_na)) {
        entityName <- ifelse(single_cell, " cell(s)", " sequence(s)")
        msg <- paste0(
            "NA(s) found in one or more of { ",
            v_call, ", ", j_call,
            ifelse(is.null(junc_len), "", ", "), junc_len,
            ifelse(is.null(v_call_light), "", ", "), v_call_light,
            ifelse(is.null(j_call_light), "", ", "), j_call_light,
            ifelse(is.null(junc_len_light), "", ", "), junc_len_light,
            " } columns. ", sum(bool_na), entityName, " removed.\n"
        )
        warning(msg)
        data <- data[!bool_na, ]
        if (single_cell) {
            # maintain one-to-one relationship between
            # rows of data, cell_id_uniq, and cell_seq_idx
            cell_id_uniq <- cell_id_uniq[!bool_na]
            cell_seq_idx <- cell_seq_idx[!bool_na]
        }
    }

    ### expand

    # speed-up strategy
    # compute expanded VJL combos for unique rows
    # then distribute back to all rows

    # unique combinations of VJL
    # heavy chain seqs only
    if ((!single_cell) | (single_cell & only_heavy)) {
        combo_unique <- unique(data[, cols_for_grouping_heavy])

        # unique components
        v_unique <- unique(combo_unique[[v_call]])
        j_unique <- unique(combo_unique[[j_call]])

        # map each row in full data to unique combo
        m_v <- match(data[[v_call]], v_unique)
        m_j <- match(data[[j_call]], j_unique)

        # CGJ 4/15/24 put together instead of back to back steps for same condition
        if (is.null(junc_len)) {
            combo_unique_full_idx <- sapply(1:nrow(combo_unique), function(i) {
                idx_v <- which(v_unique == combo_unique[[v_call]][i])
                idx_j <- which(j_unique == combo_unique[[j_call]][i])
                idx <- which(m_v == idx_v & m_j == idx_j)
                return(idx)
            }, simplify = FALSE, USE.NAMES = FALSE)
            exp_lst <- sapply(1:nrow(combo_unique), function(i) {
                getAllVJL(
                    v = combo_unique[[v_call]][i], j = combo_unique[[j_call]][i],
                    l = NULL, first = first,
                    sep_anno = separator_within_seq, sep_chain = separator_between_seq
                )
            }, simplify = F, USE.NAMES = FALSE)
        } else {
            l_unique <- unique(combo_unique[[junc_len]])
            m_l <- match(data[[junc_len]], l_unique)
            combo_unique_full_idx <- sapply(1:nrow(combo_unique), function(i) {
                idx_v <- which(v_unique == combo_unique[[v_call]][i])
                idx_j <- which(j_unique == combo_unique[[j_call]][i])
                idx_l <- which(l_unique == combo_unique[[junc_len]][i])
                idx <- which(m_v == idx_v & m_j == idx_j & m_l == idx_l)
                return(idx)
            }, simplify = FALSE, USE.NAMES = FALSE)
            exp_lst <- sapply(1:nrow(combo_unique), function(i) {
                getAllVJL(
                    v = combo_unique[[v_call]][i], j = combo_unique[[j_call]][i],
                    l = combo_unique[[junc_len]][i], first = first,
                    sep_anno = separator_within_seq, sep_chain = separator_between_seq
                )
            }, simplify = F, USE.NAMES = FALSE)
        }
    }

    # one-to-one correspondence btw exp_lst and combo_unique_full_idx
    # exp_lst: VJL combinations
    # combo_unique_full_idx: rows in data carrying each exp_lst
    # exp_lst may not be all unique because gene-level info is kept instead of allele-level
    # make exp_lst unique

    exp_lst_uniq <- unique(exp_lst)
    exp_lst_uniq_full_idx <- sapply(exp_lst_uniq, function(x) {
        # wrt exp_lst, therefore also wrt combo_unique_full_idx
        idx_lst <- which(unlist(lapply(exp_lst, function(y) {
            length(y) == length(x) && all(y == x)
        })))
        # merge

        unlist(combo_unique_full_idx[idx_lst], use.names = FALSE)
    }, simplify = FALSE, USE.NAMES = FALSE)

    stopifnot(length(unique(unlist(exp_lst_uniq_full_idx, use.names = FALSE))) == nrow(data))
    # tip: unlist with use.names=F makes it much faster (>100x)
    # https://www.r-bloggers.com/speed-trick-unlist-use-namesfalse-is-heaps-faster/
    exp_uniq <- sort(unique(unlist(exp_lst_uniq, use.names = FALSE)))
    n_cells_or_seqs <- nrow(data)

    # notes on implementation

    # regular/dense matrix is more straightforward to implement but very costly memory-wise
    # sparse matrix is less straightforward to implement but way more memory efficient

    # sparse matrix is very slow to modify to on-the-fly (using a loop like for dense matrix)
    # way faster to construct in one go

    # (DO NOT DELETE)
    # for illustrating the concept
    # this is the way to go if using regular matrix (memory-intensive)
    # same concept implemented using sparse matrix

    # mtx_cell_VJL <- matrix(0, nrow=nrow(data), ncol=length(exp_uniq))
    # colnames(mtx_cell_VJL) <- exp_uniq
    #
    # mtx_adj <- matrix(0, nrow=length(exp_uniq), ncol=length(exp_uniq))
    # rownames(mtx_adj) <- exp_uniq
    # colnames(mtx_adj) <- exp_uniq
    #
    # outdated:
    # for (i_cell in 1:length(exp_lst)) {
    #     #if (i_cell %% 1000 == 0) { cat(i_cell, "\n") }
    #     cur_uniq <- unique(exp_lst[[i_cell]])
    #     mtx_cell_VJL[i_cell, cur_uniq] <- 1
    #     mtx_adj[cur_uniq, cur_uniq] <- 1
    # }

    # actual implementation using sparse matrix from Matrix package

    ### matrix indicating relationship between cell and VJ(L) combinations
    # row: cell
    # col: unique heavy VJ(L) (and light VJ(L))

    # row indices
    m1_i <- lapply(1:length(exp_lst_uniq), function(i) {
        rep(exp_lst_uniq_full_idx[[i]], each = length(exp_lst_uniq[[i]]))
    })
    m1_i_v <- unlist(m1_i, use.names = FALSE)

    # column indices
    m1_j <- lapply(1:length(exp_lst_uniq), function(i) {
        # wrt exp_uniq
        idx <- match(exp_lst_uniq[[i]], exp_uniq)
        # stopifnot( all.equal( exp_uniq[idx], exp_lst_uniq[[i]] ) )

        rep.int(idx, length(exp_lst_uniq_full_idx[[i]]))
    })
    m1_j_v <- unlist(m1_j, use.names = FALSE)

    stopifnot(length(m1_i_v) == length(m1_j_v))

    # no particular need for this to be not of class "nsparseMatrix"
    # so no need to specify x=rep(1, length(m1_i))
    # not specifying makes it even more space-efficient
    mtx_cell_VJL <- Matrix::sparseMatrix(
        i = m1_i_v, j = m1_j_v,
        dims = c(n_cells_or_seqs, length(exp_uniq)),
        symmetric = F, triangular = F, index1 = T,
        dimnames = list(NULL, exp_uniq)
    )

    ### adjacency matrix
    # row and col: unique heavy VJ(L) (and light VJ(L))

    # row indices
    m2_i <- lapply(1:length(exp_lst_uniq), function(i) {
        # wrt exp_uniq
        idx <- match(exp_lst_uniq[[i]], exp_uniq)
        # stopifnot( all.equal( exp_uniq[idx], exp_lst_uniq[[i]] ) )

        rep(idx, each = length(exp_lst_uniq[[i]]))
    })
    m2_i_v <- unlist(m2_i, use.names = FALSE)

    # col indices
    m2_j <- lapply(1:length(exp_lst_uniq), function(i) {
        # wrt exp_uniq
        idx <- match(exp_lst_uniq[[i]], exp_uniq)
        # stopifnot( all.equal( exp_uniq[idx], exp_lst_uniq[[i]] ) )

        rep.int(idx, length(exp_lst_uniq[[i]]))
    })
    m2_j_v <- unlist(m2_j, use.names = FALSE)

    stopifnot(length(m2_i_v) == length(m2_j_v))

    # important: x must be specified for mtx_adj in order to make it not of class "nsparseMatrix"
    # this is because igraph accepts sparse matrix from Matrix but not the "pattern" matrices variant
    mtx_adj <- Matrix::sparseMatrix(
        i = m2_i_v, j = m2_j_v, x = rep(1, length(m2_i_v)),
        dims = c(length(exp_uniq), length(exp_uniq)),
        symmetric = F, triangular = F, index1 = T,
        dimnames = list(exp_uniq, exp_uniq)
    )

    rm(m1_i, m1_j, m2_i, m2_j, m1_i_v, m1_j_v, m2_i_v, m2_j_v)

    ### identify connected components based on adjcencey matrix
    # this is the grouping
    # source: https://stackoverflow.com/questions/35772846/obtaining-connected-components-in-r

    # Create igraph object from adjacency matrix
    if (sum(rowSums(mtx_adj) > 0) == nrow(mtx_adj)) {
        # This "if" is to ignore a warning in the special case
        # that all sequences are isolated (only diagonal elements).
        # When mtx_adj is a diagonal matrix and diag=FALSE (no self-links), 
        # the diagonal will be zeroed out and max, used somewhere in the igraph function, 
        # will return an error like "no non-missing arguments to max"
        withCallingHandlers(
            g <- igraph::graph_from_adjacency_matrix(adjmatrix = mtx_adj, mode = "undirected", diag = FALSE),
            warning = function(w) {
                if (grepl("no non-missing arguments to max", w$message)) {
                    invokeRestart("muffleWarning")
                }
            }
        )
    } else {
        g <- igraph::graph_from_adjacency_matrix(adjmatrix = mtx_adj, mode = "undirected", diag = FALSE)
    }
    # plot(g, vertex.size=10, vertex.label.cex=1, vertex.color="skyblue", vertex.label.color="black", vertex.frame.color="transparent", edge.arrow.mode=0)


    connected <- igraph::components(g)
    VJL_groups <- igraph::groups(connected)
    names(VJL_groups) <- paste0("G", 1:length(VJL_groups))

    ### identify cells associated with each connected component (grouping)

    # each entry corresponds to a group/partition
    # each element within an entry is a cell

    cellIdx_byGroup_lst <- lapply(VJL_groups, function(x) {
        if (length(x) > 1) {
            # matrix
            # important to specify rowSums from Matrix package
            # base::rowSums will NOT work
            cell_idx <- which(Matrix::rowSums(mtx_cell_VJL[, x, drop = F]) > 0)
        } else {
            # vector
            cell_idx <- which(mtx_cell_VJL[, x] > 0)
        }
        return(cell_idx)
    })

    # sanity check: there should be perfect/disjoint partitioning
    # (each cell has exactly one group assignment)
    stopifnot(n_cells_or_seqs == length(unique(unlist(cellIdx_byGroup_lst, use.names = FALSE))))

    # assign
    data$vj_group <- NA
    for (i in 1:length(cellIdx_byGroup_lst)) {
        data[["vj_group"]][cellIdx_byGroup_lst[[i]]] <- names(VJL_groups)[i]
    }
    stopifnot(!any(is.na(data[["vj_group"]])))

    if (!single_cell) {
        return(data)
    } else {
        data_orig$vj_group <- NA

        # map back to data_orig
        if (!mixed) {
            for (i_cell in 1:nrow(data)) {
                # wrt data_orig
                i_orig_h <- cell_seq_idx[[i_cell]][["heavy"]]
                i_orig_l <- cell_seq_idx[[i_cell]][["light"]]
                # sanity check
                stopifnot(all(data_orig[[cell_id]][c(i_orig_h, i_orig_l)] == cell_id_uniq[i_cell]))
                # grouping
                data_orig$vj_group[c(i_orig_h, i_orig_l)] <- data$vj_group[i_cell]
            }
        } else {
            for (i_cell in 1:nrow(data)) {
                i_orig_h <- cell_seq_idx[[i_cell]][["heavy"]]
                i_orig_l <- cell_seq_idx[[i_cell]][["light"]]

                # if it's just the light chain give in an NA and skip
                if (length(i_orig_h) == 0 & length(i_orig_l) == 1) {
                    data_orig$vj_group[i_orig_l] <- NA
                    next
                }

                # sanity check
                # both chains are present in the cell
                # ssnn: TODO BUG This sanity check doesn't work for mixed data
                # Error in if (!is.na(data_orig[[cell_id]][i_orig_h]) & length(i_orig_l) !=  :
                #              the condition has length > 1
                # Debug shows:
                # !is.na(data_orig[[cell_id]][i_orig_h])
                # [1] FALSE FALSE
                # Browse[1]> data
                #   cell_id                           v_call            j_call vj_group
                # 1       1                       IGHV1-1*01          IGHJ2*01       G2
                # 2       2                       IGHV1-1*01          IGHJ1*01       G1
                # 3       3                       IGHV1-2*01          IGHJ1*01       G1
                # 4    <NA> IGHV1-1*01,IGHV1-2*01;IGHV1-2*01 IGHJ1*01;IGHJ1*01       G1
                # Browse[1]> data_orig
                #   subject_id                v_call   j_call     junction locus cell_id junction_length vj_group
                # 1         S1            IGHV1-1*01 IGHJ2*01 TGTAAAAAATGG   IGH       1              12       G2
                # 2         S1            IGHV1-1*01 IGHJ1*01 TGTAAAAAATGG   IGH       2              12       G1
                # 3         S1            IGHV1-2*01 IGHJ1*01 TGTAAAACCTGG   IGH       3              12       G1
                # 4         S1 IGHV1-1*01,IGHV1-2*01 IGHJ1*01 TGTAAACCCTGG   IGH    <NA>              12     <NA>
                # 5         S1            IGHV1-2*01 IGHJ1*01 TGTAAACCCTGG   IGH    <NA>              12     <NA>
                # 6         S1            IGKV1-1*01 IGKJ1*01 TGTCCCCCCTGG   IGK       1              12       G2
                # 7         S1            IGKV1-1*01 IGKJ1*01 TGTCCCCCCTGG   IGK    <NA>              12     <NA>
                # account for the NA cell_ids length being longer than 1
                for (i in 1:length(i_orig_h)) {
                    i_orig_h_temp <- i_orig_h[i]
                    if (!is.na(data_orig[[cell_id]][i_orig_h_temp]) & length(i_orig_l) != 0) {
                        # sanity check
                        stopifnot(all(data_orig[[cell_id]][c(i_orig_h_temp, i_orig_l)] == cell_id_uniq[i_cell]))
                    } else {
                        # just the heavy chain
                        if (is.na(data_orig[[cell_id]][i_orig_h_temp])) {
                            stopifnot(is.na(cell_id_uniq[i_cell]))
                        } else {
                            stopifnot(data_orig[[cell_id]][i_orig_h_temp] == cell_id_uniq[i_cell])
                        }
                    }
                }
                # grouping
                data_orig$vj_group[c(i_orig_h, i_orig_l)] <- data$vj_group[i_cell]
            }
        }

        return(data_orig)
    }
}

#' Sort V(D)J genes
#'
#' \code{sortGenes} sorts a vector of V(D)J gene names by either lexicographic ordering
#' or locus position.
#'
#' @param    genes    vector of strings representing V(D)J gene names.
#' @param    method   string defining the method to use for sorting genes. One of:
#'                    \itemize{
#'                      \item \code{"name"}:      sort in lexicographic order. Order is by
#'                                                family first, then gene, and then allele.
#'                      \item \code{"position"}:  sort by position in the locus, as
#'                                                determined by the final two numbers
#'                                                in the gene name. Non-localized genes
#'                                                are assigned to the highest positions.
#'                    }
#'
#' @return   A sorted character vector of gene names.
#'
#' @seealso  See \code{getAllele}, \code{getGene} and \code{getFamily} for parsing
#'           gene names.
#'
#' @examples
#' # Create a list of allele names
#' genes <- c(
#'     "IGHV1-69D*01", "IGHV1-69*01", "IGHV4-38-2*01", "IGHV1-69-2*01",
#'     "IGHV2-5*01", "IGHV1-NL1*01", "IGHV1-2*01,IGHV1-2*05",
#'     "IGHV1-2", "IGHV1-2*02", "IGHV1-69*02"
#' )
#'
#' # Sort genes by name
#' sortGenes(genes)
#'
#' # Sort genes by position in the locus
#' sortGenes(genes, method = "pos")
#'
#' @export
sortGenes <- function(genes, method = c("name", "position")) {
    ## DEBUG
    # method="name"

    # Check arguments
    method <- match.arg(method)

    # Build sorting table
    sort_tab <- tibble(CALL = sort(getAllele(genes, first = FALSE, strip_d = FALSE))) %>%
        # Determine the gene and family
        mutate(
            FAMILY = getFamily(!!rlang::sym("CALL"), first = TRUE, strip_d = FALSE),
            GENE = getGene(!!rlang::sym("CALL"), first = TRUE, strip_d = FALSE),
            ALLELE = getAllele(!!rlang::sym("CALL"), first = TRUE, strip_d = FALSE)
        ) %>%
        # Identify first gene number, second gene number and allele number
        mutate(
            G1 = gsub("[^-]+-([^-\\*D]+).*", "\\1", !!rlang::sym("GENE")),
            G1 = as.numeric(gsub("[^0-9]+", "99", !!rlang::sym("G1"))),
            G2 = gsub("[^-]+-[^-]+-?", "", !!rlang::sym("GENE")),
            G2 = as.numeric(gsub("[^0-9]+", "99", !!rlang::sym("G2"))),
            A1 = as.numeric(sub("[^\\*]+\\*|[^\\*]+$", "", !!rlang::sym("ALLELE")))
        )

    # Convert missing values to 0
    sort_tab[is.na(sort_tab)] <- 0

    # Sort
    if (method == "name") {
        sorted_genes <- arrange(sort_tab, !!!rlang::syms(c("FAMILY", "G1", "G2", "A1")))[["CALL"]]
    } else if (method == "position") {
        sorted_genes <- arrange(
            sort_tab,
            desc(!!rlang::sym("G1")),
            desc(!!rlang::sym("G2")),
            !!rlang::sym("FAMILY"),
            !!rlang::sym("A1")
        )[["CALL"]]
    }

    return(sorted_genes)
}

#' Group sequences by light chain gene assignment
#'
#' \code{groupLightGenes} groups sequences within existing clones by shared light 
#' chain V and J gene assignments, and optionally also by junction lengths. This 
#' function is intended to be used after clonal assignment to further subdivide 
#' clones using light chain information. IGH:IGK/IGL and TRB:TRA and TRD:TRG paired 
#' single-cell BCR/TCR sequencing is supported. Heavy chain sequences lacking a 
#' paired light chain are assigned to a light chain vj_group based on sequence 
#' similarity to paired heavy chains within the same clone.
#'
#' @param    data          data.frame containing sequence data.
#' @param    v_call        name of the column containing the heavy/long chain
#'                         V-segment allele calls.
#' @param    j_call        name of the column containing the heavy/long chain
#'                         J-segment allele calls.
#' @param    junc_len      name of column containing the junction length.
#'                         If \code{NULL} then 1-stage partitioning is perform
#'                         considering only the V and J genes is performed.
#'                         See Details for further clarification.
#' @param    sequence_alignment name of the column containing the sequence alignment.
#'                         Used to assign unpaired heavy chains to a light chain
#'                         group. Heavy chain sequences with a clone id must not
#'                         have \code{NA} or empty values in this column; the
#'                         function stops with an error if they do.
#' @param    cell_id       name of the column containing cell identifiers or barcodes.
#'                         If specified, grouping will be performed in single-cell mode
#'                         with the behavior governed by the \code{locus}. If set to
#'                         \code{NULL}, bulk sequencing data is assumed.
#' @param    clone         The clone id of the dataset as defined by heavy chains.
#' @param    locus         name of the column containing locus information.
#'                         Only applicable to single-cell data.
#'                         Ignored if \code{cell_id=NULL}.
#' @param    first         if \code{TRUE} only the first call of the gene assignments
#'                         is used. If \code{FALSE} the union of ambiguous gene
#'                         assignments is used to group all sequences with any
#'                         overlapping gene calls.
#' @param    nproc         Number of cores to use. Clones are processed in
#'                         parallel with \code{parallel::mclapply}. Must be a
#'                         positive integer. Values above 1 are not supported on
#'                         Windows and fall back to 1 with a warning. Warnings
#'                         raised while processing a clone are reported once
#'                         per distinct message, naming the clones affected,
#'                         and an error in any clone stops the function.
#' 
#' @return   Returns a modified data.frame with light chain subgroup indices in 
#'           a new \code{vj_group_light} column. These labels are only unique within
#'           a clone. A combination of clone id and vj_group_light provides true 
#'           clonal subgroups. Heavy chain sequences in clones with no light chain 
#'           data  will have \code{NA} in \code{vj_group_light}. Unpaired heavy 
#'           chain sequences within clones that do have light chain data will be 
#'           assigned to the nearest light chain subgroup based on Hamming 
#'           distance to paired heavy chains using the column provided in the \code{sequence_alignment} parameter.
#'
#'           If \code{junc_len} is supplied, grouping will be based on V gene, 
#'           J gene, and junction length simultaneously. The output column name 
#'           will remain \code{vj_group_light} regardless.
#'
#'           The output \code{v_call}, \code{j_call}, \code{cell_id}, and \code{locus}
#'           columns will be converted to type \code{character} if they were of
#'            type \code{factor} in the input \code{data}.
#'
#' @details
#' Values in the \code{locus} column must be one of \code{c("IGH", "IGK", "IGL")} 
#' for BCR or \code{c("TRA", "TRB", "TRD", "TRG")} for TCR sequences. Otherwise, 
#' the function returns an error message and stops.
#'
#' Heavy chain sequences lacking a paired light chain (i.e., no light chain row shares
#' the same \code{cell_id}) are assigned to a vj_group_light value based on 
#' Hamming distance to paired heavy chain sequences within the same clone using the sequence provided in the \code{sequence_alignment} parameter. In the 
#' case of ties, the largest vj_group_light is preferred; if vj_group_light sizes 
#' are equal, the lowest-numbered vj_group_light is used.
#' 
#' If light chain sequences have NA or "" values for v_call, j_call, or junc_len 
#' they will not go through the grouping process. Rather, their paired heavy chain
#' will be treated as if it were a unpaired cell. The resulting grouping will be 
#' applied to the light chain sequence. 
#' 
#' Cells with ambiguous V or J calls or cells with multiple light chains will be 
#' linked within a clone, analogous to single-linkage clustering on the heavy chain. If 
#' first = TRUE then this transitive linking only happens when there are multiple
#' light chains to a cell that fall into different groups. 
#'
#' Specifying \code{junc_len} will force \code{groupLightGenes} to perform grouping
#' based on V gene, J gene, and junction length simultaneously. If \code{junc_len=NULL},
#' grouping is based on V gene and J gene only.
#'
#' All heavy chain sequences containing \code{NA} values in any of the \code{v_call}, \code{j_call},
#' and \code{junc_len} (if \code{junc_len != NULL}) columns will be removed by 
#' the internal \code{groupGenes} call. A warning will be issued when this occurs.
#'
#' @examples
#' # After clonal assignment, further subdivide clones by light chain gene usage
#' db <- groupLightGenes(ExampleDb, clone = "clone_id", cell_id = NULL)
#' head(db$vj_group_light)
#'
#' @export
groupLightGenes <- function(data, v_call = "v_call", j_call = "j_call", 
                            junc_len = NULL, sequence_alignment = "sequence_alignment",
                            cell_id = "cell_id", clone = "clone_id", locus = "locus",
                            first = FALSE, nproc = 1) {

  # Check required columns
  cols_to_check <- c(v_call, j_call, junc_len, sequence_alignment, locus, clone)
  check <- checkColumns(data, cols_to_check)
  if (check != TRUE) {
    stop(paste("One or more required columns were not found in the data:",
               paste(cols_to_check, collapse = ", ")))
  }

  # cell_id handling
  if (is.null(cell_id)) {
    cell_id_exists_text <- ". "
    if ("cell_id" %in% colnames(data)) {
      cell_id_exists_text <- ", but 'cell_id' found in `data`. "
    }
    warning(paste0(
      "cell_id not specified", cell_id_exists_text,
      "Heavy chain sequences will have NA for vj_group_light. ",
      "For full paired analysis, please specify `cell_id`."
    ))
    data$vj_group_light <- NA
    return(data)
  } else if (!cell_id %in% colnames(data)) {
    # cell_id column specified but does not exist in data
    stop(paste0("The specified `cell_id` (", cell_id, ") column is not found in `data`."))
  }
  
  # cast factors to character -- same as groupGenes
  for (col in c(v_call, j_call, cell_id, locus)) {
    if (!is.null(col) && is.factor(data[[col]])) {
      data[[col]] <- as.character(data[[col]])
    }
  }
  
  # validate locus values
  valid_loci <- c("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG")
  if (!all(unique(data[[locus]]) %in% valid_loci)) {
    stop("The locus column contains invalid loci annotations.")
  }
  
  heavy_loci <- c("IGH", "TRB", "TRD")
  light_loci <- c("IGK", "IGL", "TRA", "TRG")
  
  if (!is.numeric(nproc) || length(nproc) != 1 || is.na(nproc) || nproc < 1 ||
      nproc != round(nproc)) {
    stop("nproc must be a positive integer.")
  }
  nproc <- as.integer(nproc)
  # mclapply forks, which Windows does not support
  if (nproc > 1 && .Platform$OS.type == "windows") {
    warning("nproc > 1 is not supported on Windows. Running with nproc = 1.")
    nproc <- 1L
  }

  # heavy chain alignments are used to place unpaired heavy chains, so they
  # must all be present
  heavy_in_clone <- data[[locus]] %in% heavy_loci & !is.na(data[[clone]])
  bad_alignment <- heavy_in_clone &
    (is.na(data[[sequence_alignment]]) | data[[sequence_alignment]] == "")
  if (any(bad_alignment)) {
    stop(paste0(sum(bad_alignment), " heavy chain sequence(s) have NA or empty values in ",
                "the ", sequence_alignment, " column. Remove or fix these sequences ",
                "before running groupLightGenes."))
  }

  # work on a plain data.frame and integer row indices (tibbles drop rownames)
  data <- as.data.frame(dplyr::ungroup(data), stringsAsFactors = FALSE)
  data$vj_group_light <- NA

  # row indices of each clone (split drops NA clone ids)
  clone_rows <- split(seq_len(nrow(data)), data[[clone]])

  # light chains groupGenes cannot group (NA or empty V, J, or junction length).
  # These are left out of grouping and pairing, so their cell is treated as
  # unpaired, and they inherit their cell's heavy chain group at the end. 
  # TODO decide if we want to have it included or just drop the light chain
  light_cols <- c(v_call, j_call, junc_len)
  light_bad <- data[[locus]] %in% light_loci & !is.na(data[[clone]]) &
    rowSums(is.na(data[, light_cols, drop = FALSE]) |
              data[, light_cols, drop = FALSE] == "") > 0
  if (any(light_bad)) {
    warning(paste0(sum(light_bad), " light chain sequence(s) with NA or empty values in { ",
                   paste(light_cols, collapse = ", "), " } were excluded from light chain ",
                   "grouping. They are assigned the vj_group_light of their cell's heavy chain."))
  }

  # process one clone on its own subset. Returns the vj_group_light values for
  # that clone's rows, in the order of x.
  process_clone <- function(x) {
    db_c <- data[x, , drop = FALSE]
    groups <- rep(NA_character_, nrow(db_c))

    # split into heavy and light (row indices into db_c)
    idx_h <- which(db_c[[locus]] %in% heavy_loci)
    idx_l <- which(db_c[[locus]] %in% light_loci)

    # set aside light chains that cannot be grouped (see light_bad above)
    idx_l_bad <- idx_l[light_bad[x][idx_l]]
    idx_l <- setdiff(idx_l, idx_l_bad)

    # no usable light chains in this clone -- leave vj_group_light as NA
    if (length(idx_l) == 0) return(groups)

    # cells with paired light chain data
    paired_cells <- intersect(db_c[[cell_id]][idx_h], db_c[[cell_id]][idx_l])
    paired_cells <- paired_cells[!is.na(paired_cells)]

    # run groupGenes on light chain rows in bulk mode
    db_l <- db_c[idx_l, c(v_call, j_call, junc_len, locus), drop = FALSE]
    db_l$row_idx <- idx_l
    db_l_grouped <- alakazam::groupGenes(data = db_l,
                                         v_call = v_call,
                                         j_call = j_call,
                                         junc_len = junc_len,
                                         cell_id = NULL,
                                         locus = locus,
                                         first = first)

    # assign vj_group_light to light chain rows
    groups[db_l_grouped$row_idx] <- db_l_grouped$vj_group

    # merge light chain groups linked by a cell with multiple light chains.
    cell_groups <- lapply(split(groups[idx_l], db_c[[cell_id]][idx_l]),
                          function(g) unique(g[!is.na(g)]))
    links <- cell_groups[lengths(cell_groups) > 1]
    if (length(links) > 0) {
      # sort by group number so merged groups keep the lowest number
      group_ids <- unique(groups[idx_l][!is.na(groups[idx_l])])
      group_ids <- group_ids[order(as.integer(sub("^G", "", group_ids)))]
      edges <- do.call(rbind, lapply(links, function(g) cbind(g[-length(g)], g[-1])))
      graph <- igraph::graph_from_data_frame(as.data.frame(edges), directed = FALSE,
                                             vertices = data.frame(name = group_ids))
      membership <- igraph::components(graph)$membership
      grouped <- idx_l[!is.na(groups[idx_l])]
      groups[grouped] <- paste0("G", membership[groups[grouped]])
    }

    # assign vj_group_light to paired heavy chain rows. After merging, all of
    # a cell's light chains share one group.
    for (cellname in paired_cells) {
      # get the vj_group assigned to this cell's light chain(s)
      l_rows <- idx_l[db_c[[cell_id]][idx_l] == cellname]
      light_group <- unique(stats::na.omit(groups[l_rows]))
      if (length(light_group) == 0) next

      # assign to heavy chain row(s) for this cell
      h_rows <- idx_h[which(db_c[[cell_id]][idx_h] == cellname)]
      groups[h_rows] <- light_group
    }

    # handle unpaired heavy chains using seqDist. A heavy chain is "paired"
    # only if it actually received a group from its own light chain(s); any
    # heavy chain still without a group (no light chain, or a light chain that
    # could not be grouped) is placed by nearest neighbor.
    idx_h_paired <- idx_h[!is.na(groups[idx_h])]
    idx_h_unpaired <- idx_h[is.na(groups[idx_h])]

    if (length(idx_h_unpaired) > 0 && length(idx_h_paired) > 0) {
      # precompute subgroup sizes for tie-breaking
      subgroup_tab <- table(groups[idx_h_paired])

      for (i in seq_along(idx_h_unpaired)) {
        distances <- sapply(seq_along(idx_h_paired), function(x) {
          seqs <- c(db_c[[sequence_alignment]][idx_h_paired[x]],
                    db_c[[sequence_alignment]][idx_h_unpaired[i]])
          if (nchar(seqs[1]) != nchar(seqs[2])) {
            seqs <- alakazam::padSeqEnds(seqs)
          }
          alakazam::seqDist(seqs[1], seqs[2])
        })

        distances <- as.numeric(distances)
        min_dist <- min(distances)
        min_idx <- which(distances == min_dist)

        if (length(min_idx) == 1) {
          # unambiguous nearest neighbor
          assigned_group <- groups[idx_h_paired[min_idx]]
        } else {
          # tie -- get subgroups of all tied neighbors
          tied_groups <- groups[idx_h_paired[min_idx]]
          uniq_groups <- unique(tied_groups)

          if (length(uniq_groups) == 1) {
            # all tied neighbors are in the same subgroup
            assigned_group <- uniq_groups
          } else {
            # multiple subgroups -- pick largest
            group_sizes <- as.integer(subgroup_tab[uniq_groups])
            max_size <- max(group_sizes)
            largest_groups <- uniq_groups[group_sizes == max_size]

            if (length(largest_groups) == 1) {
              assigned_group <- largest_groups
            } else {
              # still tied -- pick lowest numbered group
              # extract numeric part of group label e.g. "G1" -> 1
              group_nums <- as.integer(gsub("^G", "", largest_groups))
              assigned_group <- largest_groups[which.min(group_nums)]
            }
          }
        }

        groups[idx_h_unpaired[i]] <- assigned_group
      }
    }

    # light chains set aside above inherit their cell's heavy chain group
    # TODO decide if this is what we want -- could just remove the light chain
    for (r in idx_l_bad) {
      cellname <- db_c[[cell_id]][r]
      if (is.na(cellname)) next
      h_rows <- idx_h[which(db_c[[cell_id]][idx_h] == cellname)]
      h_group <- unique(stats::na.omit(groups[h_rows]))
      if (length(h_group) > 0) groups[r] <- h_group[1]
    }

    return(groups)
  }

  # Run one clone, capturing its warnings and any error. Conditions raised in
  # forked mclapply workers never reach the parent session, so they are
  # returned as data and re-raised below. Capturing them for nproc = 1 too
  # keeps the behavior the same whatever the number of cores.
  run_clone <- function(x) {
    warns <- character(0)
    err <- NULL
    groups <- tryCatch(
      withCallingHandlers(process_clone(x),
                          warning = function(w) {
                            warns <<- c(warns, conditionMessage(w))
                            invokeRestart("muffleWarning")
                          }),
      error = function(e) {
        err <<- conditionMessage(e)
        NULL
      })
    list(groups = groups, warnings = warns, error = err)
  }

  # process clones in parallel, nproc clones at a time
  results <- parallel::mclapply(clone_rows, run_clone, mc.cores = nproc)

  # a worker that died (e.g. killed by the OS) returns NULL or a try-error
  # instead of the list built by run_clone
  died <- vapply(results, function(r) !is.list(r) || inherits(r, "try-error"),
                 logical(1))
  if (any(died)) {
    stop(paste0("groupLightGenes: the worker(s) for clone(s) ",
                paste(names(clone_rows)[died], collapse = ", "),
                " did not return a result."), call. = FALSE)
  }

  # re-raise worker warnings, once per distinct message, naming the clones
  warn_msgs <- unlist(lapply(results, `[[`, "warnings"), use.names = FALSE)
  warn_clones <- rep(names(clone_rows), lengths(lapply(results, `[[`, "warnings")))
  for (msg in unique(warn_msgs)) {
    clones_msg <- unique(warn_clones[warn_msgs == msg])
    clones_txt <- paste(utils::head(clones_msg, 10), collapse = ", ")
    if (length(clones_msg) > 10) {
      clones_txt <- paste0(clones_txt, ", and ", length(clones_msg) - 10, " more")
    }
    warning(paste0(trimws(msg), " [clone(s): ", clones_txt, "]"), call. = FALSE)
  }

  # any error inside a clone stops the run, naming the clone(s)
  errors <- lapply(results, `[[`, "error")
  failed <- !vapply(errors, is.null, logical(1))
  if (any(failed)) {
    stop(paste0("groupLightGenes failed for clone(s):\n",
                paste0("  ", names(clone_rows)[failed], ": ",
                       unlist(errors[failed]), collapse = "\n")),
         call. = FALSE)
  }

  # write each clone's groups back to its rows
  for (k in seq_along(results)) {
    data$vj_group_light[clone_rows[[k]]] <- results[[k]]$groups
  }

  return(data)
}
