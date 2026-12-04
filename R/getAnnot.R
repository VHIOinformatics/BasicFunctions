#' Load annotations for genes in a count matrix
#'
#' Loads a previously created genome annotation and returns rows in the same
#' order as the count matrix. Genes without an annotation are retained with
#' missing annotation fields.
#'
#' @param counts Count matrix or data frame with gene IDs as row names.
#' @param genome Genome and annotation version label used by [makeAnnot()].
#' @param annotDir Directory containing the genome-specific annotation folder.
#'
#' @return An annotation data frame in count-matrix row order. Unmatched genes
#'   have their `Geneid` and row name retained, with other fields set to `NA`.
#' @export getAnnot
#' @seealso [makeAnnot()]
getAnnot <- function(counts, genome, annotDir) {
  annotation_file <- file.path(
    annotDir,
    genome,
    paste0("geneGTF.", genome, ".Annot.RData")
  )
  # check and raise error: the file must exist with that name
  if (!file.exists(annotation_file)) {
    stop(
      "The annotation file for ",
      genome,
      " was not found at ",
      annotation_file,
      ". Create it with `makeAnnot()` first, o double check that the path correct. Use `listAnnot()` to list all available annotation files and gtfs.",
      call. = FALSE
    )
  }
  # check and raise error: counts must have genes as rows, as that's what will be used for subsetting
  if (is.null(dim(counts)) || is.null(rownames(counts))) {
    stop("`counts` must have gene IDs as row names.", call. = FALSE)
  }

  # Load into a private environment so saved objects do not leak to the caller.
  annotation_environment <- new.env(parent = emptyenv())
  load(annotation_file, envir = annotation_environment)
  if (
    !exists("geneListAnnot", envir = annotation_environment, inherits = FALSE)
  ) {
    stop("The annotation file does not contain `geneListAnnot`.", call. = FALSE)
  }
  gene_list_annot <- annotation_environment$geneListAnnot
  if (
    !is.data.frame(gene_list_annot) || !"Geneid" %in% names(gene_list_annot)
  ) {
    stop(
      "`geneListAnnot` must be a data frame with a `Geneid` column.",
      call. = FALSE
    )
  }
  if (anyDuplicated(gene_list_annot$Geneid)) {
    stop("`geneListAnnot` contains duplicated gene IDs.", call. = FALSE)
  }

  # subset annotation to matching genes of the counts df
  count_ids <- rownames(counts)
  annotation_rows <- match(count_ids, gene_list_annot$Geneid)
  dfAnnot <- gene_list_annot[annotation_rows, , drop = FALSE]
  dfAnnot$Geneid <- count_ids
  rownames(dfAnnot) <- count_ids

  # checks and reports the genes that were not found in the annotation
  missing_ids <- count_ids[is.na(annotation_rows)]
  if (length(missing_ids) > 0L) {
    shown_ids <- head(unique(missing_ids), 10L)
    warning(
      length(missing_ids),
      " of ",
      length(count_ids),
      " count-matrix gene IDs were not found in the annotation. ",
      "They are retained with missing annotation fields. Please check the annotation file is correct for your data. (Examples: ",
      paste(shown_ids, collapse = ", "),
      if (length(unique(missing_ids)) > length(shown_ids)) ", ...)" else ")",
      call. = FALSE
    )
  }

  return(dfAnnot)
}
