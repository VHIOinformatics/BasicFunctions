#' Create a reusable annotation file from a GTF
#'
#' Creates one annotation row per gene represented in the GTF, so the result
#' can be reused with different count matrices from the same annotation.
#'
#' @param gtf Path to the GTF file used for alignment.
#' @param genome Genome and annotation version label, for example "mm10" or
#'   "GRCh38_GENCODE_vXX".
#' @param counts Raw count matrix. DEPRACATED. Retained for compatibility; the full GTF is
#'   now used to build the annotation, rather than only the matrix row names.
#' @param annotDir Directory where annotation files are stored. If `gtf` is
#'   missing, GTF files in this directory (including subdirectories) are listed.
#'
#' @return Saves `geneGTF.[genome].Annot.RData` containing `geneListAnnot`
#'   with columns Geneid, GeneName, Chr, Start, End, Strand, and Length, plus
#'   `annotation_metadata` with the creation time and source GTF details.
#' @seealso [getAnnot()]
#' @export makeAnnot

makeAnnot <- function(gtf, genome, counts = NULL, annotDir) {
  # checking gtf
  message("GTF path: ", gtf)
  if (
    !is.character(gtf) ||
      length(gtf) != 1L ||
      is.na(gtf) ||
      !nzchar(gtf) ||
      !file.exists(gtf)
  ) {
    message(
      "Use `listAnnot(annotDir)` to see available GTF and already created annotation files."
    )
    stop("The supplied `gtf` path does not exist.", call. = FALSE)
  }

  # checking genome, will not work if it already exists
  genome_dir <- file.path(annotDir, genome)
  output <- file.path(genome_dir, paste0("geneGTF.", genome, ".Annot.RData"))
  if (file.exists(output)) {
    stop(
      "An annotation file for ",
      genome,
      " already exists at ",
      output,
      ". Use `getAnnot()` to load it. You can also check all available annotation files using `listAnnot()`.",
      call. = FALSE
    )
  }

  if (
    !dir.exists(genome_dir) &&
      !dir.create(genome_dir, recursive = TRUE, showWarnings = FALSE)
  ) {
    stop("Could not create annotation directory: ", genome_dir, call. = FALSE)
  }

  message("Reading GTF file...")
  # Read only fields used below; keep the GTF attributes in one column.
  gtf_data <- utils::read.table(
    gtf,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "#",
    fill = TRUE,
    colClasses = c(
      "character",
      "NULL",
      "character",
      "integer",
      "integer",
      "NULL",
      "character",
      "NULL",
      "character"
    ),
    stringsAsFactors = FALSE
  )
  if (ncol(gtf_data) != 6L) {
    stop(
      "The GTF file does not have the expected nine-column structure.",
      call. = FALSE
    )
  }
  names(gtf_data) <- c("Chr", "Feature", "Start", "End", "Strand", "Attributes")
  gtf_data$Geneid <- stringr::str_match(
    gtf_data$Attributes,
    'gene_id "([^"]+)"'
  )[, 2]
  gtf_data$GeneName <- stringr::str_match(
    gtf_data$Attributes,
    'gene_name "([^"]+)"'
  )[, 2]

  columns <- c("Geneid", "GeneName", "Chr", "Start", "End", "Strand")

  # checks first if there are any gene rows, then if there are any exon rows, and finally if there are any gene or exon rows. If none of these exist, it stops the function and returns an error message
  gene_rows <- gtf_data[
    gtf_data$Feature == "gene" & !is.na(gtf_data$Geneid),
    columns,
    drop = FALSE
  ]
  gene_rows <- gene_rows[!duplicated(gene_rows$Geneid), , drop = FALSE]

  exon_rows <- gtf_data[
    gtf_data$Feature == "exon" & !is.na(gtf_data$Geneid),
    columns,
    drop = FALSE
  ]
  if (nrow(exon_rows) == 0L && nrow(gene_rows) == 0L) {
    stop("No gene IDs found in GTF gene or exon records.", call. = FALSE)
  }

  # Before: scan all exon rows once per count-matrix gene.
  # Now: make one coordinate row per exon gene, then fill missing gene rows.
  exon_gene_rows <- if (nrow(exon_rows) > 0L) {
    do.call(
      rbind,
      lapply(
        split(exon_rows, exon_rows$Geneid),
        function(exons) {
          data.frame(
            Geneid = exons$Geneid[1],
            GeneName = exons$GeneName[1],
            Chr = exons$Chr[1],
            Start = min(exons$Start),
            End = max(exons$End),
            Strand = exons$Strand[1],
            stringsAsFactors = FALSE
          )
        }
      )
    )
  } else {
    gene_rows[FALSE, , drop = FALSE]
  }

  missing_gene_rows <- !exon_gene_rows$Geneid %in% gene_rows$Geneid
  gene_rows <- rbind(
    gene_rows,
    exon_gene_rows[missing_gene_rows, , drop = FALSE]
  )

  geneListAnnot <- gene_rows[order(gene_rows$Geneid), , drop = FALSE]
  # Keep the previous Length convention: genomic span (End - Start).
  geneListAnnot$Length <- geneListAnnot$End - geneListAnnot$Start
  rownames(geneListAnnot) <- geneListAnnot$Geneid

  # saves also the metadata of when, who and from which GTF the annotation was created, to be able to track the provenance of the annotation file
  annotation_metadata <- list(
    created_at = Sys.time(),
    created_by = Sys.info()[["user"]],
    genome = genome,
    gtf_path = normalizePath(gtf)
  )

  save(geneListAnnot, annotation_metadata, file = output)
  message("Annotation file for ", genome, " was created and saved at: ", output)
  invisible(output)
}


#' List saved annotations and available GTF files
#'
#' Searches an annotation directory and its subdirectories for annotation
#' files created by [makeAnnot()] and GTF files available for creating with [makeAnnot()].
#'
#' @param annotDir Existing directory to search recursively.
#'
#' @return A list with `annotations`, a data frame of genome labels and
#'   annotation file paths, and `gtfs`, a character vector of GTF file paths.
#' @export
listAnnot <- function(annotDir) {
  if (
    !is.character(annotDir) ||
      length(annotDir) != 1L ||
      is.na(annotDir) ||
      !nzchar(annotDir) ||
      !dir.exists(annotDir)
  ) {
    stop("`annotDir` must be a path to an existing directory.", call. = FALSE)
  }

  annotation_files <- list.files(
    annotDir,
    pattern = "^geneGTF\\..+\\.Annot\\.RData$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  gtf_files <- list.files(
    annotDir,
    pattern = "\\.(gtf|gtf\\.gz)$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  annotations <- data.frame(
    genome = sub(
      "^geneGTF\\.(.+)\\.Annot\\.RData$",
      "\\1",
      basename(annotation_files),
      ignore.case = TRUE
    ),
    file = annotation_files,
    stringsAsFactors = FALSE
  )

  if (nrow(annotations) == 0L) {
    message("No saved annotation files found under: ", annotDir)
  } else {
    message(
      "\n--Saved annotation files found:\n",
      paste(annotations$file, collapse = "\n")
    )
  }

  if (length(gtf_files) == 0L) {
    message("No GTF files found under: ", annotDir)
  } else {
    message(
      "\n--GTF files found:\n",
      paste(gtf_files, collapse = "\n")
    )
  }

  list(annotations = annotations, gtfs = gtf_files)
}
