summarizeToGene.SummarizedExperiment <- function(object,
                                                 assignRanges=c("range","abundant"),
                                                 varReduce=FALSE,
                                                 skipRanges=FALSE,
                                                 ...) {

  # arguments:
  # assignRanges -
  #   "range" or "abundant", whether to return an SE
  #   with the GRanges set to the *range* of the isoforms,
  #   or the ranges of the most *abundant* isoform
  # varReduce - see ?tximport
  # skipRanges - whether to not make use of, or output, rowRanges

  assignRanges <- match.arg(assignRanges)

  # objects from importData() + updateMetadata() have no txomeInfo,
  # but may have `gene_id` in rowData: use this as tx2gene, and if
  # there are rowRanges, derive gene ranges from the transcript ranges
  useRowData <- is.null(metadata(object)$txomeInfo) &&
    "gene_id" %in% colnames(rowData(object)) &&
    !"tx2gene" %in% names(list(...))
  if (useRowData) {
    message("no `txomeInfo` in metadata: using rowData(object)$gene_id for tx2gene")
    tx2gene <- rowDataTx2Gene(object)
    if (!skipRanges && !is(object, "RangedSummarizedExperiment")) {
      message("no rowRanges: returning un-ranged gene-level SummarizedExperiment")
      skipRanges <- TRUE
    }
    if (!skipRanges) {
      g <- geneRangesFromTxps(rowRanges(object), tx2gene)
      message("gene ranges assigned by ",
              if (assignRanges == "abundant") "isoform abundance" else "total range of isoforms")
    }
  }

  # some preparation of txdb etc for working on ranges
  if (!skipRanges && !useRowData) {
    missingMetadata(object, summarize=TRUE)
    txomeInfo <- metadata(object)$txomeInfo
    txdb <- getTxDb(txomeInfo)
    message("obtaining transcript-to-gene mapping from database")
    suppressMessages({
      tx2gene <- select(txdb, keys(txdb, "TXNAME"), "GENEID", "TXNAME")
    })
    suppressWarnings({
      g <- getRanges(txdb=txdb, txomeInfo=txomeInfo, type="gene")
    })
    # need to add seqinfo for GENCODE and RefSeq
    if (all(is.na(seqlengths(g)))) {
      seqinfo(g) <- seqinfo(object)
    }
    # note here about how ranges will be assigned
    if (assignRanges == "abundant") {
      message("assignRanges='abundant': gene ranges assigned by isoform abundance
  see details at: ?summarizeToGene,SummarizedExperiment-method")
    } else {
      message("assignRanges='range': gene ranges assigned by total range of isoforms
  see details at: ?summarizeToGene,SummarizedExperiment-method")
    }
  }

  # make a txi list like tximport would output
  txi <- list(
    abundance=assays(object)[["abundance"]],
    counts=assays(object)[["counts"]],
    length=assays(object)[["length"]],
    countsFromAbundance="no"
  )

  # deal with inferential replicates, if present
  if ("infRep1" %in% assayNames(object)) {
    infReps <- list(assays(object)[grep("infRep", assayNames(object))])
    if (varReduce) {
      # split from per replicate list into per sample list
      # (this is what tximport expects for varReduce=TRUE)
      infReps <- list(splitInfReps(infReps[[1]]))
    }
    txi <- c(txi, infReps=infReps)
  } else {
    if (varReduce) stop("cannot calculate inferential variance without inferential replicates")
  }

  if (skipRanges && !useRowData) {
    txi.gene <- summarizeToGene(object=txi, varReduce=varReduce, ...)
  } else {
    txi.gene <- summarizeToGene(object=txi, tx2gene=tx2gene, varReduce=varReduce, ...)
  }
  
  # put 'counts' in front to facilitate DESeqDataSet construction
  assays <- txi.gene[c("counts","abundance","length")]
  if (varReduce) {
    assays <- c(assays, txi.gene["variance"])
  } else if ("infRep1" %in% assayNames(object)) {
    infReps <- txi.gene$infReps
    assays <- c(assays, infReps)
  }

  if (!skipRanges) {
    # here do the same check/subset but with the gene-level
    # tximport assay matrices and gene ranges
    if (useRowData) {
      # genes dropped from `g` (see geneRangesFromTxps) are dropped here
      assays <- lapply(assays, \(a) a[rownames(a) %in% names(g),,drop=FALSE])
    } else {
      assays <- checkAssays2Txps(assays, g)
    }
    
    # TODO give a warning here if there are genes in TxDb not in Salmon index?
    g <- g[rownames(assays[["counts"]])]
    
    # store txp IDS
    tx_ids <- CharacterList(split(tx2gene$TXNAME, tx2gene$GENEID))
    if (all(names(g) %in% names(tx_ids))) {
      tx_ids <- tx_ids[names(g)]
      mcols(g)$tx_ids <- tx_ids
    }
    
    # calculate duplication
    if ("hasDuplicate" %in% colnames(mcols(object))) {
      stopifnot(all(rownames(object) %in% tx2gene[,1]))
      t2g.o <- tx2gene[match(rownames(object),tx2gene[,1]),]
      has.dup.list <- LogicalList(split(mcols(object)$hasDuplicate, t2g.o$GENEID))
      mcols(g)$numDupObjects <- sum(has.dup.list)
    }
    
    # assign ranges based on most abundant isoform
    # (for the expressed genes)
    if (assignRanges == "abundant") {
      stopifnot(!is.null(rowRanges(object)))
      tpm <- assays(object)[["abundance"]]
      # transcripts without a gene in tx2gene are not used
      tpm <- tpm[rownames(tpm) %in% tx2gene[,1],,drop=FALSE]
      iso_prop <- getIsoProps(tpm=tpm, t2g=tx2gene)
      # order by the rowRanges of the outgoing object
      iso_prop <- iso_prop[names(g)]
      # remove unexpressed genes
      expressed <- !sapply(iso_prop, \(x) all(is.nan(x)))
      # compute the most abundant isoform of expressed genes
      mostAbundant <- sapply(iso_prop[expressed], \(x) names(x)[which.max(x)])
      # assign all this data to mcols(g)
      mcols(g)$isoform <- NA
      assignIdx <- names(g) %in% names(mostAbundant)
      assignNms <- names(g)[assignIdx]
      mcols(g)$isoform[assignIdx] <- mostAbundant[assignNms]
      mcols(g)$max_prop <- sapply(iso_prop, max)
      mcols(g)$iso_prop <- NumericList(iso_prop)
      # bring over new start and end positions for the subset
      # of genes that have a most abundant isoform
      txp <- rowRanges(object)
      # if addExons has been called, here we flatten
      # we could also return a GRangesList but this would be complex
      if (is(txp, "GRangesList")) {
        txp <- unlist(range(txp))
      }
      txp <- txp[mcols(g)$isoform[assignIdx]]
      # assume seqnames and strand are the same
      stopifnot(all(seqnames(g)[assignIdx] == seqnames(txp)))
      stopifnot(all(strand(g)[assignIdx] == strand(txp)))
      start(g)[assignIdx] <- start(txp)
      end(g)[assignIdx] <- end(txp)
    }
  }
    
  metadata <- metadata(object)
  # stash countsFromAbundance value
  metadata$countsFromAbundance <- txi.gene$countsFromAbundance
  metadata$level <- "gene"
  metadata$assignRanges <- assignRanges # how were ranges assigned

  if (skipRanges) {
    return(SummarizedExperiment(assays=assays, colData=colData(object),
                                metadata=metadata))
  }

  gse <- SummarizedExperiment(
    assays=assays,
    rowRanges=g,
    colData=colData(object),
    metadata=metadata
  )
  
  gse
}

#' Summarize estimated quantitites to gene-level
#'
#' Summarizes abundances, counts, lengths, (and inferential
#' replicates or variance) from transcript- to gene-level.
#' Transcript IDs are stored as a CharacterList in the \code{mcols}
#' of the output object.
#' This function operates on SummarizedExperiment objects, and
#' will automatically access the relevant TxDb (by either finding it
#' in the BiocFileCache or by building it from an ftp location).
#' This function uses the tximport package to perform summarization,
#' where a method is defined that works on simple lists.
#'
#' For objects produced by \code{importData()} and \code{updateMetadata()},
#' which have no \code{metadata(object)$txomeInfo}, the \code{gene_id}
#' column of \code{rowData(object)} is used as the transcript-to-gene
#' mapping (transcripts with \code{NA} gene are not used), unless a
#' \code{tx2gene} is provided. If the object has \code{rowRanges}
#' (\code{updateMetadata(..., ranges=TRUE)}), gene ranges are derived from
#' the transcript ranges, according to \code{assignRanges}; genes with
#' transcripts on more than one chromosome or strand are dropped, with a warning.
#' Otherwise an un-ranged SummarizedExperiment is returned.
#'
#' @param object a SummarizedExperiment produced by \code{tximeta},
#' or by \code{importData()} followed by \code{updateMetadata()}
#' @param assignRanges \code{"range"} or \code{"abundant"}, this argument
#' controls the way that the \code{rowRanges} of the output object are assigned
#' (note that this argument does not affect data aggregation at all).
#' The default is to just output the entire \code{range} of the gene,
#' i.e. the leftmost basepair to the rightmost basepair across all isoforms.
#' Alternatively, for expressed genes, one can obtain the start and end
#' of the most \code{abundant} isoform (averaging over all samples).
#' Non-expressed genes will have \code{range}-based positions.
#' For \code{abundant}, for expressed genes,
#' the name of the range-assigned \code{isoform}, \code{max_prop}
#' (maximum isoform proportion), and \code{iso_prop} (numeric values for
#' isoform proportions) are also returned in \code{mcols}
#' @param varReduce whether to reduce per-sample inferential replicates
#' information into a matrix of sample variances \code{variance} (default FALSE)
#' @param skipRanges whether to skip making use of, or outputting, rowRanges
#' (default FALSE)
#' @param ... arguments passed to \code{tximport}
#'
#' @return a SummarizedExperiment with summarized quantifications
#' and transcript IDs as a CharacterList in the \code{mcols}
#'
#' @rdname summarizeToGene
#' @docType methods
#' @aliases summarizeToGene,SummarizedExperiment-method
#' 
#' @examples
#'
#' example(tximeta)
#' gse <- summarizeToGene(se)
#'
#' @importFrom tximport summarizeToGene
#' 
#' @export
setMethod("summarizeToGene", signature(object="SummarizedExperiment"),
          summarizeToGene.SummarizedExperiment)

# tx2gene from rowData(object)$gene_id, dropping transcripts with NA gene
rowDataTx2Gene <- function(object) {
  gene <- rowData(object)$gene_id
  if (is(gene, "List")) {
    if (any(lengths(gene) > 1)) {
      stop("rowData(object)$gene_id has transcripts with more than one gene,
  provide a `tx2gene` data.frame and set `skipRanges=TRUE`")
    }
    gene <- flattenSingleValuedLists(DataFrame(gene=gene))$gene
  }
  gene <- as.character(gene)
  keep <- !is.na(gene)
  if (!any(keep)) stop("rowData(object)$gene_id is NA for all transcripts")
  if (!all(keep)) {
    message(sum(!keep), " transcripts with NA gene_id are not used")
  }
  data.frame(TXNAME=rownames(object)[keep], GENEID=gene[keep])
}

# gene ranges as the total range of transcript ranges, per gene.
# genes with transcripts on more than one chromosome or strand are dropped
geneRangesFromTxps <- function(txps, tx2gene) {
  # note: S4 dispatch of range() on GRanges/GRangesList is not reliable from
  # package code (range is a primitive with an implicit generic), so the
  # gene ranges are computed here from start/end/seqnames/strand
  txps <- txps[tx2gene$TXNAME]
  if (is(txps, "GRangesList")) {
    # if addExons has been called, use the exon extent of each transcript
    tx_start <- min(start(txps))
    tx_end <- max(end(txps))
    tx_seq <- as.character(unlist(unique(seqnames(txps))))
    tx_strand <- as.character(unlist(unique(strand(txps))))
  } else {
    tx_start <- start(txps)
    tx_end <- end(txps)
    tx_seq <- as.character(seqnames(txps))
    tx_strand <- as.character(strand(txps))
  }
  gene <- tx2gene$GENEID
  # genes must have all transcripts on a single chromosome and strand
  n_loc <- tapply(paste(tx_seq, tx_strand), gene, \(x) length(unique(x)))
  ok <- names(n_loc)[n_loc == 1]
  if (length(ok) < length(n_loc)) {
    bad <- names(n_loc)[n_loc > 1]
    warning(length(bad), " gene(s) with transcripts on more than one chromosome or strand ",
            "are dropped from the output, e.g.: ", paste(head(bad, 3), collapse=", "))
  }
  first <- match(ok, gene)
  g <- GenomicRanges::GRanges(
    seqnames=tx_seq[first],
    ranges=IRanges::IRanges(
      start=tapply(tx_start, gene, min)[ok],
      end=tapply(tx_end, gene, max)[ok]
    ),
    strand=tx_strand[first],
    seqinfo=seqinfo(txps)
  )
  names(g) <- ok
  g
}

getIsoProps <- function(tpm, t2g) {
    rownames(t2g) <- t2g[,1]
    txId <- rownames(tpm)
    stopifnot(all(txId %in% t2g[,1]))
    t2g <- t2g[txId,]
    geneId <- t2g[,2]
    tpmGene <- rowsum(tpm, geneId)
    tpmGeneExpanded <- tpmGene[match(geneId,rownames(tpmGene)),,drop=FALSE]
    isoPropMat <- tpm / tpmGeneExpanded
    isoPropMat[is.nan(isoPropMat)] <- NA
    # want to pick an isoform even if some samples have 0 expression
    split(rowMeans(isoPropMat, na.rm=TRUE), geneId)
}
