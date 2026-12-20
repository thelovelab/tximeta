context("mixed reference")
test_that("importing oarfish with mixed reference works as expected", {

  dir <- system.file("extdata/oarfish", package="tximportData")
  names <- paste0("rep", 2:4)
  files <- file.path(dir, paste0("sgnex_h9_", names, ".quant.gz"))
  coldata <- data.frame(files, names)

  # setting: user has run oarfish with, e.g. 
  # --annotated gencode.v48.transcripts.fa.gz 
  # --novel novel.fa.gz

  # skipMeta: we get back the quantification counts but no metadata
  se0 <- tximeta(coldata, type="oarfish", skipMeta=TRUE)

  # the GENCODE v48 GTF is no longer in tximportData (>= 1.41.1), so build
  # a dummy GRanges for the annotated transcripts using the `|`-delimited
  # metadata in the transcript names (IDs and lengths are real, locations are not)
  library(GenomicRanges)
  tnames <- read.delim(files[1])$tname
  tnames <- tnames[grepl("|", tnames, fixed=TRUE)]
  info <- do.call(rbind, strsplit(tnames, "|", fixed=TRUE))
  annotated_gr <- GRanges(
    seqnames = "chrUn",
    ranges = IRanges(start=1, width=as.integer(info[,7])),
    tx_name = info[,1],
    gene_id = info[,2],
    gene_name = info[,6],
    tx_type = info[,8]
  )
  names(annotated_gr) <- annotated_gr$tx_name
  makeLinkedTxpData(
    digest = "6fc626c828b7a342ab0c6ff753055761989bf0e2306370e8766fedf45ad3adb3",
    digestType = "sha256",
    indexName = "gencode.v48",
    txpData = annotated_gr,
    source = "LocalGENCODE",
    organism = "Homo sapiens",
    release = "48",
    genome = "GRCh38"
  )

  # define novel set so we can add metadata
  novel <- data.frame(
    seqnames = paste0("chr", rep(1:22, each=500)),
    start = 1e6 + 1 + 0:499 * 1000,
    end = 1e6 + 1 + 0:499 * 1000 + 1000 - 1,
    strand = "+",
    tx_name = paste0("novel", 1:(22*500)),
    gene_id = paste0("novel_gene", rep(1:(22*10), each=50)),
    type = "protein_coding"
  )
  novel_gr <- as(novel, "GRanges")
  names(novel_gr) <- novel$tx_name
  seqlevels(novel_gr) <- c(seqlevels(novel_gr), seqlevels(annotated_gr))

  # importData for mixed references: first step returns an un-ranged SE
  se_mix <- importData(coldata, type="oarfish")
  
  # shows the indices and their digests
  inspectDigests(se_mix)
  # show full digest
  inspectDigests(se_mix, fullDigest=TRUE)
  # this is slower, requires loading the TxDb and ranges...
  inspectDigests(se_mix, count=TRUE)

  # populate what transcript metadata we can find:
  se_update <- updateMetadata(se_mix)
  mcols(se_update)
  expect_equal(nrow(se_update), nrow(se0))
  expect_equal(sum(mcols(se_update)$index == "annotated", na.rm=TRUE), nrow(info))

  # 22 chr x 500 txps per chrom = 11000 novel txps
  # (these may have metadata if linkedTxpData below was run in a previous session)
  not_in_annotated <- rownames(se_update)[!mcols(se_update)$index %in% "annotated"]
  expect_equal(length(not_in_annotated), 11000L)
  expect_true(all(grepl("novel", not_in_annotated)))

  # `prefer` is respected: linkedTxpData first, even if a linkedTxome
  # for this digest exists in the BFC from a previous session
  prefer <- c("txpdata","txome","precomputed")
  expect_true(inspectDigests(se_mix, prefer=prefer)$linkedTxpData[1])
  se_update <- updateMetadata(se_mix, prefer=prefer)
  # `gene_name` is only in the linkedTxpData, not the TxDb
  expect_equal(mcols(se_update)["ENST00000832824.1", "gene_name"], "DDX11L16")
  # character columns are NA (not "NA") where there is no metadata
  expect_equal(sum(is.na(mcols(se_update)$gene_name)), 11000L)
  expect_error(updateMetadata(se_mix, prefer="foo"))

  # can add ranges, but that requires subsetting to a smaller object 
  # as we can't have a mix of ranges + no-range-data rows
  se_update_w_ranges <- updateMetadata(se_mix, ranges=TRUE)
  mcols(se_update_w_ranges)

  # the user then can add metadata via:
  # linkedTxome() / linkedTxpData() -- they can go do this
  # GRanges or data.frame-like thing
  se_update <- updateMetadata(se_mix, txpData=novel[,-(1:4)])
  mcols(se_update)
  table(mcols(se_update)$index)

  se_update_w_ranges <- updateMetadata(se_mix, txpData=novel_gr, ranges=TRUE)
  mcols(se_update_w_ranges)
  table(mcols(se_update_w_ranges)$index)

  library(BiocFileCache)
  bfc <- BiocFileCache(getBFCLoc())
  bfcinfo(bfc)

  # try out makeLinkedTxpData
  makeLinkedTxpData(
    digest = "43158f2c8e88e3acd77c22aee557625a6f1b6a5038cfc7deb5e64903892d8070",
    digestType = "sha256",
    indexName = "my_novel_txps",
    txpData = novel_gr,
    source = "novel", organism="Homo sapiens", 
    release="v1", genome="GRCh38"
  )

  inspectDigests(se_mix)

  inspectDigests(se_mix, count=TRUE)

})

test_that("mergeTxpDataIntoRowData() works with list-types from S4Vectors", {

  # mergeTxpDataIntoRowData() adds missing columns and fills in data for updating rowData
  # initializing list-type vectors from S4Vectors with NA is tested here

  library(S4Vectors)
  rowdata <- DataFrame(test=1:4, row.names=letters[1:4])
  txpDataToAdd <- DataFrame(
    foo=11:12,
    row.names=letters[2:3]
  )
  out <- mergeTxpDataIntoRowData(
    rowdata, txpDataToAdd,
    matches=c("b","c"), indexName="foobar"
  )
  out
  expect_equal(out$foo, c(NA,11,12,NA))

  # again, with list-like vector, `charlist`
  txpDataToAdd2 <- DataFrame(
    charlist = CharacterList("a","c","d"),
    row.names=letters[c(1,3,4)]
  )
  out2 <- mergeTxpDataIntoRowData(
    out, txpDataToAdd2,
    matches=c("a","c","d"), indexName="foobar"
  )
  expect_equal(out2$charlist, CharacterList("a",NA,"c","d"))

  # again, with character and factor vectors (should be NA, not "NA")
  txpDataToAdd3 <- DataFrame(
    char = c("x","y"),
    fac = factor(c("x","y")),
    row.names=letters[2:3]
  )
  out3 <- mergeTxpDataIntoRowData(
    out2, txpDataToAdd3,
    matches=c("b","c"), indexName="foobar"
  )
  expect_identical(out3$char, c(NA,"x","y",NA))
  expect_identical(out3$fac, factor(c(NA,"x","y",NA)))

})

### offline tests of updateMetadata() / summarizeToGene() on importData()-like SE ###

# a small SE shaped like importData() output, with the given annotated/novel digests
makeMixedSE <- function(txps, annotated=strrep("a", 64), novel=strrep("b", 64)) {
  d <- list(
    annotated_transcripts_digest=list(sha256_digests=list(sha256_seqs=annotated)),
    novel_transcripts_digest=list(sha256_digests=list(sha256_seqs=novel))
  )
  digest <- matrix(d, ncol=1, dimnames=list(names(d), "s1"))
  n <- length(txps)
  cts <- matrix(c(seq_len(n), 2 * seq_len(n)), ncol=2,
                dimnames=list(txps, c("s1","s2")))
  len <- matrix(1000, n, 2, dimnames=dimnames(cts))
  abund <- t(t(cts / len) / colSums(cts / len)) * 1e6
  SummarizedExperiment::SummarizedExperiment(
    assays=list(counts=cts, abundance=abund, length=len),
    metadata=list(quantInfo=list(digest=digest))
  )
}

# a tiny GENCODE-style GTF: 2 genes, 3 transcripts
writeTinyGTF <- function(file) {
  attr <- function(g, t=NULL) {
    paste0('gene_id "', g, '";',
           if (!is.null(t)) paste0(' transcript_id "', t, '";'))
  }
  lines <- c(
    paste("chr1","HAVANA","gene","1000","3000",".","+",".",attr("ENSG01.1"), sep="\t"),
    paste("chr1","HAVANA","transcript","1000","2000",".","+",".",attr("ENSG01.1","ENST01.1"), sep="\t"),
    paste("chr1","HAVANA","exon","1000","2000",".","+",".",attr("ENSG01.1","ENST01.1"), sep="\t"),
    paste("chr1","HAVANA","transcript","1500","3000",".","+",".",attr("ENSG01.1","ENST02.1"), sep="\t"),
    paste("chr1","HAVANA","exon","1500","3000",".","+",".",attr("ENSG01.1","ENST02.1"), sep="\t"),
    paste("chr2","HAVANA","gene","5000","6000",".","-",".",attr("ENSG02.1"), sep="\t"),
    paste("chr2","HAVANA","transcript","5000","6000",".","-",".",attr("ENSG02.1","ENST03.1"), sep="\t"),
    paste("chr2","HAVANA","exon","5000","6000",".","-",".",attr("ENSG02.1","ENST03.1"), sep="\t")
  )
  writeLines(lines, file)
}

test_that("updateMetadata() works when the first index has no match", {

  bfcloc <- tempfile("bfc")
  dir.create(bfcloc)
  local_mocked_bindings(getBFCLoc = function() bfcloc)

  library(GenomicRanges)
  se <- makeMixedSE(paste0("t", 1:4))

  # neither digest is recognized, no txpData: SE returned unchanged
  expect_message(out <- updateMetadata(se), "annotated: no transcript metadata found")
  expect_equal(ncol(rowData(out)), 0L)
  # only one message per unrecognized index
  msgs <- capture_messages(updateMetadata(se))
  expect_false(any(grepl("no matching transcripts", msgs)))

  # txpData is used even though annotated/novel have no match
  gr <- GRanges("chr1", IRanges(c(1, 101, 201), width=50),
                gene_id=c("g1","g1","g2"))
  names(gr) <- paste0("t", 1:3)
  out <- updateMetadata(se, txpData=gr)
  expect_equal(rowData(out)$gene_id, c("g1","g1","g2",NA))
  expect_equal(rowData(out)$index, c("user","user","user",NA))

  out <- updateMetadata(se, txpData=gr, ranges=TRUE)
  expect_s4_class(out, "RangedSummarizedExperiment")
  expect_equal(rownames(out), paste0("t", 1:3))

})

test_that("updateMetadata() returns atomic gene_id from a TxDb-based match", {

  bfcloc <- tempfile("bfc")
  dir.create(bfcloc)
  local_mocked_bindings(getBFCLoc = function() bfcloc)

  gtf <- file.path(bfcloc, "tiny.gtf")
  writeTinyGTF(gtf)
  digest <- strrep("c", 64)
  suppressMessages(makeLinkedTxome(
    digest=digest, indexName="tiny", source="LocalGENCODE",
    organism="Homo sapiens", release="1", genome="GRCh38",
    fasta="tiny.fa", gtf=gtf, write=FALSE
  ))

  se <- makeMixedSE(c("ENST01.1","ENST02.1","ENST03.1","novel1"), annotated=digest)
  # (txdbmaker warns that the tiny GTF has no genome version)
  out <- suppressWarnings(suppressMessages(updateMetadata(se)))
  # TxDb gives gene_id as CharacterList, updateMetadata() flattens it
  expect_type(rowData(out)$gene_id, "character")
  expect_equal(rowData(out)$gene_id, c("ENSG01.1","ENSG01.1","ENSG02.1",NA))
  expect_equal(rowData(out)$index, c("annotated","annotated","annotated",NA))

  # natural next step: tx2gene from rowData
  t2g <- data.frame(tx=rownames(out), gene=rowData(out)$gene_id)
  expect_equal(colnames(t2g), c("tx","gene"))

})

test_that("flattenSingleValuedLists() only flattens single-valued List columns", {

  library(S4Vectors)
  df <- DataFrame(
    a = CharacterList("x", character(0), "y"),
    b = CharacterList("x", c("y","z"), "w"),
    c = 1:3
  )
  out <- flattenSingleValuedLists(df)
  expect_identical(out$a, c("x", NA, "y"))
  expect_s4_class(out$b, "CharacterList")
  expect_identical(out$c, 1:3)

})

test_that("summarizeToGene() works on updateMetadata() output via rowData gene_id", {

  bfcloc <- tempfile("bfc")
  dir.create(bfcloc)
  local_mocked_bindings(getBFCLoc = function() bfcloc)

  library(GenomicRanges)
  se <- makeMixedSE(paste0("t", 1:5))
  gr <- GRanges(
    c("chr1","chr1","chr2","chr1","chr3"),
    IRanges(c(100, 500, 100, 2000, 100), width=c(200, 1000, 50, 100, 10)),
    strand=c("+","+","-","+","+"),
    gene_id=c("gB","gB","gA","gC",NA)
  )
  names(gr) <- paste0("t", 1:5)

  # un-ranged: gene_id from rowData used as tx2gene
  r <- suppressMessages(updateMetadata(se, txpData=gr))
  g <- suppressMessages(summarizeToGene(r))
  expect_equal(rownames(g), c("gA","gB","gC"))  # sorted, as rowsum
  expect_equal(unname(assay(g, "counts")[,1]), c(3, 1 + 2, 4))
  expect_false(is(g, "RangedSummarizedExperiment"))
  # also with skipRanges=TRUE and no tx2gene
  g2 <- suppressMessages(summarizeToGene(r, skipRanges=TRUE))
  expect_equal(assay(g2, "counts"), assay(g, "counts"))

  # equal to tximport with an explicit tx2gene
  t2g <- data.frame(tx=rownames(r), gene=rowData(r)$gene_id)
  t2g <- t2g[!is.na(t2g$gene),]
  g3 <- suppressMessages(summarizeToGene(r, skipRanges=TRUE, tx2gene=t2g))
  expect_equal(assay(g3, "counts"), assay(g, "counts"))
  expect_equal(assay(g3, "length"), assay(g, "length"))

  # ranged: gene ranges are the total range of the transcripts
  r <- suppressMessages(updateMetadata(se, txpData=gr, ranges=TRUE))
  g <- suppressMessages(summarizeToGene(r))
  expect_s4_class(g, "RangedSummarizedExperiment")
  expect_equal(names(rowRanges(g)), c("gA","gB","gC"))
  expect_equal(start(rowRanges(g)), c(100, 100, 2000))
  expect_equal(end(rowRanges(g)), c(149, 1499, 2099))
  expect_equal(as.character(strand(rowRanges(g))), c("-","+","+"))
  expect_equal(mcols(g)$tx_ids, CharacterList(gA="t3", gB=c("t1","t2"), gC="t4"))

  # abundant: gene ranges from the most abundant isoform (t2 > t1)
  g <- suppressMessages(summarizeToGene(r, assignRanges="abundant"))
  expect_equal(start(rowRanges(g)["gB"]), 500)
  expect_equal(mcols(g)["gB","isoform"], "t2")

  # a gene spanning two chromosomes is dropped from the ranged output
  gr2 <- gr
  gene_id <- mcols(gr2)$gene_id
  gene_id[3] <- "gB"
  mcols(gr2)$gene_id <- gene_id
  r <- suppressMessages(updateMetadata(se, txpData=gr2, ranges=TRUE))
  expect_warning(
    g <- suppressMessages(summarizeToGene(r)),
    "more than one chromosome or strand"
  )
  expect_equal(rownames(g), "gC")

  # no txomeInfo and no gene_id: informative error
  expect_error(summarizeToGene(se), "gene_id")

})

test_that("geneRangesFromTxps() works on GRanges and GRangesList (addExons)", {

  library(GenomicRanges)
  t2g <- data.frame(TXNAME=c("t1","t2","t3"), GENEID=c("g1","g1","g2"))
  grl <- GRangesList(
    t1=GRanges("chr1", IRanges(c(100,300), width=50), strand="+"),
    t2=GRanges("chr1", IRanges(c(500,900), width=50), strand="+"),
    t3=GRanges("chr2", IRanges(10, width=5), strand="-")
  )
  g <- geneRangesFromTxps(grl, t2g)
  expect_equal(names(g), c("g1","g2"))
  expect_equal(start(g), c(100, 10))
  expect_equal(end(g), c(949, 14))
  # same result from the flattened transcript ranges
  gr <- GRanges(c("chr1","chr1","chr2"), IRanges(c(100,500,10), c(349,949,14)),
                strand=c("+","+","-"))
  names(gr) <- c("t1","t2","t3")
  expect_equal(geneRangesFromTxps(gr, t2g), g)

})
