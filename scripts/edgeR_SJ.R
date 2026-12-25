# ============================================================================
# Junction-level differential usage from STAR SJ.out.tab
# Includes BOTH annotated and novel junctions, with tiered filtering.
# Cross-references with Salmon-based DTU calls from the edgeR pipeline.
# ============================================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(data.table)
  library(BiocParallel)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(rtracklayer)
})

meta <- fread("data/2026_05_28_EiaD.meta.tsv.gz")
stopifnot(all(c("sample_accession", "Age", "study_accession") %in% names(meta)))
meta[, Age := factor(Age, levels = c("adult", "fetal"))]  # adult = reference
meta[, study_accession     := factor(study_accession)]

BPPARAM <- MulticoreParam(workers = max(1L, parallel::detectCores() - 2L))

# ---- 1. Parse all SJ.out.tab in parallel -------------------------------------
# SJ.out.tab columns: chr, intron_start(1-based), intron_end, strand(0/1/2),
# motif(0=non-canonical,1=GT/AG,2=CT/AC,3=GC/AG,4=CT/GC,5=AT/AC,6=GT/AT),
# annot(0=novel,1=annotated), unique_reads, multi_reads, overhang
#
# Per-sample tiers:
#   Annotated:  motif > 0,            unique >= 4
#   Novel:      motif in 1:6,         unique >= 4, overhang >= 12, strand != 0
#   Overhang >= 12 strongly enriches for real novel splicing vs mismapping

read_sj <- function(p) {
  d <- fread(p, header = FALSE, col.names = c(
    "chr","start","end","strand","motif","annot","unique","multi","overhang"))
  d <- d[motif > 0L & unique >= 4L &
           (annot == 1L | (annot == 0L & overhang >= 12L & strand != 0L))]
  d[, strand_chr := c("*","+","-")[strand + 1L]]
  d[, jid := paste0(chr, ":", start, "-", end, ":", strand_chr)]
  d[, .(jid, annot, unique)]
}

meta$sj_path <- paste0("/Volumes/data/projects/nei/mcgaughey/EiaD_2026/STAR_align/", meta$sample_accession, "/SJ.out.tab")
sj_list <- bplapply(meta$sj_path, read_sj, BPPARAM = BPPARAM)
names(sj_list) <- meta$sample_accession

# ---- 2. Build junction x sample count matrix ---------------------------------
# Pull annotation status from the first sample that saw each junction (it's
# determined by the GTF used in alignment, so it's consistent across samples).
all_jids <- unique(unlist(lapply(sj_list, `[[`, "jid"), use.names = FALSE))
annot_dt <- rbindlist(lapply(sj_list, function(d) d[, .(jid, annot)]))
annot_dt <- unique(annot_dt, by = "jid")
setkey(annot_dt, jid)

mat <- matrix(0L, nrow = length(all_jids), ncol = nrow(meta),
              dimnames = list(all_jids, meta$sample_accession))
for (s in meta$sample_accession) {
  d <- sj_list[[s]]
  mat[d$jid, s] <- d$unique
}
rm(sj_list); gc()

annot_vec <- annot_dt[rownames(mat), annot]

# ---- 3. Tiered population-level prefilter ------------------------------------
# Annotated: >=5 unique reads in >=10% of samples (as before).
# Novel:     >=5 unique reads in >=25% of samples, AND seen in >3 studies.
#            The multi-study requirement guards against batch/single-study
#            artifacts driving spurious DJU calls.
ann_keep <- annot_vec == 1L &
  rowSums(mat >= 5L) >= 0.10 * ncol(mat)

# "Seen in a study" = >=1 sample in that study has >=3 unique reads.
# vapply returns an nrow(mat) x n_studies logical matrix.
study_seen <- vapply(
  split(seq_len(ncol(mat)), meta$study_accession),
  function(ix) rowSums(mat[, ix, drop = FALSE] >= 3L) > 0L,
  logical(nrow(mat))
)
n_studies_seen <- rowSums(study_seen)

nov_keep <- annot_vec == 0L &
  rowSums(mat >= 5L) >= 0.25 * ncol(mat) &
  n_studies_seen > 3L

keep <- ann_keep | nov_keep
mat       <- mat[keep, , drop = FALSE]
annot_vec <- annot_vec[keep]
message(sum(annot_vec == 1L), " annotated + ",
        sum(annot_vec == 0L), " novel junctions retained")

# ---- 4. Assign junctions to genes via the GTF --------------------------------
coord_dt <- data.table(jid = rownames(mat))
coord_dt[, c("chr","range","strand_chr") := tstrsplit(jid, ":", fixed = TRUE)]
coord_dt[, c("start","end") :=
           tstrsplit(range, "-", fixed = TRUE, type.convert = TRUE)]
jgr <- GRanges(coord_dt$chr,
               IRanges(coord_dt$start, coord_dt$end),
               strand = coord_dt$strand_chr)
mcols(jgr)$jid   <- coord_dt$jid
mcols(jgr)$annot <- annot_vec

txdb <- makeTxDbFromGFF("/Volumes/data/genomes/GRCh38/gencode.v47.annotation.gtf.gz", format = "gtf")
gns  <- genes(txdb, single.strand.genes.only = TRUE)

# TxDb doesn't carry gene_name, so pull it from the GTF directly.
# Falls back to gene_id when gene_name is missing/empty (some non-coding genes,
# or non-Ensembl GTFs that lack the attribute entirely).
gtf_genes <- import("/Volumes/data/genomes/GRCh38/gencode.v47.annotation.gtf.gz", feature.type = "gene")
if (!"gene_name" %in% names(mcols(gtf_genes))) {
  warning("GTF has no gene_name attribute; SYMBOL will equal GENEID")
  symbol_vec <- gtf_genes$gene_id
} else {
  symbol_vec <- ifelse(is.na(gtf_genes$gene_name) | gtf_genes$gene_name == "",
                       gtf_genes$gene_id, gtf_genes$gene_name)
}
gene_symbol <- setNames(symbol_vec, gtf_genes$gene_id)
rm(gtf_genes)

# Junction-in-gene = intron lies within a gene body, on the same strand.
# Novel junctions outside any annotated gene (potential novel transcripts) and
# junctions spanning multiple genes (potential readthroughs) are excluded here.
ov <- findOverlaps(jgr, gns, type = "within", ignore.strand = FALSE)
n_hits <- tabulate(queryHits(ov), nbins = length(jgr))
ov <- ov[n_hits[queryHits(ov)] == 1L]

j2g <- data.table(jid    = mcols(jgr)$jid[queryHits(ov)],
                  annot  = mcols(jgr)$annot[queryHits(ov)],
                  GENEID = names(gns)[subjectHits(ov)])
setkey(j2g, jid)

keep_genes <- names(table(j2g$GENEID))[table(j2g$GENEID) >= 2L]
j2g <- j2g[GENEID %in% keep_genes]
mat <- mat[j2g$jid, , drop = FALSE]

n_novel_per_gene <- j2g[, .(n_novel = sum(annot == 0L),
                            n_total = .N), by = GENEID]
message(nrow(mat), " junctions across ",
        nrow(n_novel_per_gene), " multi-junction genes (",
        sum(j2g$annot == 0L), " junctions novel)")

# ---- 5. edgeR DJU on junctions -----------------------------------------------
yj <- DGEList(
  counts  = mat,
  samples = meta,
  genes   = data.frame(JID     = rownames(mat),
                       GENEID  = j2g$GENEID,
                       ANNOT   = j2g$annot,    # 1=annotated, 0=novel
                       row.names = rownames(mat),
                       stringsAsFactors = FALSE)
)
yj <- yj[filterByExpr(yj, group = meta$Age), , keep.lib.sizes = FALSE]
yj <- normLibSizes(yj)
yj <- estimateDisp(yj, design)
fit_j <- glmQLFit(yj, design, robust = TRUE)

sp_j     <- diffSpliceDGE(fit_j, coef = coef_of_interest,
                          geneid = "GENEID", exonid = "JID")
gene_dju <- topSpliceDGE(sp_j, test = "Simes", number = Inf)   # 1 row/gene
junc_dju <- topSpliceDGE(sp_j, test = "exon",  number = Inf)   # 1 row/jct

# Attach novel-junction context to gene-level results so you can tell which
# DJU calls are driven by novel splicing (i.e. genes Salmon can't see).
junc_dju_dt <- as.data.table(junc_dju)
gene_novel_summary <- junc_dju_dt[, .(
  n_jct_tested  = .N,
  n_novel       = sum(ANNOT == 0L),
  n_novel_sig   = sum(ANNOT == 0L & FDR < 0.05),
  n_annot_sig   = sum(ANNOT == 1L & FDR < 0.05),
  min_FDR_novel = suppressWarnings(min(FDR[ANNOT == 0L], na.rm = TRUE)),
  min_FDR_annot = suppressWarnings(min(FDR[ANNOT == 1L], na.rm = TRUE))
), by = GENEID]
gene_novel_summary[is.infinite(min_FDR_novel), min_FDR_novel := NA_real_]
gene_novel_summary[is.infinite(min_FDR_annot), min_FDR_annot := NA_real_]

gene_dju <- merge(gene_dju, gene_novel_summary, by = "GENEID",
                  all.x = TRUE, sort = FALSE)
gene_dju$novel_driven <- with(gene_dju,
                              FDR < 0.05 & !is.na(min_FDR_novel) & min_FDR_novel < 0.05 &
                                (is.na(min_FDR_annot) | min_FDR_novel < min_FDR_annot))

# Attach gene symbols to all gene-level / junction-level outputs.
gene_dju$SYMBOL <- gene_symbol[gene_dju$GENEID]
junc_dju$SYMBOL <- gene_symbol[junc_dju$GENEID]
# Move SYMBOL up front for readability.
gene_dju <- gene_dju[, c("GENEID","SYMBOL",
                         setdiff(names(gene_dju), c("GENEID","SYMBOL")))]
junc_dju <- junc_dju[, c("JID","GENEID","SYMBOL",
                         setdiff(names(junc_dju), c("JID","GENEID","SYMBOL")))]

fwrite(gene_dju, "results/dju_gene_simes.tsv", sep = "\t")
fwrite(junc_dju, "results/dju_junction.tsv",   sep = "\t")

# ---- 6. Cross-reference Salmon DTU with junction DJU -------------------------
salmon_sig <- gene_dtu$GENEID[gene_dtu$FDR < 0.05]
junc_sig   <- gene_dju$GENEID[gene_dju$FDR < 0.05]

cross <- merge(
  gene_dtu[, c("GENEID","NExons","P.Value","FDR")],
  gene_dju[,      c("GENEID","SYMBOL","NExons","P.Value","FDR",
                    "n_novel","n_novel_sig","novel_driven")],
  by = "GENEID", suffixes = c(".salmon",".junc"), all = TRUE
)
# Fill SYMBOL for genes only present in the Salmon-side table.
cross$SYMBOL <- ifelse(is.na(cross$SYMBOL),
                       gene_symbol[cross$GENEID], cross$SYMBOL)
cross <- cross[, c("GENEID","SYMBOL",
                   setdiff(names(cross), c("GENEID","SYMBOL")))]
cross[, corroborated := !is.na(FDR.salmon) & !is.na(FDR.junc) &
        FDR.salmon < 0.05 & FDR.junc < 0.05]
cross[, novel_only   := is.na(FDR.salmon) & !is.na(FDR.junc) &
        FDR.junc < 0.05 & novel_driven]
fwrite(cross, "results/dtu_vs_dju_cross.tsv", sep = "\t")

message("Salmon DTU genes (FDR<0.05):       ", length(salmon_sig))
message("Junction DJU genes (FDR<0.05):     ", length(junc_sig))
message("Corroborated (both):               ",
        sum(cross$corroborated, na.rm = TRUE))
message("Novel-junction-driven DJU genes:   ",
        sum(cross$novel_only, na.rm = TRUE))

# ---- 7. Diagnostic-junction check (unchanged) --------------------------------
introns_by_tx <- intronsByTranscript(txdb, use.names = TRUE)

diagnostic_check <- function(txname) {
  gid <- y$genes$GENEID[match(txname, y$genes$TXNAME)]
  tx_in_gene <- y$genes$TXNAME[y$genes$GENEID == gid]
  if (!txname %in% names(introns_by_tx)) return(NULL)
  
  my_introns    <- introns_by_tx[[txname]]
  other_introns <- unlist(introns_by_tx[setdiff(tx_in_gene, txname)])
  hits <- countOverlaps(my_introns, other_introns, type = "equal")
  diag_gr <- my_introns[hits <= 1L]
  if (!length(diag_gr)) return(NULL)
  
  diag_jids <- paste0(seqnames(diag_gr), ":",
                      start(diag_gr), "-", end(diag_gr), ":",
                      as.character(strand(diag_gr)))
  junc_dju[junc_dju$JID %in% diag_jids,
           c("JID","GENEID","ANNOT","logFC","P.Value","FDR")]
}

saveRDS(sp_j, "results/diffspliceDGE_junctions.rds")