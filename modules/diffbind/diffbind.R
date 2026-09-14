library(DiffBind)

printErr <- function(e) {
	cat("An error occured: ", conditionMessage(e), "\n")
	NA
	}

printWarn <- function(e) {
	cat("An error occured: ", conditionMessage(e), "\n")
	NA
	}


# load samplesheet, create a DBA object
DBA <- dba(sampleSheet=samplesheet)


# 6 Samples, 55973 sites in matrix (120820 total):
#   ID   Tissue Factor             Condition Replicate Intervals
# 1  1      cmc  GENEA CMC_GENEA_KO_cloneB10         1     42437
# 2  2      cmc  GENEA CMC_GENEA_KO_cloneB10         2     40629
# 3  3      cmc  GENEA CMC_GENEA_KO_cloneB10         3     76030
# 4  4 cell0001   ctrl           cell0001_wt         1     40319
# 5  5 cell0001   ctrl           cell0001_wt         2     53072
# 6  6 cell0001   ctrl           cell0001_wt         3     51598
DBA

#  logical indicating if counting and analysis operations should be run in parallel using multicore by default.
DBA$config$RunParallel <- parallel

#  number of cores to use when performing multi-core parallel processing.
DBA$config$cores <- cpus


png(paste(prefix,".OccupancyAnalysis_mqc.png",sep=""),width= 840, height = 840)
plot(DBA,
	main="OccupancyAnalysis",
	cexRow = 1.4,
	cexCol = 1.4
	)
dev.off()

## counts reads in binding site intervals.
DBA <- dba.count(DBA , bParallel= parallel)

# 6 Samples, 55771 sites in matrix:
#   ID   Tissue Factor             Condition Replicate    Reads FRiP
# 1  1      cmc  GENEA CMC_GENEA_KO_cloneB10         1 29903537 0.08
# 2  2      cmc  GENEA CMC_GENEA_KO_cloneB10         2 34331702 0.08
# 3  3      cmc  GENEA CMC_GENEA_KO_cloneB10         3 31332601 0.11
# 4  4 cell0001   ctrl           cell0001_wt         1 19479803 0.12
# 5  5 cell0001   ctrl           cell0001_wt         2 50157160 0.07
# 6  6 cell0001   ctrl           cell0001_wt         3 54931914 0.09
DBA

png(paste(prefix,".ClusteringAffinity_mqc.png",sep=""),width= 840, height = 840)
plot(DBA,
	main="ClusteringAffinity",
	cexRow = 1.4,
	cexCol = 1.4
	)
dev.off()


tryCatch({
    png(paste(prefix,".pca_condition_mqc.png",sep=""), width= 840, height = 840)
    dba.plotPCA(DBA,
        attributes=DBA_CONDITION,
        title="Condition"
        )
    dev.off()
    },error = printErr, warning = printWarn)


DBA <- dba.normalize(DBA)

# 6 Samples, 55771 sites in matrix:
#   ID   Tissue Factor             Condition Replicate    Reads FRiP
# 1  1      cmc  GENEA CMC_GENEA_KO_cloneB10         1 29903537 0.08
# 2  2      cmc  GENEA CMC_GENEA_KO_cloneB10         2 34331702 0.08
# 3  3      cmc  GENEA CMC_GENEA_KO_cloneB10         3 31332601 0.11
# 4  4 cell0001   ctrl           cell0001_wt         1 19479803 0.12
# 5  5 cell0001   ctrl           cell0001_wt         2 50157160 0.07
# 6  6 cell0001   ctrl           cell0001_wt         3 54931914 0.09
DBA


DBA <- dba.contrast(DBA , categories = DBA_CONDITION, minMembers=2)

# 6 Samples, 55771 sites in matrix:
#   ID   Tissue Factor             Condition Replicate    Reads FRiP
# 1  1      cmc  GENEA CMC_GENEA_KO_cloneB10         1 29903537 0.08
# 2  2      cmc  GENEA CMC_GENEA_KO_cloneB10         2 34331702 0.08
# 3  3      cmc  GENEA CMC_GENEA_KO_cloneB10         3 31332601 0.11
# 4  4 cell0001   ctrl           cell0001_wt         1 19479803 0.12
# 5  5 cell0001   ctrl           cell0001_wt         2 50157160 0.07
# 6  6 cell0001   ctrl           cell0001_wt         3 54931914 0.09

# Design: [~Condition] | 1 Contrast:
#      Factor       Group Samples                Group2 Samples2
# 1 Condition cell0001_wt       3 CMC_GENEA_KO_cloneB10        3

DBA

df <- dba.show(DBA, bContrasts = TRUE)

if(!is.null(df)) {
	head(df)
	write.table(df,file= paste(prefix,".show.tsv",sep=""), quote=F, row.names=F, col.names=T, sep="\t")
	}

DBA <- dba.analyze(DBA , method=c(DBA_DESEQ2))
# Applying Blacklist/Greylists...
# Loading required namespace: GenomeInfoDb
# Genome detected: Hsapiens.UCSC.hg38
# Applying blacklist...
# Removed: 7 of 55771 intervals.
# Re-normalizing...
# Removed 7 (of 55771) consensus peaks.
# Analyzing...
# gene-wise dispersion estimates
# mean-dispersion relationship
# final dispersion estimates


tryCatch({
	png(paste(prefix,".venn_mqc.png",sep=""))
	dba.plotVenn(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)


tryCatch({
	png(paste(prefix,".ma_mqc.png",sep=""))
	dba.plotMA(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)

tryCatch({
	png(paste(prefix,".box_mqc.png",sep=""))
	dba.plotBox(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)


DBA.report <- dba.report(DBA , th = 1, bCalled=TRUE, method=DBA_DESEQ2)
DBA.report <- sort(DBA.report)

head(DBA.report)
# GRanges object with 6 ranges and 8 metadata columns:
#     seqnames        ranges strand |      Conc Conc_cell0001_wt
#        <Rle>     <IRanges>  <Rle> | <numeric>        <numeric>
#   1     chr1   10131-10531      * |   4.05639          3.52519
#   2     chr1 181283-181683      * |   4.23895          3.16397
#   3     chr1 186594-186994      * |   4.04695          4.20812
#   4     chr1 267800-268200      * |   4.58243          4.46098
#   5     chr1 778536-778936      * |   7.20861          7.26515
#   6     chr1 821119-821519      * |   4.07148          3.91467
#     Conc_CMC_GENEA_KO_cloneB10       Fold     p-value       FDR   Called1
#                      <numeric>  <numeric>   <numeric> <numeric> <numeric>
#   1                    4.44378 -0.5473542 0.025685663  0.155706         2
#   2                    4.84806 -1.0999580 0.000582568  0.013325         0
#   3                    3.86548  0.0838350 0.476586759  0.799795         2
#   4                    4.69445 -0.0944322 0.432445590  0.771578         0
#   5                    7.14976  0.0234860 0.787381511  0.943538         3
#   6                    4.21291 -0.0677819 0.546691404  0.839341         1
#       Called2
#     <numeric>
#   1         3
#   2         3
#   3         0
#   4         2
#   5         3
#   6         1
#   -------
#   seqinfo: 51 sequences from an unspecified genome; no seqlengths


df <- data.frame(chrom=seqnames(DBA.report),
        start=start(DBA.report)-1,
        end=end(DBA.report),
        name=c(paste0("peak",1:length(DBA.report))),
        scores=c(rep("0", length(DBA.report))),
        strands=c(rep(".", length(DBA.report))),
        conc = DBA.report$Conc,
        conc_condition1=mcols(DBA.report)[,2],
        conc_condition2=mcols(DBA.report)[,3],
        fold = DBA.report$Fold,
        p_value = DBA.report$"p-value",
        FDR = DBA.report$FDR
  		)

  
  write.table(df,file = "TMP/jeter1.bed", quote=F, col.names=T, row.names = F, sep="\t")
  
  ## Selecting based on asb(fold change) and false discovery rate
  df_select <- df[which(abs(df$fold) >= fold),]
  
  df_select <- df_select[which(df_select$FDR <= fdr),]
  
  write.table(df_select,file= "TMP/jeter2.bed", quote=F, row.names=F, col.names=T, sep="\t")
