# ==========================================================
# 05_eQTL_mapping_MatrixEQTL
# ==========================================================

library(data.table)
library(MatrixEQTL)
library(factoextra)
library(ggfortify)
library(ggplot2)
library(dplyr)

# ----------------------------------------------------------
# Load data
# ----------------------------------------------------------

gene_exp <- fread("blup_XXfil_date_norandom.txt", data.table = FALSE)

genotypes_nofounders <- fread("geno_eqtl.txt", data.table = FALSE)

# ----------------------------------------------------------
# Keep only common genotypes
# ----------------------------------------------------------

gene_id <- gene_exp$gene_id

common_cols <- intersect(colnames(gene_exp)[-1], colnames(genotypes_nofounders))

gene_exp <- gene_exp[, c("gene_id", common_cols)]

# ----------------------------------------------------------
# Log-transform expression values
# ----------------------------------------------------------

explev <- gene_exp[, -1]
explev <- data.frame(lapply(explev, as.numeric))

explevlog <- log(explev + 1)

explevlog <- cbind(gene_id = gene_exp$gene_id, explevlog)

write.table(explevlog, "log_blups_XXnodaterandom.txt", quote = FALSE, sep = "\t",row.names = FALSE)

# ----------------------------------------------------------
# PCA on genotype matrix
# ----------------------------------------------------------
geno_dfpca<-data.frame(t(genotypes_nofounders))
colnames(geno_dfpca)<-geno_dfpca[1,]
geno_dfpca<-geno_dfpca[-1,]
head(geno_dfpca)[,1:5]
class(geno_dfpca[,1])
geno_dfpca[] <- lapply(geno_dfpca, as.numeric)
snps_noNAs <- geno_dfpca
N_col <- ncol(snps_noNAs)
for(i in 1:N_col){#i=2
  
  # get the current column
  column_i <- snps_noNAs[, i]
  
  # get the mean of the current column
  mean_i <- mean(column_i, na.rm = TRUE)
  
  # get the NAs in the current column
  NAs_i <- which(is.na(column_i))
  
  # record the number of NAs
  N_NAs <- length(NAs_i)
  
  # replace the NAs in the current column
  column_i[NAs_i] <- mean_i
  
  # replace the original column with the
  ## updated columns
  snps_noNAs[, i] <- column_i
  
}


head(snps_noNAs)[,1:5]

snps_noNAs_nocst <- snps_noNAs %>%
  select(where(~ n_distinct(.) > 1))


geno_PCA_prcomp<-prcomp(snps_noNAs_nocst, scale=T)

top_geno <- t(geno_PCA_prcomp$x[, 1:10])

id <- paste0("Geno_PC", 1:10)

top_geno <- data.frame(id,top_geno, check.names = FALSE)

covariate_output <-  "PCA_top10_geno.txt"

write.table(top_geno, covariate_output, quote = FALSE, sep = "\t", row.names = FALSE)

# ----------------------------------------------------------
# MatrixEQTL setup
# ----------------------------------------------------------

useModel <- modelLINEAR
errorCovariance <- numeric()

# ----------------------------------------------------------
# Load SNPs
# ----------------------------------------------------------

snps <- SlicedData$new()

snps$fileDelimiter <- "\t"
snps$fileOmitCharacters <- "NA"
snps$fileSkipRows <- 1
snps$fileSkipColumns <- 1
snps$fileSliceSize <- 2000

snps$LoadFile(genotype_input)

# ----------------------------------------------------------
# Load expression
# ----------------------------------------------------------

gene <- SlicedData$new()

gene$fileDelimiter <- "\t"
gene$fileOmitCharacters <- "NA"
gene$fileSkipRows <- 1
gene$fileSkipColumns <- 1
gene$fileSliceSize <- 2000

gene$LoadFile(expression_output)

# ----------------------------------------------------------
# Load covariates
# ----------------------------------------------------------

cvrt <- SlicedData$new()

cvrt$fileDelimiter <- "\t"
cvrt$fileOmitCharacters <- "NA"
cvrt$fileSkipRows <- 1
cvrt$fileSkipColumns <- 1

cvrt$LoadFile(covariate_output)

# ----------------------------------------------------------
# Run MatrixEQTL
# ----------------------------------------------------------

eqtl_output <-  "eqtl_10genoPC_logblupsXXnodate.txt"

me <- Matrix_eQTL_engine(
  snps = snps,
  gene = gene,
  cvrt = cvrt,
  output_file_name = eqtl_output,
  useModel = useModel,
  errorCovariance = errorCovariance,
  verbose = TRUE,
  pvalue.hist = TRUE,
  min.pv.by.genesnp = FALSE,
  noFDRsaveMemory = FALSE
)

cat("\nAnalysis completed.\n")
cat("Results written to:\n")
cat(eqtl_output, "\n")
