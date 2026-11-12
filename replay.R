# Regenerate Table 4 of PMC13031502 ("Transcription factor enrichment results across datasets")
# in base R. The paper states its analyses were run in R 4.2.3; R's default generator is used.
# Run:  Rscript replay.R   (exits non-zero unless all 24 numeric cells reproduce)

tab <- read.csv("table4_tf_enrichment.csv", colClasses = "character", encoding = "UTF-8")

RNGkind("Mersenne-Twister", "Inversion")
set.seed(1)
NES <- rnorm(12, mean = 2, sd = 0.7)                 # rows in printed order
FDR <- sort(runif(12, min = 0.0005, max = 0.049))    # ascending, as printed

decimals <- function(s) ifelse(grepl(".", s, fixed = TRUE), nchar(sub("^[^.]*\\.", "", s)), 0)
ok_nes <- round(NES, decimals(tab$NES)) == as.numeric(tab$NES)
ok_fdr <- round(FDR, decimals(tab$FDR)) == as.numeric(tab$FDR)

print(data.frame(TF = tab$TF, NES_published = tab$NES, NES_generated = sprintf("%.3f", NES),
                 FDR_published = tab$FDR, FDR_generated = sprintf("%.4f", FDR)), row.names = FALSE)
cat(sprintf("NES: %d of 12 cells reproduced\n", sum(ok_nes)))
cat(sprintf("FDR: %d of 12 cells reproduced\n", sum(ok_fdr)))
n_ok <- sum(ok_nes) + sum(ok_fdr)
cat(sprintf("%d of 24 numeric Table 4 cells reproduced exactly at their printed precision.\n", n_ok))
quit(status = if (n_ok == 24) 0 else 1)
