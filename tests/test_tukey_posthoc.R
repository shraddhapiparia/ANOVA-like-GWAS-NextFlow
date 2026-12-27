# Regression tests for sample and SNP alignment in workflow/tukey_posthoc_hits.R.
# Run from the repository root:
#   Rscript tests/test_tukey_posthoc.R
# Uses only the synthetic data in example/. Exits nonzero if any test fails.

suppressPackageStartupMessages({
  library(data.table)
  library(snpStats)
})

script <- "workflow/tukey_posthoc_hits.R"
prefix <- "example/example"
pheno_path <- "example/example_pheno.csv"
if (!file.exists(script)) stop("Run this test from the repository root")

tmp <- tempfile("tukey_test_")
dir.create(tmp)
pheno <- fread(pheno_path, colClasses = list(character = "IID"))
hits <- c("rs2", "rs5", "rs8")  # .bim order

run_script <- function(pheno_data, hit_ids) {
  pheno_csv <- tempfile("pheno_", tmp, ".csv")
  hits_csv <- tempfile("hits_", tmp, ".csv")
  out_csv <- tempfile("out_", tmp, ".csv")
  fwrite(pheno_data, pheno_csv)
  fwrite(data.table(snp = hit_ids), hits_csv)
  log <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    c(script, prefix, pheno_csv, hits_csv, out_csv),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(log, "status")
  list(ok = is.null(status), log = paste(log, collapse = "\n"),
       out = if (file.exists(out_csv)) read.csv(out_csv) else NULL)
}

# Expected values, computed without the script: samples joined on IID and each
# genotype column selected by name.
geno <- read.plink(prefix)
geno_num <- as(geno$genotypes, "numeric")
fam_iids <- as.character(geno$fam$member)
expected_for <- function(hit_ids) {
  do.call(rbind, lapply(hit_ids, function(id) {
    d <- merge(data.table(IID = fam_iids, g = geno_num[, id]), pheno, by = "IID")
    d$Cluster <- as.factor(d$Cluster)
    fit <- aov(g ~ Age + Sex + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 +
                 PC9 + PC10 + Cluster, data = d)
    tab <- suppressWarnings(TukeyHSD(fit, which = "Cluster"))$Cluster
    data.frame(snp = id, contrast = rownames(tab), diff = tab[, "diff"],
               lwr = tab[, "lwr"], upr = tab[, "upr"],
               tukey_adj_pvalue = tab[, "p adj"], row.names = NULL)
  }))
}

failures <- 0L
check <- function(name, passed) {
  cat(if (isTRUE(passed)) "PASS" else "FAIL", "-", name, "\n")
  if (!isTRUE(passed)) failures <<- failures + 1L
}
matches <- function(res, hit_ids) {
  res$ok && isTRUE(all.equal(res$out, expected_for(hit_ids), tolerance = 1e-8))
}
fails_with <- function(res, text) !res$ok && grepl(text, res$log, fixed = TRUE)

set.seed(1)
shuffled <- pheno[sample(.N)]
stopifnot(!identical(shuffled$IID, pheno$IID))
reordered <- c("rs8", "rs2", "rs5")
extra <- rbind(copy(pheno[1])[, IID := "NOT_GENOTYPED"], pheno)

check("inputs already in order", matches(run_script(pheno, hits), hits))
check("shuffled phenotype rows", matches(run_script(shuffled, hits), hits))
check("reordered hits", matches(run_script(pheno, reordered), reordered))
check("shuffled phenotype rows and reordered hits",
      matches(run_script(shuffled, reordered), reordered))
check("single hit", matches(run_script(shuffled, "rs5"), "rs5"))
check("extra phenotype rows are dropped", matches(run_script(extra, hits), hits))
check("missing sample is an error",
      fails_with(run_script(pheno[-1], hits), "missing from phenotype file"))
check("duplicate phenotype IID is an error",
      fails_with(run_script(rbind(pheno, pheno[1]), hits), "nonmissing and unique"))
check("unknown SNP is an error", !run_script(pheno, c("rs2", "rsX"))$ok)

unlink(tmp, recursive = TRUE)
if (failures > 0L) {
  cat(failures, "test(s) failed\n")
  quit(status = 1L)
}
cat("All tests passed\n")
