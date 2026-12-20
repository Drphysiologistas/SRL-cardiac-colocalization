#!/usr/bin/env Rscript
suppressMessages({library(coloc); library(susieR); library(data.table)})
BASE <- path.expand("~/workspace/research/srl-conjecture-protocol")
OUT <- file.path(BASE, "data/susie_coloc"); TAB <- file.path(BASE, "results/tables")
N <- list(HCM = 28106, pulse = 396667, LV = 382, muscle = 702)
TYPE <- list(HCM = "cc", pulse = "quant", LV = "quant", muscle = "quant")
pairs <- list(c("HCM","LV"), c("HCM","muscle"), c("pulse","LV"), c("pulse","muscle"))
CENTER <- 4206754
rows <- list()
run_pair <- function(a, b, L, half, erv = FALSE, nscale_hcm = 1) {
  da <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", a, b, a)))
  db <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", a, b, b)))
  keep <- which(abs(da$pos - CENTER) <= half)
  da <- da[keep]; db <- db[keep]
  ld_dt <- as.data.table(read.csv(gzfile(file.path(OUT, sprintf("pair_%s_%s_LD.csv.gz", a, b))), check.names = FALSE))
  LD <- as.matrix(ld_dt[, -1]); rownames(LD) <- ld_dt[[1]]; colnames(LD) <- ld_dt[[1]]
  LD <- LD[da$snp, da$snp]
  mk <- function(d, name) list(beta = d$beta, varbeta = d$se^2, snp = d$snp, position = d$pos,
    type = TYPE[[name]], N = if (name == "HCM") N[[name]] * nscale_hcm else N[[name]],
    MAF = pmin(d$ld_af, 1 - d$ld_af), LD = LD)
  fa <- runsusie(mk(da, a), L = L, coverage = 0.95, estimate_residual_variance = erv)
  fb <- runsusie(mk(db, b), L = L, coverage = 0.95, estimate_residual_variance = erv)
  res <- coloc.susie(fa, fb, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  s <- as.data.table(res$summary)
  # primary CS pair = max PP.H4
  i <- which.max(s$PP.H4.abf)
  data.table(pair = paste0(a, "x", b), L = L, half_kb = half / 1000, erv = erv,
             nscale_hcm = nscale_hcm, nsnps = nrow(da),
             ncs_a = length(fa$sets$cs), ncs_b = length(fb$sets$cs),
             cs_sizes_a = paste(lengths(fa$sets$cs), collapse = ","),
             cs_sizes_b = paste(lengths(fb$sets$cs), collapse = ","),
             hit1 = s$hit1[i], hit2 = s$hit2[i],
             PP.H3 = s$PP.H3.abf[i], PP.H4 = s$PP.H4.abf[i],
             pip_a_rs9924822 = if ("4207285_T_C" %in% da$snp) fa$pip["4207285_T_C"] else NA,
             pip_b_rs9924822 = if ("4207285_T_C" %in% db$snp) fb$pip["4207285_T_C"] else NA,
             pip_b_rs58255304 = if ("4206754_TC_T" %in% db$snp) fb$pip["4206754_TC_T"] else NA)
}
for (pr in pairs) {
  for (cfg in list(list(L=5,half=250000), list(L=20,half=250000), list(L=10,half=100000),
                   list(L=10,half=50000), list(L=10,half=250000,erv=TRUE))) {
    r <- do.call(run_pair, c(list(pr[1], pr[2]), cfg))
    print(r); rows[[length(rows)+1]] <- r
  }
}
# HCM N sensitivity (MTAG effective N uncertainty)
for (pr in pairs[1:2]) for (ns in c(0.5, 2)) {
  r <- run_pair(pr[1], pr[2], L = 10, half = 250000, nscale_hcm = ns)
  print(r); rows[[length(rows)+1]] <- r
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(TAB, "susie_coloc_sensitivity_hcm_pulse.tsv"), sep = "\t")
print(out)
