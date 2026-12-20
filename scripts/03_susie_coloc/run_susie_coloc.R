#!/usr/bin/env Rscript
suppressMessages({library(coloc); library(susieR); library(data.table)})
BASE <- path.expand("~/workspace/research/srl-conjecture-protocol")
OUT <- file.path(BASE, "data/susie_coloc")
TAB <- file.path(BASE, "results/tables")
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
cat("R", R.version.string, "susieR", as.character(packageVersion("susieR")),
    "coloc", as.character(packageVersion("coloc")), "\n")

N <- list(HCM = 28106, pulse = 396667, LV = 382, muscle = 702)
TYPE <- list(HCM = "cc", pulse = "quant", LV = "quant", muscle = "quant")
pairs <- list(c("HCM","LV"), c("HCM","muscle"), c("pulse","LV"), c("pulse","muscle"))
targets <- c("4206754_TC_T","4207285_T_C","4208172_T_C")
target_names <- c("rs58255304","rs9924822","rs889807")

cs_rows <- list(); pip_rows <- list(); coloc_rows <- list(); overlap_rows <- list()
for (pr in pairs) {
  a <- pr[1]; b <- pr[2]; pair <- paste0(a, "x", b)
  cat("\n===", pair, "===\n")
  da <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", a, b, a)))
  db <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", a, b, b)))
  stopifnot(identical(da$snp, db$snp))
  ld_dt <- as.data.table(read.csv(gzfile(file.path(OUT, sprintf("pair_%s_%s_LD.csv.gz", a, b))), check.names=FALSE))
  LD <- as.matrix(ld_dt[, -1]); rownames(LD) <- ld_dt[[1]]; colnames(LD) <- ld_dt[[1]]
  stopifnot(identical(rownames(LD), da$snp))
  cat("variants:", nrow(da), "LD dim:", nrow(LD), "\n")
  mk <- function(d, name) list(beta = d$beta, varbeta = d$se^2, snp = d$snp,
                               position = d$pos, type = TYPE[[name]], N = N[[name]],
                               MAF = pmin(d$ld_af, 1 - d$ld_af), LD = LD)
  fits <- list()
  for (nm in c(a, b)) {
    d <- if (nm == a) da else db
    cat("runsusie", nm, "N =", N[[nm]], "\n")
    fit <- runsusie(mk(d, nm), L = 10, coverage = 0.95)
    fits[[nm]] <- fit
    saveRDS(fit, file.path(OUT, sprintf("susie_fit_%s_%s.rds", pair, nm)))
    cat(nm, "converged:", fit$converged, "n CS:", length(fit$sets$cs),
        "CS sizes:", paste(lengths(fit$sets$cs), collapse = ","), "\n")
    # PIP table
    pip <- data.table(pair = pair, dataset = nm, snp = d$snp, pos = d$pos, rsid = d$rsid,
                      beta = d$beta, se = d$se, z = d$beta / d$se, pip = fit$pip[d$snp])
    pip_rows[[paste(pair, nm)]] <- pip
    # CS table
    if (length(fit$sets$cs)) {
      for (ci in seq_along(fit$sets$cs)) {
        idx <- fit$sets$cs[[ci]]
        cs_rows[[paste(pair, nm, ci)]] <- data.table(
          pair = pair, dataset = nm, cs = names(fit$sets$cs)[ci],
          cs_index = fit$sets$cs_index[ci], size = length(idx),
          pos_min = min(d$pos[idx]), pos_max = max(d$pos[idx]),
          purity_min_abs_corr = fit$sets$purity[ci, "min.abs.corr"],
          purity_mean_abs_corr = fit$sets$purity[ci, "mean.abs.corr"],
          top_snp = d$snp[idx][which.max(fit$pip[d$snp[idx]])],
          top_rsid = d$rsid[idx][which.max(fit$pip[d$snp[idx]])],
          top_pip = max(fit$pip[d$snp[idx]]),
          contains_rs58255304 = targets[1] %in% d$snp[idx],
          contains_rs9924822 = targets[2] %in% d$snp[idx],
          contains_rs889807 = targets[3] %in% d$snp[idx],
          cs_snps = paste(d$snp[idx], collapse = ";"))
      }
    } else {
      cs_rows[[paste(pair, nm, 0)]] <- data.table(pair = pair, dataset = nm, cs = NA,
        cs_index = NA, size = 0, pos_min = NA, pos_max = NA,
        purity_min_abs_corr = NA, purity_mean_abs_corr = NA, top_snp = NA,
        top_rsid = NA, top_pip = NA, contains_rs58255304 = FALSE,
        contains_rs9924822 = FALSE, contains_rs889807 = FALSE, cs_snps = "")
    }
    for (ti in seq_along(targets)) {
      cat(" ", target_names[ti], if (targets[ti] %in% d$snp)
        sprintf("PIP=%.4f", fit$pip[targets[ti]]) else "ABSENT", "\n")
    }
  }
  # CS overlap
  csa <- fits[[a]]$sets$cs; csb <- fits[[b]]$sets$cs
  if (length(csa) && length(csb)) {
    for (i in seq_along(csa)) for (j in seq_along(csb)) {
      inter <- intersect(da$snp[csa[[i]]], db$snp[csb[[j]]])
      overlap_rows[[paste(pair, i, j)]] <- data.table(pair = pair,
        cs_a = names(csa)[i], cs_b = names(csb)[j], size_a = length(csa[[i]]),
        size_b = length(csb[[j]]), overlap_n = length(inter),
        overlap_snps = paste(inter, collapse = ";"))
    }
  }
  # coloc.susie default priors + p12 sensitivity
  for (p12 in c(1e-5, 5e-6, 1e-6)) {
    res <- coloc.susie(fits[[a]], fits[[b]], p1 = 1e-4, p2 = 1e-4, p12 = p12)
    print(res$summary)
    if (nrow(res$summary) && "PP.H4.abf" %in% names(res$summary)) {
      s <- as.data.table(res$summary); s[, `:=`(pair = pair, p12 = p12)]
      coloc_rows[[paste(pair, p12)]] <- s
    } else {
      coloc_rows[[paste(pair, p12)]] <- data.table(pair = pair, p12 = p12, nsnps = NA)
    }
  }
}
fwrite(rbindlist(cs_rows, fill = TRUE), file.path(TAB, "susie_credible_sets_hcm_pulse.tsv"), sep = "\t")
fwrite(rbindlist(pip_rows, fill = TRUE), file.path(OUT, "susie_pips_all.tsv"), sep = "\t")
fwrite(rbindlist(coloc_rows, fill = TRUE), file.path(TAB, "susie_coloc_hcm_pulse.tsv"), sep = "\t")
fwrite(rbindlist(overlap_rows, fill = TRUE), file.path(TAB, "susie_cs_overlap_hcm_pulse.tsv"), sep = "\t")
cat("\nDONE\n")
print(rbindlist(coloc_rows, fill = TRUE))
