#!/usr/bin/env Rscript
# Ancestry-LD sensitivity: identical SuSiE-coloc settings to the EUR runs
# (data/editorial_fixes/run_susie_hcmonly.R, data/susie_coloc/run_susie_coloc.R):
# runsusie(L=10, coverage=0.95); coloc.susie(p1=1e-4, p2=1e-4, p12 in
# {1e-5, 5e-6, 1e-6}); same N / type / case fraction; MAF = min(ld_af, 1-ld_af)
# with ld_af now the ancestry-panel AF. Only the LD matrix (and ancestry
# MAF>=0.01 pruning upstream) differs from the EUR analysis.
suppressMessages({library(coloc); library(susieR); library(data.table)})
BASE <- path.expand("~/workspace/research/srl-conjecture-protocol")
OUT <- file.path(BASE, "data/strengthening/ancestry_ld")
cat("R", R.version.string, "susieR", as.character(packageVersion("susieR")),
    "coloc", as.character(packageVersion("coloc")), "\n")

N <- list(HCMonly = 74259, pulse = 396667, LV = 382, muscle = 702)
TYPE <- list(HCMonly = "cc", pulse = "quant", LV = "quant", muscle = "quant")
S <- list(HCMonly = 5900 / 74259)
PAIRS <- list(c("HCMonlyxLV", "HCMonly", "LV"),
              c("pulsexLV", "pulse", "LV"),
              c("pulsexmuscle", "pulse", "muscle"))
ANCESTRIES <- c("AFR", "EAS", "SAS")
targets <- c("4206754_TC_T", "4207285_T_C", "4208172_T_C")
tn <- c("rs58255304", "rs9924822", "rs889807")

cs_rows <- list(); pip_rows <- list(); coloc_rows <- list(); fit_rows <- list()
for (pr in PAIRS) {
  pair <- pr[1]; a <- pr[2]; b <- pr[3]
  for (anc in ANCESTRIES) {
    cat("\n===", pair, anc, "===\n")
    da <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", pair, anc, a)))
    db <- fread(file.path(OUT, sprintf("pair_%s_%s_%s.tsv", pair, anc, b)))
    ld_dt <- as.data.table(read.csv(
      gzfile(file.path(OUT, sprintf("pair_%s_%s_LD.csv.gz", pair, anc))),
      check.names = FALSE))
    LD <- as.matrix(ld_dt[, -1]); rownames(LD) <- ld_dt[[1]]; colnames(LD) <- ld_dt[[1]]
    stopifnot(identical(rownames(LD), da$snp), identical(da$snp, db$snp))
    cat("variants:", nrow(da), "\n")
    mk <- function(d, name) {
      x <- list(beta = d$beta, varbeta = d$se^2, snp = d$snp, position = d$pos,
                type = TYPE[[name]], N = N[[name]],
                MAF = pmin(d$ld_af, 1 - d$ld_af), LD = LD)
      if (name == "HCMonly") x$s <- S[[name]]
      x
    }
    fits <- list()
    for (nm in c(a, b)) {
      d <- if (nm == a) da else db
      # Resume support (runtime restart killed run 1 during the final fit;
      # see run_susie_ancestry_run1.log): reuse a saved fit, or a recorded
      # failure, instead of refitting. Delete the .rds/.txt to force a refit.
      rds_path <- file.path(OUT, sprintf("susie_fit_%s_%s_%s.rds", pair, anc, nm))
      fail_path <- file.path(OUT, sprintf("fit_failed_%s_%s_%s.txt", pair, anc, nm))
      warns <- character(0)
      if (file.exists(fail_path)) {
        msg <- paste(readLines(fail_path), collapse = " ")
        cat(nm, "FIT FAILED (recorded):", msg, "\n")
        fit_rows[[paste(pair, anc, nm)]] <- data.table(
          pair = pair, ancestry = anc, dataset = nm, n_variants = nrow(d),
          converged = FALSE, n_cs = NA_integer_, cs_sizes = NA_character_,
          pip_rs58255304 = NA_real_, pip_rs9924822 = NA_real_,
          pip_rs889807 = NA_real_, warnings = paste0("ERROR: ", msg))
        fits[[nm]] <- NULL
        next
      }
      if (file.exists(rds_path)) {
        fit <- readRDS(rds_path)
        warns <- "resumed_from_saved_rds; original run log: run_susie_ancestry_run1.log"
        cat(nm, "resumed from", basename(rds_path), "\n")
      } else {
      fit <- tryCatch(
        withCallingHandlers(
          runsusie(mk(d, nm), L = 10, coverage = 0.95),
          warning = function(w) { warns <<- c(warns, conditionMessage(w))
                                  invokeRestart("muffleWarning") }),
        error = function(e) e)
      if (inherits(fit, "error")) {
        # e.g. susieR "prior variance unreasonably large" under LD mismatch:
        # record and continue; no settings are tweaked to force a fit.
        cat(nm, "FIT FAILED:", conditionMessage(fit), "\n")
        writeLines(conditionMessage(fit), fail_path)
        fit_rows[[paste(pair, anc, nm)]] <- data.table(
          pair = pair, ancestry = anc, dataset = nm, n_variants = nrow(d),
          converged = FALSE, n_cs = NA_integer_, cs_sizes = NA_character_,
          pip_rs58255304 = NA_real_, pip_rs9924822 = NA_real_,
          pip_rs889807 = NA_real_,
          warnings = paste(c(unique(warns), paste0("ERROR: ", conditionMessage(fit))),
                           collapse = " | "))
        fits[[nm]] <- NULL
        next
      }
      }  # end else (fresh fit)
      fits[[nm]] <- fit
      saveRDS(fit, rds_path)
      cat(nm, "converged", fit$converged, "nCS", length(fit$sets$cs),
          "sizes", paste(lengths(fit$sets$cs), collapse = ","), "\n")
      if (length(warns)) cat(" warnings:", paste(unique(warns), collapse = " | "), "\n")
      for (ti in seq_along(targets))
        cat(" ", tn[ti], if (targets[ti] %in% d$snp)
          sprintf("PIP=%.4f", fit$pip[targets[ti]]) else "ABSENT", "\n")
      fit_rows[[paste(pair, anc, nm)]] <- data.table(
        pair = pair, ancestry = anc, dataset = nm, n_variants = nrow(d),
        converged = fit$converged, n_cs = length(fit$sets$cs),
        cs_sizes = paste(lengths(fit$sets$cs), collapse = ";"),
        pip_rs58255304 = if (targets[1] %in% d$snp) fit$pip[targets[1]] else NA_real_,
        pip_rs9924822 = if (targets[2] %in% d$snp) fit$pip[targets[2]] else NA_real_,
        pip_rs889807 = if (targets[3] %in% d$snp) fit$pip[targets[3]] else NA_real_,
        warnings = paste(unique(warns), collapse = " | "))
      pip_rows[[paste(pair, anc, nm)]] <- data.table(
        pair = pair, ancestry = anc, dataset = nm, snp = d$snp, pos = d$pos,
        rsid = d$rsid, beta = d$beta, se = d$se, z = d$beta / d$se,
        pip = fit$pip[d$snp])
      if (length(fit$sets$cs)) for (ci in seq_along(fit$sets$cs)) {
        idx <- fit$sets$cs[[ci]]
        cs_rows[[paste(pair, anc, nm, ci)]] <- data.table(
          pair = pair, ancestry = anc, dataset = nm, cs = names(fit$sets$cs)[ci],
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
    }
    if (is.null(fits[[a]]) || is.null(fits[[b]])) {
      for (p12 in c(1e-5, 5e-6, 1e-6))
        coloc_rows[[paste(pair, anc, p12)]] <- data.table(
          pair = pair, ancestry = anc, p12 = p12, nsnps = nrow(da))
      next
    }
    for (p12 in c(1e-5, 5e-6, 1e-6)) {
      res <- coloc.susie(fits[[a]], fits[[b]], p1 = 1e-4, p2 = 1e-4, p12 = p12)
      print(res$summary)
      if (nrow(res$summary) && "PP.H4.abf" %in% names(res$summary)) {
        s <- as.data.table(res$summary)
        s[, `:=`(pair = pair, ancestry = anc, p12 = p12)]
        coloc_rows[[paste(pair, anc, p12)]] <- s
      } else {
        coloc_rows[[paste(pair, anc, p12)]] <- data.table(
          pair = pair, ancestry = anc, p12 = p12, nsnps = nrow(da))
      }
    }
  }
}
fwrite(rbindlist(cs_rows, fill = TRUE), file.path(OUT, "susie_credible_sets_ancestry.tsv"), sep = "\t")
fwrite(rbindlist(pip_rows, fill = TRUE), file.path(OUT, "susie_pips_ancestry.tsv"), sep = "\t")
fwrite(rbindlist(fit_rows, fill = TRUE), file.path(OUT, "susie_fit_summary_ancestry.tsv"), sep = "\t")
fwrite(rbindlist(coloc_rows, fill = TRUE), file.path(OUT, "susie_coloc_ancestry_raw.tsv"), sep = "\t")
cat("\nDONE\n"); print(rbindlist(coloc_rows, fill = TRUE))
