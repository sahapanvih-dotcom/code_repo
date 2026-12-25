#!/usr/bin/env Rscript
# rev_b6: Reviewer 1 (Microbiology Spectrum) -- is the cross-genus constraint correlation
# (A. fumigatus vs C. tropicalis, published Spearman rho = 0.271, n = 3295) biased by gene
# class (Q1) or driven by a few genes (Q2)?
#
# Pairing/filters are copied from rev_b2_crossgenus.R ("PUBLISHED" block); estimators are NOT
# changed: Af = pc0.5 shrunk piN/piS from constraint_per_gene.tsv, Ct = raw piNpiS_dedup.
# Gene classes: the 44 KEGG BRITE hierarchy files cached in analysis/enrichment
# (kegg_afm_brite.tsv, loaded with the rev_b3 read_link idiom; names from kegg_brite_names.tsv).
#   * multi-membership: a gene may belong to several hierarchies; each class is analysed
#     independently on all its member pairs (pairs are NOT split or duplicated within a class).
#   * ko00001 (KO, "all KEGG-annotated") is an umbrella, not a functional class: reported as
#     a reference row, excluded from the heterogeneity test. ko01000 (Enzymes) is the parent
#     of ko01001-ko01009 and ko00199; kept, flagged as overlapping.
# Outputs: output/table/rev_b6_crossgenus_rho_by_class.csv, rev_b6_crossgenus_influence.csv,
#          output/figure/rev_b6_crossgenus_by_geneclass.pdf
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
B <- "/mnt/HuangLab_26T/HuangLab/Data/Tar_Nine/Ta"; setwd(B)
ENR <- "analysis/enrichment"
NBOOT <- 2000L; NPERM <- 1000L; MIN_N <- 30L
set.seed(20261220)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

## ---------------------------------------------------------------- inputs
om     <- fread("analysis/crossgenus/ortho_map.tsv")
pub_af <- fread("analysis/target_discovery/constraint_per_gene.tsv")
pub_ct <- fread("analysis/candida/constraint/ctrop_constraint_per_gene.tsv")
af_stat <- fread("analysis/target_discovery/rev_b2_gene_static.tsv")  # site counts, as rev_b2

## ---------------------------------------------------------------- 1. VALIDATION GATE
est_pc <- function(d, pc) ((d$nonsyn_seg + pc) / d$nonsyn_sites) / ((d$syn_seg + pc) / d$syn_sites)
pa <- merge(af_stat[, .(protein_id, syn_sites, nonsyn_sites)],
            pub_af[, .(protein_id, syn_seg, nonsyn_seg, mean_cov_genomes, product)],
            by = "protein_id")
pa[, cstat := est_pc(pa, 0.5)]
pa <- pa[mean_cov_genomes >= 250 & (syn_seg + nonsyn_seg) >= 3 & is.finite(cstat),
         .(af_protein = protein_id, af_pi = cstat, product)]
pc_ <- pub_ct[n_iso_callable >= 300 & is.finite(piNpiS_dedup) & (syn_seg + nonsyn_seg) >= 3,
              .(ct_protein = protein_id, ct_pi = piNpiS_dedup)]
pairs_base <- om[ct_locus != "", .(af_protein, af_locus, ct_protein, ct_locus)]
mp <- merge(merge(pairs_base, pa, by = "af_protein"), pc_, by = "ct_protein")
rho_all <- cor(mp$af_pi, mp$ct_pi, method = "spearman")
msg("GATE: n_pairs = %d ; Spearman rho = %.6f", nrow(mp), rho_all)
if (nrow(mp) != 3295L || round(rho_all, 3) != 0.271)
  stop(sprintf("VALIDATION GATE FAILED: n=%d rho=%.6f (expected 3295 / 0.271)", nrow(mp), rho_all))
msg("GATE PASSED (published: 3295 / 0.271002802801298)")
stopifnot(!anyDuplicated(mp$af_locus), !anyDuplicated(mp$ct_locus))

## ---------------------------------------------------------------- 2. gene classes
read_link <- function(f, pfx) {   # idiom from rev_b3_pathway_enrichment.R
  x <- fread(file.path(ENR, f), header = FALSE, col.names = c("g", "t"))
  x[, .(gene = sub(paste0("^", pfx, ":"), "", g), term = sub("^(path|md|br|ko):", "", t))]
}
bri <- unique(read_link("kegg_afm_brite.tsv", "afm"))
bname <- fread(file.path(ENR, "kegg_brite_names.tsv"), header = FALSE, col.names = c("term", "name"))
bname[, term := sub("^ko|^br", "afm", term)]
if (!all(unique(bri$term) %in% bname$term)) stop("BRITE term(s) without a name: ",
  paste(setdiff(unique(bri$term), bname$term), collapse = ","))
bri <- merge(bri, bname, by = "term")
bri[, class := sprintf("%s (ko%s)", name, sub("^afm", "", term))]
afua2up <- fread("analysis/target_discovery/struct/afua_to_uniprot.tsv")  # loaded per rev_b3 idiom; locus_tag is the key
if (!all(bri$gene %in% afua2up$locus_tag)) msg("note: %d BRITE genes not in afua_to_uniprot (not needed; join is on locus tag)",
                                                sum(!unique(bri$gene) %in% afua2up$locus_tag))
msg("pairs with >=1 BRITE hierarchy: %d / %d", sum(mp$af_locus %in% bri$gene), nrow(mp))

classes <- sort(unique(bri$class))
M <- sapply(classes, function(k) mp$af_locus %in% bri[class == k, gene])   # n_pairs x n_classes logical
colnames(M) <- classes
M <- cbind(M, "No BRITE annotation (reference)" = !(mp$af_locus %in% bri$gene))
nk <- colSums(M)
keep <- names(nk)[nk >= MIN_N]
msg("classes with n>=%d: %d of %d", MIN_N, length(keep), ncol(M))
UMBRELLA  <- grep("\\(ko00001\\)$", keep, value = TRUE)
REFERENCE <- c(UMBRELLA, "No BRITE annotation (reference)")
OVERLAP   <- grep("\\(ko01000\\)$", keep, value = TRUE)

## percentiles among the evaluable pairs (0-1; high = relaxed, low = constrained)
mp[, af_pct := frank(af_pi) / .N][, ct_pct := frank(ct_pi) / .N]
rho_f <- function(i) cor(mp$af_pi[i], mp$ct_pi[i], method = "spearman")
rank_af <- rank(mp$af_pi); rank_ct <- rank(mp$ct_pi)  # global ranks only used for the fast jackknife

res <- rbindlist(lapply(keep, function(k) {
  i <- which(M[, k]); r <- rho_f(i)
  bs <- replicate(NBOOT, { j <- sample(i, length(i), replace = TRUE); rho_f(j) })
  ct <- suppressWarnings(cor.test(mp$af_pi[i], mp$ct_pi[i], method = "spearman", exact = FALSE))
  data.table(class = k, n_pairs = length(i), spearman_rho = r,
             ci_lo95 = quantile(bs, .025, na.rm = TRUE), ci_hi95 = quantile(bs, .975, na.rm = TRUE),
             p_value = ct$p.value,
             median_pct_af = median(mp$af_pct[i]), median_pct_ct = median(mp$ct_pct[i]),
             role = fifelse(k %in% UMBRELLA, "reference: umbrella (all KEGG-annotated), excluded from heterogeneity test",
                    fifelse(k == "No BRITE annotation (reference)", "reference: unannotated, excluded from heterogeneity test",
                    fifelse(k %in% OVERLAP, "class (parent of ko01001-ko01009/ko00199; overlaps them)", "class"))))
}))
cls <- res$role %in% c("class", "class (parent of ko01001-ko01009/ko00199; overlaps them)")
res[, p_adj_BH := NA_real_]
res[cls, p_adj_BH := p.adjust(p_value, "BH")]            # BH across the functional classes tested
res[, p_adj_BH_all_rows := p.adjust(p_value, "BH")]      # sensitivity: across all rows incl. references
res[, overall_rho := rho_all][, overall_n := nrow(mp)]

## heterogeneity: variance of Fisher z across classes vs permuted membership rows.
## Each permutation gives every pair another pair's complete membership vector (class sizes and
## overlap structure are preserved; the link between a pair and its classes is broken).
het_classes <- res[cls, class]
zvar <- function(Mx) {
  z <- vapply(het_classes, function(k) atanh(rho_f(which(Mx[, k]))), numeric(1))
  var(z)
}
obs_v <- zvar(M)
perm_v <- replicate(NPERM, zvar(M[sample.int(nrow(M)), , drop = FALSE]))
het_p <- (1 + sum(perm_v >= obs_v)) / (NPERM + 1)
msg("HETEROGENEITY: %d classes, var(z) obs = %.5f, perm mean = %.5f, p = %.4f",
    length(het_classes), obs_v, mean(perm_v), het_p)
res[, het_var_z_obs := obs_v][, het_var_z_perm_mean := mean(perm_v)][, het_perm_p := het_p]
res[, het_n_classes := length(het_classes)][, het_n_perm := NPERM]
setorder(res, -spearman_rho)
fwrite(res, "output/table/rev_b6_crossgenus_rho_by_class.csv")
print(res[, .(class, n_pairs, rho = round(spearman_rho, 3), lo = round(ci_lo95, 3), hi = round(ci_hi95, 3),
              p = signif(p_value, 3), padj = signif(p_adj_BH, 3), pctAf = round(median_pct_af, 2),
              pctCt = round(median_pct_ct, 2))], nrows = 100)

## ---------------------------------------------------------------- 3. Q2 influence
n <- nrow(mp)
loo <- vapply(seq_len(n), function(i) cor(mp$af_pi[-i], mp$ct_pi[-i], method = "spearman"), numeric(1))
infl <- rho_all - loo                     # >0: pair raises rho (removing it lowers rho)
dx <- rank_af - mean(rank_af); dy <- rank_ct - mean(rank_ct)
contrib <- dx * dy / sqrt(sum(dx^2) * sum(dy^2))   # sums exactly to rho_all
stopifnot(abs(sum(contrib) - rho_all) < 1e-9)
inf <- data.table(af_locus = mp$af_locus, ct_locus = mp$ct_locus, product = mp$product,
                  af_piNpiS_pc0.5 = mp$af_pi, ct_piNpiS_dedup = mp$ct_pi,
                  af_pct = mp$af_pct, ct_pct = mp$ct_pct,
                  rho_leave_one_out = loo, influence = infl, abs_influence = abs(infl),
                  spearman_contribution = contrib)
inf[, rank_abs_influence := frank(-abs_influence, ties.method = "first")]
brite_str <- bri[, .(brite_classes = paste(sort(unique(class)), collapse = "; ")), by = gene]
inf <- merge(inf, brite_str, by.x = "af_locus", by.y = "gene", all.x = TRUE)
setorder(inf, rank_abs_influence)

trim <- function(frac, by) {
  k <- ceiling(frac * n); drop <- inf[order(-get(by))][seq_len(k), af_locus]
  s <- inf[!af_locus %in% drop]
  data.table(removal = sprintf("top %g%% by %s", frac * 100, by), n_removed = k, n_left = nrow(s),
             rho_after = cor(s$af_piNpiS_pc0.5, s$ct_piNpiS_dedup, method = "spearman"))
}
rem <- rbindlist(c(lapply(c(.01, .05, .10), trim, by = "abs_influence"),
                   lapply(c(.01, .05, .10), trim, by = "influence")))   # second set: only supportive pairs
k5 <- ceiling(.05 * n)
top5_infl_frac <- inf[order(-abs_influence)][seq_len(k5), sum(spearman_contribution)] / rho_all
top5_contrib_frac <- inf[order(-spearman_contribution)][seq_len(k5), sum(spearman_contribution)] / rho_all
summ <- data.table(removal = c("top 5% by |influence|: share of total Spearman statistic (sum of rank-product contributions / rho)",
                               "top 5% by contribution (upper bound for any 5% of pairs): share of total"),
                   n_removed = k5, n_left = NA_integer_, rho_after = c(top5_infl_frac, top5_contrib_frac))
rem_out <- rbind(rem, summ)

## calibration: what a homogeneous, non-concentrated correlation of the same size looks like.
## Gaussian copula with Spearman rho = rho_all, n pairs, 200 simulations; pairs ordered by their
## rank-product contribution (the quantity that sums to rho).
rp <- 2 * sin(pi * rho_all / 6)
cal <- t(replicate(200, {
  x <- rnorm(n); y <- rp * x + sqrt(1 - rp^2) * rnorm(n)
  a <- rank(x); b <- rank(y); a <- a - mean(a); b <- b - mean(b)
  cc <- a * b / sqrt(sum(a^2) * sum(b^2)); r <- sum(cc); o <- order(-cc)
  c(share5 = sum(cc[o[1:k5]]) / r,
    rho_rm1 = cor(x[-o[1:ceiling(.01 * n)]], y[-o[1:ceiling(.01 * n)]], method = "spearman"),
    rho_rm5 = cor(x[-o[1:k5]], y[-o[1:k5]], method = "spearman"),
    rho_rm10 = cor(x[-o[1:ceiling(.10 * n)]], y[-o[1:ceiling(.10 * n)]], method = "spearman"))
}))
oc <- order(-contrib)
obs_rm <- sapply(c(.01, .05, .10), function(f) { d <- oc[seq_len(ceiling(f * n))]
  cor(mp$af_pi[-d], mp$ct_pi[-d], method = "spearman") })
calib <- data.table(quantity = c("share of rho in top 5% pairs by contribution", "rho after removing top 1% by contribution",
                                 "rho after removing top 5% by contribution", "rho after removing top 10% by contribution"),
                    observed = c(top5_contrib_frac, obs_rm),
                    null_mean = colMeans(cal), null_lo95 = apply(cal, 2, quantile, .025),
                    null_hi95 = apply(cal, 2, quantile, .975),
                    note = "null = Gaussian copula, same n and rho, 200 sims (calibration, not a test of the data)")
fwrite(calib, "output/table/rev_b6_crossgenus_concentration_null.csv")
print(calib)
inf[, section := "pair"]
fwrite(inf[, !"section"], "output/table/rev_b6_crossgenus_influence.csv")
fwrite(cbind(rem_out, overall_rho = rho_all, overall_n = n),
       "output/table/rev_b6_crossgenus_influence_removal.csv")
msg("jackknife: max |influence| = %.5f ; sd = %.6f", max(abs(infl)), sd(infl))
print(rem_out)
print(inf[1:20, .(rank_abs_influence, af_locus, ct_locus, product, influence = signif(influence, 3),
                  af_pct = round(af_pct, 2), ct_pct = round(ct_pct, 2))], nrows = 25)

## ---------------------------------------------------------------- 4. figure
pdf("output/figure/rev_b6_crossgenus_by_geneclass.pdf", width = 11, height = 12)
layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE), heights = c(1.5, 1))
d <- res[order(role != "class" & role != res$role[1], spearman_rho)]
d <- res[order(-(res$role %in% c("class", "class (parent of ko01001-ko01009/ko00199; overlaps them)")), spearman_rho)]
d <- rbind(d[!grepl("^reference", role)][order(spearman_rho)], d[grepl("^reference", role)])
ny <- nrow(d)
par(mar = c(4.5, 21, 3, 6))
plot(NA, xlim = c(min(-0.1, d$ci_lo95), max(d$ci_hi95) + 0.02), ylim = c(0.5, ny + 0.5), yaxt = "n",
     xlab = "Spearman rho (A. fumigatus vs C. tropicalis constraint), 95% bootstrap CI", ylab = "",
     main = sprintf("A. Cross-genus constraint correlation by KEGG BRITE class (n >= %d)\nheterogeneity permutation p = %.3f", MIN_N, het_p))
abline(v = rho_all, lty = 2, col = "firebrick", lwd = 1.5); abline(v = 0, col = "grey70")
rf <- grepl("^reference", d$role)
segments(d$ci_lo95, seq_len(ny), d$ci_hi95, seq_len(ny), col = ifelse(rf, "grey50", "black"))
points(d$spearman_rho, seq_len(ny), pch = ifelse(rf, 1, 19), cex = 0.5 + 0.9 * sqrt(d$n_pairs / max(d$n_pairs)))
axis(2, at = seq_len(ny), labels = sprintf("%s  n=%d", sub(" \\(ko", "\n(ko", d$class) |> sub(pattern = "\n.*", replacement = ""),
                                              d$n_pairs), las = 1, cex.axis = 0.6)
mtext(sprintf("p_BH=%s", ifelse(is.na(d$p_adj_BH), "ref", formatC(d$p_adj_BH, digits = 2, format = "g"))),
      side = 4, at = seq_len(ny), las = 1, cex = 0.5, line = 0.5)
legend("bottomright", c(sprintf("overall rho = %.3f (n = %d)", rho_all, n), "reference rows (open)"),
       lty = c(2, NA), pch = c(NA, 1), col = c("firebrick", "grey50"), bty = "n", cex = 0.8)

o <- order(inf$rank_abs_influence)
par(mar = c(4.5, 4.5, 3, 1))
plot(seq_len(n), inf$influence[o], pch = 16, cex = 0.4, col = "grey40",
     xlab = "pairs ranked by |influence|", ylab = "influence = rho - rho(leave one out)",
     main = "B. Leave-one-pair-out influence")
points(1:20, inf$influence[o][1:20], pch = 16, col = "firebrick", cex = 0.7)
abline(h = 0, col = "grey70"); abline(v = k5, lty = 3)
mtext(sprintf("max |influence| = %.4f of rho = %.3f", max(abs(infl)), rho_all), side = 3, line = -1.2, cex = 0.7)

fr <- c(0, .01, .05, .10)
ya <- c(rho_all, rem[removal == "top 1% by abs_influence", rho_after], rem[removal == "top 5% by abs_influence", rho_after],
        rem[removal == "top 10% by abs_influence", rho_after])
yb <- c(rho_all, rem[removal == "top 1% by influence", rho_after], rem[removal == "top 5% by influence", rho_after],
        rem[removal == "top 10% by influence", rho_after])
plot(fr * 100, ya, type = "b", pch = 19, ylim = range(c(ya, yb, 0.2)), xlab = "% most influential pairs removed",
     ylab = "overall Spearman rho", main = "C. rho after removing influential pairs")
lines(fr * 100, yb, type = "b", pch = 17, col = "firebrick")
legend("bottomleft", c("by |influence|", "by signed influence (supportive pairs only)"),
       pch = c(19, 17), col = c("black", "firebrick"), bty = "n", cex = 0.8)
dev.off()
msg("done")
