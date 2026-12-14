# 14a_export_epigenetic_clock_cpgs.R
# Exports the union of published external epigenetic clock CpGs
# (epiTOC 385, epiTOC2 163, epiTOC3 170, HypoClock solo-WCGW 678,
#  epiCMIT 1348 [hyper + hypo], RepliTali 87) to plain text for
# single-pass streaming extraction from GSE256394_BMIQ_all.tsv.gz.

out_dir <- "data/raw/epigenetic_clocks"
e2 <- new.env(); load(file.path(out_dir, "dataETOC2.Rd"), envir = e2)
e3 <- new.env(); load(file.path(out_dir, "dataETOC3.rda"), envir = e3)
ec <- new.env(); load(file.path(out_dir, "EpiCMITcpgs.rda"), envir = ec)
er <- new.env(); load(file.path(out_dir, "Replitali.rda"), envir = er)

cpgs <- unique(c(
  rownames(e2$dataETOC2.l$epiTOC2),
  e2$dataETOC2.l$epiTOC,
  e2$dataETOC2.l[["cm-solo-WCGW"]],
  rownames(e3$dataETOC3.l$epiTOC3),
  as.character(ec$epiCMIT.df$Name),
  setdiff(as.character(er$replitali.cpg.v), "(Intercept)")
))
cpgs <- sort(cpgs[!is.na(cpgs) & nzchar(cpgs)])
writeLines(cpgs, file.path(out_dir, "target_clock_cpgs.txt"))
cat(sprintf("Exported %d unique published clock CpGs (epiCMIT classes: %s)\n",
            length(cpgs),
            paste(names(table(ec$epiCMIT.df$epiCMIT.class)), table(ec$epiCMIT.df$epiCMIT.class), sep = "=", collapse = ", ")))
