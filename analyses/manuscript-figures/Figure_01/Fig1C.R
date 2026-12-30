# Fig1C: Conserved mitochondrial aging versus heterogeneous older-group differences
# Locate shared project configuration without relying on setwd().
if (!exists("ROOT", inherits=TRUE) || !exists("export_panel", mode="function", inherits=TRUE) ||
    !identical(get0("PREFRAIL_LAYOUT_VERSION", inherits=TRUE), "prefrailty-brief-report-v4-base-pdf")) {
  args0 <- commandArgs(FALSE)
  script0 <- sub("^--file=", "", grep("^--file=", args0, value=TRUE))
  dirs0 <- unique(c(Sys.getenv("PREFRAIL_FIGURE_ROOT"),getwd(),if(length(script0)) dirname(normalizePath(script0[1],mustWork=FALSE))))
  found0 <- NULL
  for (d0 in dirs0[nzchar(dirs0)]) {
    d0 <- normalizePath(d0,mustWork=FALSE)
    repeat {
      if(file.exists(file.path(d0,"utils","prefrailty_figure_helpers.R")) && dir.exists(file.path(d0,"analyses","manuscript-figures"))) {found0 <- d0; break}
      p0 <- dirname(d0); if(identical(p0,d0)) break; d0 <- p0
    }
    if(!is.null(found0)) break
  }
  if(is.null(found0)) stop("Set PREFRAIL_FIGURE_ROOT to the extracted project folder.")
  source(file.path(found0,"utils","prefrailty_figure_helpers.R"))
}

# A single integrated matrix replaces the separate aging, unadjusted
# older-group and age-adjusted heatmaps. Select nonredundant story pathways.
paths <- c("OXPHOS","OXPHOS: Complex I-IV","Metabolism: TCA Cycle",
           "OXPHOS: MT-Ribosome","Mitophagy","Cyto-Ribosome:",
           "ISR: Target-Gene","Innate / Adaptive / mtDNA/dsRNA Immune",
           "Extracellular Matrix")
contrast_labels <- setNames(c("Fit vs young","Pre/frail vs young",
  "Pre/frail vs fit\n(unadjusted)","Pre/frail vs fit\n(age-adjusted)"), COMPS)
d <- heat_data(gsea(),paths,COMPS) %>%
  mutate(Column=factor(Cohort,levels=COHORT,labels=c("D","V")))
panel <- brief_nes_heatmap(d,facet=TRUE,facet_labels=contrast_labels,
  caption="D: GSE144304; V: GSE117525. * FDR < 0.05 within contrast; NA = not tested.")
export_panel(panel,"Figure_01","Fig1C",10.1,4.2)
