# Fig2C: Shared remodeling after training without reversal of mitochondrial NES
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

# Use only the validation cohort here. One baseline comparison provides a
# reference direction; the two exercise contrasts are paired within group.
paths <- c("Extracellular Matrix","Innate Immune","HIF: Selected HIF Target",
           "HIF/mTOR/Glycolysis","OXPHOS","OXPHOS: MT-Ribosome",
           "Metabolism: TCA Cycle","Cyto-Ribosome:")
contrasts <- c(COMPS[4],TRAIN)
d <- heat_data(gsea(),paths,contrasts,COHORT[2]) %>%
  mutate(Column=factor(Comparison,levels=contrasts,
       labels=c("Baseline\nPre/frail vs fit","Fit\nPost vs pre","Pre/frail\nPost vs pre")))
panel <- brief_nes_heatmap(d,caption="Baseline age-adjusted; training contrasts paired.\n* FDR < 0.05 within contrast; NA = not tested.")+
  theme(axis.text.x=element_text(size=9))
export_panel(panel,"Figure_02","Fig2C",5.8,4.5)
