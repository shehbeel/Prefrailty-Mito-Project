# Fig2B: Concordance of the paired exercise pathway response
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

d <- pair_path(gsea(),COHORT[2],COHORT[2],TRAIN[1],TRAIN[2])
panel <- scatter_nes(d,"Fit: post vs pre NES","Pre/frail: post vs pre NES")+
  guides(colour=guide_legend(nrow=2,byrow=TRUE))+
  labs(caption=sprintf("Common pathways: %d; Spearman rho = %.2f.\nBoth significant: %d concordant; %d discordant.",
    nrow(d),cor(d$NES_x,d$NES_y,method="spearman",use="complete.obs"),
    sum(d$Significance=="Concordant"),sum(d$Significance=="Discordant")))
export_panel(panel,"Figure_02","Fig2B",5.1,4.5)
