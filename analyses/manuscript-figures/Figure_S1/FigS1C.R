# FigS1C: Exploratory cross-cohort mitochondrial joint and index model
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

d <- bind_rows(lapply(COHORT,function(c)fit_pair(c)$coef))%>%mutate(Term=factor(Term,levels=c("Index","MR","TCA"),labels=c("Index (separate model)","Mitoribosome","TCA cycle")))
panel <- ggplot(d,aes(OR,Term,colour=Cohort))+geom_vline(xintercept=1,linetype="dashed",colour="#999999")+
 geom_errorbar(aes(xmin=Lower,xmax=Upper),orientation="y",width=.15,position=position_dodge(width=.5),linewidth=.7)+
 geom_point(position=position_dodge(width=.5),size=3)+scale_colour_manual(values=COHORT_COL)+scale_x_log10(breaks=c(.01,.1,1,10,100))+
 labs(x="Odds ratio (95% Wald CI; log scale)",y=NULL,colour=NULL,caption="Age and sex adjusted; joint TCA and MR model.\nIndex = MR z minus TCA z; fitted separately.")+theme_pub()
export_panel(panel,"Figure_S1","FigS1C",5.5,4.2)
