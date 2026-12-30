# FigS1D: Sensitivity of exploratory model fit to covariate adjustment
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

d <- bind_rows(lapply(COHORT,function(c)bind_rows(lapply(c("Age + sex","Age + sex + BMI",if(c==COHORT[2])"Age + sex + BMI + array"),function(a)fit_pair(c,a)$lrt)))) %>%
 pivot_longer(c(Joint,Index),names_to="Model",values_to="P") %>% mutate(Adjustment=factor(Adjustment,levels=rev(c("Age + sex","Age + sex + BMI","Age + sex + BMI + array"))),Score=-log10(P))
panel <- ggplot(d,aes(Score,Adjustment,shape=Model,colour=Cohort))+geom_vline(xintercept=-log10(.05),linetype="dashed",colour="#666666")+
 geom_point(position=position_dodge(width=.5),size=3.6)+scale_colour_manual(values=COHORT_COL)+
 labs(x=expression(-log[10]("LRT P")),y=NULL,shape=NULL,colour=NULL,caption="Nested models vs covariate-only baseline.\nDashed line: nominal P = 0.05.")+theme_pub()
export_panel(panel,"Figure_S1","FigS1D",5.3,4.2)
