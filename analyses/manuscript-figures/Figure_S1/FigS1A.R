# FigS1A: Age and sex distribution in both cohorts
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

d <- bind_rows(lapply(COHORT,meta)) %>% mutate(Sex=recode(sex,m="Male",f="Female"))
panel <- ggplot(d,aes(Group,age,fill=Group)) + geom_boxplot(width=.55,alpha=.24,outlier.shape=NA,colour="#333333")+
 geom_point(aes(shape=Sex,colour=Group),position=position_jitter(width=.14,height=0,seed=42),size=1.8,alpha=.75)+
 facet_grid(.~Cohort)+scale_colour_manual(values=GROUP_COL,guide="none")+scale_fill_manual(values=GROUP_COL,guide="none")+
 scale_shape_manual(values=c(Male=16,Female=17))+labs(x=NULL,y="Age (years)",shape=NULL)+theme_pub()
export_panel(panel,"Figure_S1","FigS1A",9.0,3.5)
