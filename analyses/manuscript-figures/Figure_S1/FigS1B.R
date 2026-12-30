# FigS1B: Exploratory adjusted pathway associations with physical function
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

# Use original clinical regression results (rather than recomputing or
# selecting nominally significant results). Show every outcome x pathway
# combination in the story-focused set, irrespective of P value.
all <- rd(file.path(ROOT,"analyses","05-clinical-associations","results",
                    "ALL_clinical_regression_results.csv")) %>%
  filter(Collection=="SpaceBio",Model=="Age_Sex_BMI")
if(!nrow(all)) stop("No SpaceBio Age_Sex_BMI clinical regression results found.")
paths <- c("OXPHOS","Metabolism: TCA Cycle","OXPHOS: MT-Ribosome",
           "Cyto-Ribosome:","ISR: Target-Gene: Anti-oxidant")
outcomes <- c("Grip","SPPB","WalkTime")
olabs <- c("Grip strength\nDifference (kg)","SPPB\nOdds ratio for higher score","Walk time\nTime ratio")
d <- all %>% filter(Pathway%in%paths,Outcome%in%outcomes,Status=="OK",
                    is.finite(Estimate),is.finite(CI_low),is.finite(CI_high)) %>%
  mutate(Path=factor(label_path(Pathway),levels=rev(label_path(paths))),
      Outcome=factor(Outcome,levels=outcomes,labels=olabs))
if(nrow(d)!=length(paths)*length(outcomes)||anyDuplicated(d[c("Pathway","Outcome")]))
  stop("Expected one valid estimate for each selected pathway/clinical outcome.")
nulls <- tibble(Outcome=factor(olabs,levels=olabs),Null=c(0,1,1))
tested <- all %>% filter(is.finite(FDR))
panel <- ggplot(d,aes(Estimate,Path))+
  geom_vline(data=nulls,aes(xintercept=Null),linetype="dashed",colour="#777777",
    linewidth=.45)+
  geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation="y",width=.16,
    colour="#64748B",linewidth=.6)+
  geom_point(size=2.1,colour=COHORT_COL[[COHORT[1]]])+
  facet_wrap(~Outcome,scales="free_x",nrow=1)+
  labs(x=NULL,y=NULL,caption=sprintf("GSE144304: age-, sex-, BMI-adjusted; per 1 SD higher GSVA score; nominal 95%% CIs.\nFull adjusted screen: %d/%d FDR < 0.05; minimum FDR = %.3f. Exploratory.",
    sum(tested$FDR<FDR),nrow(tested),min(tested$FDR)))+
  theme_pub()+theme(strip.text=element_text(size=10),axis.text.x=element_text(size=9))
export_panel(panel,"Figure_S1","FigS1B",10.1,3.8)
