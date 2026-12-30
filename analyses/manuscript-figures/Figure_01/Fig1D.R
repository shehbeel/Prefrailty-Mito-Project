# Fig1D: Cross-cohort reproducibility of significant pathway direction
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

# Summarise ALL shared tested pathways, not only the selected heatmap rows.
dat <- gsea()
d <- bind_rows(lapply(COMPS,function(k){
    z <- pair_path(dat,COHORT[1],COHORT[2],k)
    tibble(Comparison=k,Concordant=sum(z$Significance=="Concordant"),
      Discordant=sum(z$Significance=="Discordant"))
  })) %>% pivot_longer(c(Concordant,Discordant),names_to="Direction",values_to="N") %>%
  mutate(Comparison=factor(Comparison,levels=rev(COMPS)),
         Direction=factor(Direction,levels=c("Concordant","Discordant")))
panel <- ggplot(d,aes(N,Comparison,fill=Direction))+
  geom_col(position=position_dodge(.70),width=.66)+
  geom_text(aes(label=N),position=position_dodge(.70),hjust=-.20,size=3.3)+
  scale_fill_manual(values=c(Concordant="#287C79",Discordant=POS))+
  scale_y_discrete(labels=COMP_LAB)+
  scale_x_continuous(expand=expansion(mult=c(0,.12)))+
  labs(x="Pathways significant in both cohorts (FDR < 0.05)",y=NULL,fill=NULL)+theme_pub()
export_panel(panel,"Figure_01","Fig1D",8,3.0)
