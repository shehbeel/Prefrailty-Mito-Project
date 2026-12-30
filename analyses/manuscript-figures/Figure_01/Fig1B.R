# Fig1B: Physical function in discovery-cohort older adults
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

m <- meta(COHORT[1]) %>% filter(condition!="young")
n <- m %>% count(Group)
group_labels <- setNames(sprintf("%s\n(n=%d)",n$Group,n$n),as.character(n$Group))
d <- m %>% select(Group,StudyID,Grip,SPPB,WalkSpeed) %>%
  pivot_longer(c(Grip,SPPB,WalkSpeed),names_to="Measure",values_to="Value") %>%
  mutate(Measure=factor(Measure,levels=c("Grip","SPPB","WalkSpeed"),
    labels=c("Grip strength\n(kg)","SPPB\n(score)","Walking speed\n(m/s)")))
panel <- ggplot(d,aes(Group,Value,colour=Group,fill=Group))+
  geom_boxplot(width=.55,alpha=.17,outlier.shape=NA,linewidth=.55)+
  geom_point(position=position_jitter(width=.14,height=0,seed=41),alpha=.68,size=1.5)+
  facet_wrap(~Measure,scales="free_y",nrow=1)+
  scale_x_discrete(labels=group_labels)+
  scale_colour_manual(values=GROUP_COL,guide="none")+
  scale_fill_manual(values=GROUP_COL,guide="none")+
  labs(x=NULL,y=NULL,caption="GSE144304 older adults; descriptive phenotype.")+
  theme_pub()+theme(axis.text.x=element_text(size=9,angle=0),strip.text=element_text(size=10))
export_panel(panel,"Figure_01","Fig1B",6.2,3.4)
