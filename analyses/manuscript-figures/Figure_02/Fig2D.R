# Fig2D: Selected concordantly upregulated remodeling genes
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

genes <- c("COL4A1","COL4A2","LAMC1","SMOC2","FRZB","ANGPTL2","PFKFB3","TMEM63C")
a <- unique_de(COHORT[2],TRAIN[1]) %>% filter(padj<FDR,log2FoldChange>0)
b <- unique_de(COHORT[2],TRAIN[2]) %>% filter(padj<FDR,log2FoldChange>0)
eligible <- intersect(a$Gene_Symbol,b$Gene_Symbol)
# Only show the selected examples if still significant in BOTH current inputs.
genes <- intersect(genes,eligible)
if(!length(genes)) stop("None of the prespecified exercise genes meets both FDR criteria.")
d <- bind_rows(mutate(a,Comparison=TRAIN[1]),mutate(b,Comparison=TRAIN[2])) %>%
  filter(Gene_Symbol%in%genes) %>%
  mutate(Gene_Symbol=factor(Gene_Symbol,levels=rev(genes)),Comparison=factor(Comparison,levels=TRAIN))
panel <- ggplot(d,aes(log2FoldChange,Gene_Symbol,fill=Comparison))+
  geom_col(position=position_dodge(.74),width=.68)+
  geom_vline(xintercept=0,colour="#AAAAAA",linewidth=.4)+
  scale_fill_manual(values=setNames(unname(GROUP_COL[c("Fit","Pre/frail")]),TRAIN),
                    labels=c("Fit","Pre/frail"))+
  labs(x="log2 fold change (post vs pre)",y=NULL,fill=NULL,
    caption="Selected examples; FDR < 0.05 in both paired contrasts.")+theme_pub()
export_panel(panel,"Figure_02","Fig2D",5.1,4.5)
