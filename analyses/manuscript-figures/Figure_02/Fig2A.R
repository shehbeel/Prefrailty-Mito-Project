# Fig2A: Overlap of significant paired training-responsive genes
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

a <- unique_de(COHORT[2],TRAIN[1])
b <- unique_de(COHORT[2],TRAIN[2])
fit <- filter(a,!is.na(padj),padj<FDR) %>% select(Gene_Symbol,log2FoldChange)
frail <- filter(b,!is.na(padj),padj<FDR) %>% select(Gene_Symbol,log2FoldChange)
z <- inner_join(fit,frail,by="Gene_Symbol",suffix=c("_fit","_frail"))
d <- tibble(Category=factor(c("Fit only","Shared","Pre/frail only"),
    levels=c("Fit only","Shared","Pre/frail only")),
    N=c(nrow(fit)-nrow(z),nrow(z),nrow(frail)-nrow(z)),
    Fill=c(unname(GROUP_COL["Fit"]),"#6D7785",unname(GROUP_COL["Pre/frail"])))
n_fit <- n_distinct(rd(data_path(COHORT[2],"de-analysis","fit_paired_metadata.csv"))$subject_id)
n_frail <- n_distinct(rd(data_path(COHORT[2],"de-analysis","frail_paired_metadata.csv"))$subject_id)
panel <- ggplot(d,aes(Category,N,fill=Fill))+
  geom_col(width=.63)+geom_text(aes(label=scales::comma(N)),vjust=-.35,size=3.7)+
  scale_fill_identity()+scale_y_continuous(expand=expansion(mult=c(0,.16)),labels=scales::label_comma())+
  labs(x=NULL,y="Significant genes (FDR < 0.05)",
    caption=sprintf("Paired: fit n=%d; pre/frail n=%d.\nShared genes: %d concordant; %d discordant.",
     n_fit,n_frail,sum(z$log2FoldChange_fit*z$log2FoldChange_frail>0),
     sum(z$log2FoldChange_fit*z$log2FoldChange_frail<0)))+theme_pub()
export_panel(panel,"Figure_02","Fig2A",5.0,4.1)
