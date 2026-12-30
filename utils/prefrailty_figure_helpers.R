# Shared publication theme, input access and plotting utilities.
# Set PREFRAIL_FIGURE_ROOT or run from anywhere using Rscript /path/to/script.R.
find_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", grep("^--file=", a, value=TRUE))
  starts <- unique(c(Sys.getenv("PREFRAIL_FIGURE_ROOT"), getwd(),
                     if(length(f)) dirname(normalizePath(f[1], mustWork=FALSE))))
  for (x in starts[nzchar(starts)]) {
    x <- normalizePath(x, mustWork=FALSE)
    repeat {
      if(file.exists(file.path(x,"utils","prefrailty_figure_helpers.R")) && dir.exists(file.path(x,"analyses","manuscript-figures"))) return(x)
      parent <- dirname(x); if(identical(parent,x)) break; x <- parent
    }
  }
  stop("Cannot locate figure project; set PREFRAIL_FIGURE_ROOT to its folder.")
}
ROOT <- find_root()
PREFRAIL_LAYOUT_VERSION <- "prefrailty-brief-report-v4-base-pdf"
pkgs <- c("ggplot2","dplyr","tidyr","readr","patchwork","scales")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Missing R packages: ", paste(missing,collapse=", "), ". Run install.packages() as documented.")
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork); library(scales)})
options(dplyr.summarise.inform=FALSE)
BASE_SIZE <- 12; AXIS_SIZE <- 10.5; LEGEND_SIZE <- 10
FDR <- 0.05
COHORT <- c("GSE144304","GSE117525")
COHORT_COL <- c(GSE144304="#3C5488", GSE117525="#D55E00")
GROUP_COL <- c(Young="#7297B5", Fit="#287C79", "Pre/frail"="#B9363E")
NEG <- "#315A9A"; POS <- "#B9363E"; NS <- "#9CA3AF"
COMPS <- c("Fit_vs_Young","Frail_vs_Young","Frail_vs_Fit","Frail_vs_Fit_age_adjusted")
COMP_LAB <- setNames(c("Fit vs young","Pre/frail vs young","Pre/frail vs fit","Pre/frail vs fit\n(age-adjusted)"), COMPS)
TRAIN <- c("Fit_Post_vs_Pre","Frail_Post_vs_Pre")
TRAIN_LAB <- setNames(c("Fit: post vs pre","Pre/frail: post vs pre"),TRAIN)
theme_pub <- function(base_size=BASE_SIZE) theme_classic(base_size=base_size, base_family="sans") +
  theme(axis.text=element_text(size=AXIS_SIZE,colour="#252525"),axis.title=element_text(size=11.5),
        strip.background=element_blank(),strip.text=element_text(size=10.5,face="bold"),
        legend.position="bottom",legend.text=element_text(size=LEGEND_SIZE),legend.title=element_text(size=10.5),
        plot.caption=element_text(size=8.5,hjust=0,colour="#555555"),
        plot.margin=margin(7,9,7,7),panel.spacing=grid::unit(.65,"lines"))
rd <- function(path) {if(!file.exists(path)) stop("Missing input: ",path); readr::read_csv(path,show_col_types=FALSE,progress=FALSE, name_repair="minimal")}
# Input tables are the existing outputs of the numbered upstream analyses.
# GSE144304 results live directly under results/; GSE117525 results use a
# cohort subdirectory, with an additional baseline/ directory for GSVA.
data_path <- function(cohort,type,file) {
  if (!cohort %in% COHORT) stop("Unknown cohort: ",cohort)
  analysis_dirs <- c("de-analysis"="01-de-analysis", "fgsea"="02-fgsea", "gsva"="03-gsva")
  if (!type %in% names(analysis_dirs)) stop("Unknown result type: ",type)
  p <- file.path(ROOT,"analyses",unname(analysis_dirs[[type]]),"results")
  if (cohort == "GSE117525") {
    p <- file.path(p,cohort)
    if (type == "gsva") p <- file.path(p,"baseline")
  }
  file.path(p,file)
}
fgsea <- function(c) rd(data_path(c,"fgsea","ALL_fgsea_merged_results.csv")) %>% mutate(Cohort=c)
gsea <- function() bind_rows(lapply(COHORT,fgsea))
de <- function(c,contrast) rd(data_path(c,"de-analysis",paste0(contrast,"_DE_results.csv")))
# For cross-platform gene-level comparisons, retain one symbol with largest |stat|, deterministic ties.
unique_de <- function(c,contrast) de(c,contrast) %>% filter(!is.na(Gene_Symbol),Gene_Symbol!="",is.finite(stat),is.finite(log2FoldChange)) %>%
  arrange(desc(abs(stat)),Gene_Symbol,desc(abs(log2FoldChange))) %>% distinct(Gene_Symbol,.keep_all=TRUE)
meta <- function(c) {
 d <- rd(data_path(c,"gsva","GSVA_clinical_metadata.csv"))
 if(c==COHORT[1]) d <- d %>% rename(condition=Condition,age=Age,sex=Sex) %>% mutate(sex=if_else(sex=="male","m","f"),visit="pre",array_series=NA_character_)
 d %>% mutate(Cohort=c,Group=factor(recode(condition,young="Young",fit="Fit",frail="Pre/frail"),levels=names(GROUP_COL)))
}
score <- function(c) {
  s <- rd(data_path(c,"gsva","GSVA_scores.csv")); stopifnot(!anyDuplicated(s$StudyID))
  m <- meta(c);stopifnot(!anyDuplicated(m$StudyID),setequal(s$StudyID,m$StudyID))
  inner_join(m,s,by="StudyID")
}
path_dict <- tibble::tribble(
 ~pathway, ~Label, ~Module,
 "OXPHOS","OXPHOS","Bioenergetics",
 "OXPHOS:OXPHOS+TCA","OXPHOS + TCA","Bioenergetics",
 "OXPHOS: Complex I-IV","Respiratory complexes I-IV","Bioenergetics",
 "OXPHOS: Complex I","Complex I","Bioenergetics",
 "OXPHOS: Complex II","Complex II","Bioenergetics",
 "OXPHOS: Complex III","Complex III","Bioenergetics",
 "OXPHOS: Complex IV","Complex IV","Bioenergetics",
 "OXPHOS: Complex V","Complex V","Bioenergetics",
 "OXPHOS: mtDNA Complexes","mtDNA complexes","Bioenergetics",
 "Metabolism: Oxidative Metabolosm","Oxidative metabolism","Bioenergetics",
 "Metabolism: TCA Cycle","TCA cycle","Bioenergetics",
 "Metabolism: Glycolysis","Glycolysis","Bioenergetics",
 "Metabolism: Coq Synthesis","CoQ synthesis","Bioenergetics",
 "OXPHOS: MT-Ribosome","Mitochondrial ribosome","Protein homeostasis",
 "OXPHOS: MT-Ribosome Subunits","Mitoribosomal subunits","Protein homeostasis",
 "Mitophagy","Mitophagy","Protein homeostasis",
 "Cytosolic Protein Import","Cytosolic protein import","Protein homeostasis",
 "Global Translation","Global translation","Protein homeostasis",
 "Cyto-Ribosome:","Cytosolic ribosome","Protein homeostasis",
 "Cyto-Ribosome: Subunits: 60S","Cytosolic 60S subunit","Protein homeostasis",
 "ISR: Target-Gene","ISR target genes","Stress response",
 "ISR: Target-Gene: Anti-oxidant","ISR antioxidant targets","Stress response",
 "Senescence: Induced","Senescence-induced genes","Stress response",
 "HIF: Selected HIF Target","HIF target genes","Stress response",
 "HIF/mTOR/Glycolysis","HIF/mTOR/glycolysis","Stress response",
 "Innate / Adaptive / mtDNA/dsRNA Immune","Combined immune","Immune / ECM",
 "Innate Immune","Innate immune","Immune / ECM",
 "Adaptive Immune","Adaptive immune","Immune / ECM",
 "mtDNA/dsRNA Innate Immune: MAVS singlesome","MAVS-related signature","Immune / ECM",
 "mtDNA/dsRNA Innate Immune: NFKB-Signaling","NF-kB signaling","Immune / ECM",
 "Extracellular Matrix","Extracellular matrix","Immune / ECM",
 "PANoptosis","PANoptosis signature","Stress response")
label_path <- function(p) dplyr::coalesce(path_dict$Label[match(p,path_dict$pathway)],p)
# Explicitly display an untested pathway as NA, not NES=0.
heat_data <- function(input, paths, contrasts, cohorts=COHORT) {
  d <- expand_grid(pathway=paths,Comparison=contrasts,Cohort=cohorts) %>% left_join(input,by=c("pathway","Comparison","Cohort")) %>%
    mutate(Label=factor(label_path(pathway),levels=rev(label_path(paths))), Comparison=factor(Comparison,levels=contrasts),
           Cohort=factor(Cohort,levels=cohorts), Mark=case_when(is.na(NES)~"NA",!is.na(padj)&padj<FDR~"*",TRUE~""))
  d
}
pair_path <- function(d,c1,c2,contrast1,contrast2=contrast1) {
  a <- filter(d,Cohort==c1,Comparison==contrast1); b <- filter(d,Cohort==c2,Comparison==contrast2)
  inner_join(a,b,by="pathway",suffix=c("_x","_y")) %>% mutate(Significance=case_when(padj_x<FDR&padj_y<FDR&NES_x*NES_y>0~"Concordant",
    padj_x<FDR&padj_y<FDR&NES_x*NES_y<0~"Discordant",TRUE~"Not both significant"))
}
scatter_nes <- function(d,xlab,ylab,labels=character()) {
 r <- cor(d$NES_x,d$NES_y,use="complete.obs")
 rr <- cor(d$NES_x,d$NES_y,method="spearman",use="complete.obs")
 lim <- ceiling(max(abs(c(d$NES_x,d$NES_y)),na.rm=TRUE))
 ggplot(d,aes(NES_x,NES_y,colour=Significance)) + geom_hline(yintercept=0,colour="#CCCCCC",linewidth=.4)+geom_vline(xintercept=0,colour="#CCCCCC",linewidth=.4)+
   geom_abline(slope=1,intercept=0,linetype="dashed",colour="#999999",linewidth=.4)+geom_point(size=2.7,alpha=.88)+
   scale_colour_manual(values=c(Concordant="#287C79",Discordant=POS,"Not both significant"=NS),drop=FALSE) +
   coord_equal(xlim=c(-lim,lim),ylim=c(-lim,lim),expand=TRUE) + labs(x=xlab,y=ylab,colour=NULL,
     caption=sprintf("Common pathways: %d; Pearson r = %.2f; Spearman rho = %.2f.",nrow(d),r,rr)) + theme_pub()
}
export_panel <- function(p,fig,panel,w,h) {
  dir <- file.path(ROOT,"analyses","manuscript-figures",fig,"results"); dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  f <- file.path(dir,panel)
  ggplot2::ggsave(
    filename = paste0(f, ".pdf"),
    plot = p,
    device = "pdf",
    width = w,
    height = h,
    units = "in",
    bg = "white",
    limitsize = FALSE,
    useDingbats = FALSE
  )
  invisible(p)
}
score_older <- function(c) {
  d <- score(c) %>% filter(condition!="young") %>% mutate(case=as.integer(condition=="frail"), male=as.integer(sex=="m"), age_c=age-mean(age,na.rm=TRUE),
    TCA=as.numeric(scale(.data[["SpaceBio::Metabolism: TCA Cycle"]])), MR=as.numeric(scale(.data[["SpaceBio::OXPHOS: MT-Ribosome"]])), Index=MR-TCA)
  if(c==COHORT[2]) d$array_series <- factor(d$array_series)
  d
}
fit_pair <- function(c, adjustment=c("Age + sex","Age + sex + BMI","Age + sex + BMI + array")) {
 adjustment <- match.arg(adjustment)
 if(c==COHORT[1]&&grepl("array",adjustment)) stop("Array adjustment unavailable in discovery")
 vars <- c("age_c","male",if(grepl("BMI",adjustment)) "BMI",if(grepl("array",adjustment)) "array_series")
 d <- score_older(c); d <- d[complete.cases(d[,c("case","TCA","MR","Index",vars)]),]
 base <- glm(reformulate(vars,response="case"),data=d,family=binomial)
 joint <- update(base,.~.+TCA+MR); index <- update(base,.~.+Index)
 pull <- function(mod,terms) {
   cf <- coef(summary(mod)); est <- cf[terms,"Estimate"]; se <- cf[terms,"Std. Error"]
   tibble(Term=terms,OR=exp(est),Lower=exp(est-1.96*se),Upper=exp(est+1.96*se),P=cf[terms,"Pr(>|z|)"])
 }
 lr <- function(mod) {l <- anova(base,mod,test="LRT"); tail(l[["Pr(>Chi)"]],1)}
 list(coef=bind_rows(pull(joint,c("TCA","MR")),pull(index,"Index"))%>%mutate(Cohort=c,Adjustment=adjustment,N=nrow(d),Cases=sum(d$case)),
      lrt=tibble(Cohort=c,Adjustment=adjustment,N=nrow(d),Cases=sum(d$case),Joint=lr(joint),Index=lr(index)))
}

# Compact, numerically annotated NES heatmap with a fixed shared scale.
# The input Column factor controls the x-axis. Each contrast has its own FDR.
brief_nes_heatmap <- function(d, facet=FALSE, facet_labels=NULL,
                              caption="* FDR < 0.05; NA = not tested.") {
  if (anyDuplicated(d[c("pathway","Comparison","Cohort")]))
    stop("Duplicate pathway/contrast/cohort rows in fgsea input.")
  d <- d %>% mutate(Tile=if_else(is.na(NES),"NA",sprintf("%.2f%s",NES,Mark)),
                    Text=if_else(!is.na(NES)&abs(NES)>=2.3,"white","dark"))
  # Fixed legend across main figures; out-of-range values retain exact tile labels.
  p <- ggplot(d,aes(Column,Label,fill=NES))+
    geom_tile(colour="white",linewidth=.45)+
    geom_text(aes(label=Tile,colour=Text),size=3.0,show.legend=FALSE)+
    scale_colour_manual(values=c(white="white",dark="#222222"))+
    scale_fill_gradient2(low=NEG,mid="white",high=POS,midpoint=0,
      limits=c(-4,4),breaks=c(-4,-2,0,2,4),oob=scales::squish,
      na.value="#D9DDE2",name="NES",
      guide=guide_colorbar(barwidth=grid::unit(2.0,"in"),barheight=grid::unit(.12,"in")))+
    labs(x=NULL,y=NULL,caption=caption)+theme_pub()+
    theme(axis.ticks=element_blank(),axis.line=element_blank(),
      axis.text.x=element_text(angle=0,hjust=.5),panel.spacing.x=grid::unit(.11,"in"),
      legend.margin=margin(0,0,0,0))
  if(facet) p <- p+facet_grid(.~Comparison,labeller=labeller(Comparison=facet_labels))
  p
}

# Assemble the specified panels only, in isolated environments.
assemble_figure <- function(fig, script_prefix, letters, design, widths, heights, w, h) {
    scripts <- paste0(script_prefix, letters, ".R")
    plots <- lapply(scripts,function(f) {
      env <- new.env(parent=globalenv())
      sys.source(file.path(ROOT,"analyses","manuscript-figures",fig,f),envir=env)
      env$panel
    })
    p <- wrap_plots(plots,design=design,widths=widths,heights=heights)+
      plot_annotation(tag_levels="A",theme=theme(plot.tag=element_text(size=14,face="bold")))
    export_panel(p,fig,paste0(fig,"_combined"),w,h)
    invisible(p)
}
