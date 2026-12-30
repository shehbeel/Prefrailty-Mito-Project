# Read the SpaceBio human GMT file only.
# Standard GMT format: field 1 = pathway, field 2 = description/category,
# fields 3 onward = gene symbols. Exclude descriptions and blank padding.
read_spacebio <- function(file = file.path(
  "data", "genesets", "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt")) {
  lines <- readLines(file, warn = FALSE)
  fields <- strsplit(lines[nzchar(trimws(lines))], "\t", fixed = TRUE)
  stopifnot(length(fields) > 0, all(lengths(fields) >= 3))

  sets <- lapply(fields, function(x) {
    genes <- trimws(x[-c(1, 2)])
    unique(genes[nzchar(genes)])
  })
  names(sets) <- trimws(vapply(fields, function(x) x[1], character(1)))
  stopifnot(!anyDuplicated(names(sets)), all(nzchar(names(sets))),
            all(lengths(sets) > 0))

  # Audit the supplied mtDNA respiratory pathway: 12 members, including MT-ND1.
  # MT-ND4 is not in this supplied set; do not silently add it.
  mt <- sets[["OXPHOS: mtDNA Complexes"]]
  stopifnot(length(mt) == 12, "MT-ND1" %in% mt)
  sets
}

# Exploratory biologically relevant focus panels. All eligible SpaceBio
# pathways are analyzed by default, not only the focus candidates.
spacebio_focus <- c(
  "OXPHOS" = "SpaceBio::OXPHOS",
  "Respiratory complexes I-IV" = "SpaceBio::OXPHOS: Complex I-IV",
  "OXPHOS and TCA" = "SpaceBio::OXPHOS:OXPHOS+TCA",
  "TCA cycle" = "SpaceBio::Metabolism: TCA Cycle",
  "Oxidative metabolism" = "SpaceBio::Metabolism: Oxidative Metabolosm",
  "Fatty acid oxidation" = "SpaceBio::Metabolism: Fatty Acid Oxidation",
  "mtDNA respiratory complexes" = "SpaceBio::OXPHOS: mtDNA Complexes",
  "Mitochondrial ribosome" = "SpaceBio::OXPHOS: MT-Ribosome",
  "Mitochondrial biogenesis" = "SpaceBio::OXPHOS: MT-Biogenesis",
  "Mitophagy" = "SpaceBio::Mitophagy",
  "Antioxidant defenses" = "SpaceBio::Antioxidant Defenses",
  "ISR targets" = "SpaceBio::ISR: Target-Gene",
  "UPR MT/ER targets" = "SpaceBio::UPR MT/ER: Target-Gene",
  "Cytosolic ribosome" = "SpaceBio::Cyto-Ribosome:",
  "Innate immune" = "SpaceBio::Innate Immune",
  "Adaptive immune" = "SpaceBio::Adaptive Immune",
  "Innate/adaptive immune" = "SpaceBio::Innate / Adaptive / mtDNA/dsRNA Immune",
  "Extracellular matrix" = "SpaceBio::Extracellular Matrix",
  "mtDNA/dsRNA sensing" = "SpaceBio::mtDNA/dsRNA Innate Immune",
  "Senescence induced" = "SpaceBio::Senescence: Induced",
  "PANoptosis" = "SpaceBio::PANoptosis"
)
