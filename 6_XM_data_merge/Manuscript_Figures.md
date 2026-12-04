Manuscript figures: HIF1A / HIF2A regulated genes
================

- [Input](#input)
  - [Interaction: Kelly vs SK-N-AS /
    SH-SY5Y](#interaction-kelly-vs-sk-n-as--sh-sy5y)
  - [Candidate score](#candidate-score)
- [Figure 0: How the data sets meet](#figure-0-how-the-data-sets-meet)
- [Figure 1: Hypoxia response in Kelly vs SK-N-AS /
  SH-SY5Y](#figure-1-hypoxia-response-in-kelly-vs-sk-n-as--sh-sy5y)
- [Figure 2: Protective or harmful?](#figure-2-protective-or-harmful)
  - [Variant A + B: waterfall](#variant-a--b-waterfall)
  - [Variant A + C: shares against the
    background](#variant-a--c-shares-against-the-background)
- [Figure 3: UMAP](#figure-3-umap)
- [Figure 4: Gene clusters](#figure-4-gene-clusters)
- [Figure 5: The clinical reading](#figure-5-the-clinical-reading)
- [Primary tumours: how hypoxic?](#primary-tumours-how-hypoxic)
  - [Relative: hypoxia programmes across the
    tumours](#relative-hypoxia-programmes-across-the-tumours)
  - [Absolute: between normoxic and hypoxic
    Kelly?](#absolute-between-normoxic-and-hypoxic-kelly)
- [TOP candidates](#top-candidates)
- [Appendix: Figure 1 variants](#appendix-figure-1-variants)
  - [Responding lines (cutoff groups)](#responding-lines-cutoff-groups)
  - [Figure 4: the remaining clusters](#figure-4-the-remaining-clusters)
  - [Variant: rows grouped by responding
    lines](#variant-rows-grouped-by-responding-lines)
  - [Variant: rows grouped by HIF
    list](#variant-rows-grouped-by-hif-list)
- [Export](#export)

Final figures for the manuscript part that follows Xheni’s figures
(RNA-seq overview, CUT&RUN, overlap of core genes). Every figure here is
built from the same gene set: the four HIF-regulated lists from the
Kelly RNA-seq, now including the hypoxia-*repressed* genes. Exploratory
variants live in [Master_Table_Dive.Rmd](Master_Table_Dive.Rmd); this
document only holds what goes into the manuscript, plus the variants
still to be decided. Code blocks are collapsed - click *Code* to expand.

<details>

<summary>

Code
</summary>

``` r
# Attached: dplyr for %>% and tibble(), ggplot2 and patchwork for the plot
# grammar. Everything else is called with pkg::.
library(dplyr)
library(ggplot2)
library(patchwork)
```

</details>

# Input

The four lists (copied from the manuscript folder into
[gene_lists/](gene_lists/)) define the gene set. All of them are Kelly
WT hypoxia DEGs (padj \< 0.05, \|log2FC\| \> 1) whose response depends
on the respective HIF (interaction term in the KO). The annotation -
hazard ratio, literature counts, responses in SK-N-AS and SH-SY5Y -
comes from the master table, the per-sample expression from the VST
cache built in the Dive.

**CUT&RUN filter.** The lists are further restricted to genes with a
HIF1B (ARNT) CUT&RUN peak within 100 kb, i.e. likely direct targets. The
filtered files carry only gene names and Ensembl IDs, so the numbers
(log2FC, interaction term, baseMean) still come from the full lists;
every gene of the filtered files is on the matching full list. The files
map as follows (the two overlap files, `HIF1A_HIF2A_unique_genes` and
`HIF1A_down_HIF2A_GroupIII_shared`, are the intersections of the up- and
of the down-lists and are not needed - genes on two lists are found
below):

| Group | Full list | CUT&RUN-filtered |
|----|----|----|
| HIF1A up | `HIF1a_regulated_DEGs_new_alternative` | `HIF1A_unique_genes_100kb_alternative` |
| HIF1A down | `HIF1a_downregulated_DEGs_positive_interaction_alternative` | `HIF1A_down_unique_genes_100kb_alternative` |
| HIF2A up | `HIF2a_regulated_DEGs_alternative` | `HIF2A_unique_genes_100kb_alternative` |
| HIF2A down | `HIF2a_GroupIII_positive_interaction_WT_down` | `HIF2A_GroupIII_unique_genes_100kb_alternative` |

`use_cutrun` switches the filter; `FALSE` gives the full lists (state of
commit `d608ac3`).

<details>

<summary>

Code
</summary>

``` r
in_dir <- here::here("6_XM_data_merge")
# DESeq2 objects, read only when the interaction or count caches are rebuilt:
# the first of these folders that exists (workstation, then laptop)
gdrive <- Filter(dir.exists, c(
  "/data/charite/kelly_data",
  "/Users/simonkelterborn/Library/CloudStorage/GoogleDrive-simon.kelterborn@gmail.com/Meine Ablage/! OneDrive Charité"))[1]
cache  <- function(f) {
  p <- file.path(in_dir, "cache", f)
  if (!file.exists(p)) stop(f, " missing - knit Master_Table_Dive.Rmd once to build it")
  readRDS(p)
}
master <- cache("master_counts_table.rds")
hm     <- cache("hx_heatmap_vst.rds")    # VST, centered on Nx per line / batch

list_files <- c(`HIF1A up`   = "HIF1a_regulated_DEGs_new_alternative.xlsx",
                `HIF1A down` = "HIF1a_downregulated_DEGs_positive_interaction_alternative.xlsx",
                `HIF2A up`   = "HIF2a_regulated_DEGs_alternative.xlsx",
                `HIF2A down` = "HIF2a_GroupIII_positive_interaction_WT_down.xlsx")
use_cutrun <- TRUE
cutrun_files <- c(`HIF1A up`   = "HIF1A_unique_genes_100kb_alternative.xlsx",
                  `HIF1A down` = "HIF1A_down_unique_genes_100kb_alternative.xlsx",
                  `HIF2A up`   = "HIF2A_unique_genes_100kb_alternative.xlsx",
                  `HIF2A down` = "HIF2A_GroupIII_unique_genes_100kb_alternative.xlsx")

lists <- purrr::imap_dfr(list_files, function(f, grp) {
  d <- readxl::read_xlsx(file.path(in_dir, "gene_lists", f))
  names(d) <- sub("^HIF[12][aA]_interaction", "interaction", names(d))
  tibble(list = grp, Ensembl = d$ensembl_gene_id, symbol_list = d$gene_symbol,
         log2FC = d$WT_Hx_log2FC, padj = d$WT_Hx_padj, baseMean = d$baseMean,
         int_log2FC = d$interaction_log2FC)
}) %>%
  dplyr::mutate(hif = sub(" .*", "", list), dir = sub(".* ", "", list),
                list = factor(list, levels = names(list_files)))
n_full <- table(lists$list)
lists_full <- lists        # before the CUT&RUN filter, for Figure 0

if (use_cutrun) {
  cutrun <- purrr::imap_dfr(cutrun_files, function(f, grp)
    tibble(list = grp, Ensembl = readxl::read_xlsx(file.path(in_dir, "gene_lists", f))$ensembl_gene_id))
  # every filtered gene must be on its full list, or the numbers would be missing
  stopifnot(nrow(dplyr::anti_join(cutrun, lists %>% dplyr::mutate(list = as.character(list)),
                                  by = c("list", "Ensembl"))) == 0)
  lists <- lists %>% dplyr::semi_join(cutrun %>% dplyr::mutate(list = factor(list, levels = names(list_files))),
                                      by = c("list", "Ensembl"))
}

tab(lists %>% dplyr::count(list, name = "genes") %>%
      dplyr::mutate(`full list` = as.integer(n_full[as.character(list)])) %>%
      dplyr::mutate(`log2FC range` = sapply(split(lists$log2FC, lists$list), function(x)
                      sprintf("%.1f to %.1f", min(x), max(x)))),
    paste0("The four gene lists", if (use_cutrun) " (CUT&RUN-filtered)"))
```

</details>

**The four gene lists (CUT&RUN-filtered)**

| list       | genes | full list | log2FC range |
|:-----------|------:|----------:|:-------------|
| HIF1A up   |   142 |       378 | 1.0 to 12.1  |
| HIF1A down |    12 |        75 | -4.0 to -1.1 |
| HIF2A up   |   516 |      1354 | 1.0 to 13.1  |
| HIF2A down |   126 |       515 | -5.0 to -1.0 |

24 genes are on two lists: 23 on both up-lists and 1 on both down-lists,
never on an up- and a down-list. Below, every gene appears once, as
`HIF1A`, `HIF2A` or `HIF1A+HIF2A`; Figure 2 instead counts the
`HIF1A+HIF2A` genes on both of their lists.

<details>

<summary>

Code
</summary>

``` r
hif_levels <- c("HIF1A", "HIF1A+HIF2A", "HIF2A")
grp6_levels <- c(paste(hif_levels, "up"), paste(hif_levels, "down"))
hif_cols <- c(HIF1A = "#F8766D", `HIF1A+HIF2A` = "#8E7CC3", HIF2A = "#00BFC4")

genes <- lists %>%
  dplyr::group_by(Ensembl) %>%
  dplyr::summarise(hif = ifelse(dplyr::n() > 1, "HIF1A+HIF2A", hif[1]),
                   dir = dir[1], symbol_list = symbol_list[1],
                   log2FC = log2FC[1], baseMean = baseMean[1],
                   # KO effect: on two lists, the stronger of the two interaction terms
                   int_log2FC = int_log2FC[which.max(abs(int_log2FC))], .groups = "drop") %>%
  dplyr::left_join(master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>%
                     dplyr::select(Ensembl, symbol, HR, p_value_HR, HR_risk,
                                   pubmed_total, pubmed_hypoxia,
                                   Kelly.Hx.vs.Nx.log2FoldChange, Kelly.Hx.vs.Nx.padj,
                                   log2FC_SKNAS, padj_SKNAS, log2FC_SHSY5Y, padj_SHSY5Y),
                   by = "Ensembl") %>%
  dplyr::mutate(
    hif   = factor(hif, levels = hif_levels),
    dir   = factor(dir, levels = c("up", "down")),
    grp6  = factor(paste(hif, dir), levels = grp6_levels),
    # Plot label: master symbol, else the list symbol; unannotated loci get none.
    label = dplyr::coalesce(symbol, symbol_list),
    label = ifelse(is.na(label) | grepl("^ENSG", label), NA, label))

tab(as.data.frame.matrix(table(genes$hif, genes$dir)) %>% tibble::rownames_to_column("HIF"),
    paste0("Genes per HIF and direction (", nrow(genes), " unique genes)"))
```

</details>

**Genes per HIF and direction (772 unique genes)**

| HIF         |  up | down |
|:------------|----:|-----:|
| HIF1A       | 119 |   11 |
| HIF1A+HIF2A |  23 |    1 |
| HIF2A       | 493 |  125 |

## Interaction: Kelly vs SK-N-AS / SH-SY5Y

Whether a gene responds in Kelly only or in all three lines can be read
from fixed log2FC cutoffs (appendix), but the gap between “DEG” (\> 1)
and “flat” (\<= 0.5) leaves most genes unclear. An interaction term
tests the difference directly: does the hypoxia response in Kelly differ
from the one in SK-N-AS (or SH-SY5Y)? One DESeq2 model on the raw counts
of the Kelly WT samples (31, three projects) and the 12 SK-N-AS /
SH-SY5Y samples, on the genes of both data sets (at least 10 counts in
at least 3 samples):

`~ block + hxK + hxA + hxH`

`block` is one intercept per Kelly project and per baseline line; `hxK`,
`hxA`, `hxH` are the Hx effects in Kelly, SK-N-AS and SH-SY5Y. The
contrasts `hxK - hxA` and `hxK - hxH` are the interaction terms (log2 of
the ratio of the two Hx/Nx ratios). Line and data set are confounded,
but that cancels in the interaction, which compares ratios within each
line; what does not cancel is a difference in the hypoxia protocol
between the two experiments.

An interaction is *significant* when padj \< 0.05 and \|log2\| \> 1.
Groups:

| Group | Definition |
|----|----|
| shared | Kelly DEG; no significant interaction with at least one line, or a baseline line is a DEG too (Kelly stronger counts as shared) |
| Kelly-specific | Kelly DEG; significant interaction with both lines in Kelly’s direction; neither SK-N-AS nor SH-SY5Y a DEG |
| SK/SH-specific | not a Kelly DEG; SK-N-AS or SH-SY5Y a DEG with a significant interaction against Kelly in that line’s direction |
| not testable | Kelly DEG, but no interaction result for one of the lines (gene missing or filtered in one data set) |

Shared and Kelly-specific are list genes; SK/SH-specific are searched
among all genes of the master table.

<details>

<summary>

Code
</summary>

``` r
# Hypoxia DEG: padj < 0.05 and |log2FC| > 1.
deg <- function(l2fc, padj) !is.na(padj) & padj < 0.05 & abs(l2fc) > 1

int_cache <- file.path(in_dir, "cache", "int_kelly_sksh.rds")
if (!file.exists(int_cache)) {
  loadNamespace("DESeq2")
  dk <- readRDS(file.path(gdrive, "dds_filtered_with_metadata.rds"))
  dk <- dk[, dk$genotype == "WT"]
  e <- new.env()
  load(file.path(gdrive, "SKNAS_SHSY5Y.dds"), envir = e)
  db <- e$dds
  ig <- intersect(rownames(dk), rownames(db))
  cd <- data.frame(
    line  = c(rep("Kelly", ncol(dk)), as.character(db$Celltype)),
    cond  = c(as.character(dk$condition), ifelse(db$Condition == "Hypoxia", "Hx", "Nx")),
    block = c(paste0("Kelly_", dk$project), make.names(as.character(db$Celltype))))
  cd <- cd %>% dplyr::mutate(block = factor(block),
                             hxK = as.numeric(line == "Kelly" & cond == "Hx"),
                             hxA = as.numeric(line == "SK-N-AS" & cond == "Hx"),
                             hxH = as.numeric(line == "SH-SY5Y" & cond == "Hx"))
  dds <- DESeq2::DESeqDataSetFromMatrix(
    cbind(DESeq2::counts(dk)[ig, ], DESeq2::counts(db)[ig, ]), cd, ~ block + hxK + hxA + hxH)
  dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 3, ]
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  rn  <- DESeq2::resultsNames(dds)
  ctr <- function(w) {
    v <- setNames(rep(0, length(rn)), rn); v[names(w)] <- w
    as.data.frame(DESeq2::results(dds, contrast = v))
  }
  kA <- ctr(c(hxK = 1, hxA = -1)); kH <- ctr(c(hxK = 1, hxH = -1))
  saveRDS(tibble(Ensembl = rownames(kA),
                 intA_log2FC = kA$log2FoldChange, intA_padj = kA$padj,
                 intH_log2FC = kH$log2FoldChange, intH_padj = kH$padj), int_cache)
}
int_res <- readRDS(int_cache)

# Significant interaction in direction s (Kelly minus baseline line).
int_sig <- function(l2fc, padj, s) !is.na(padj) & padj < 0.05 & abs(l2fc) > 1 & sign(l2fc) == s
int_levels <- c("shared", "Kelly-specific", "SK/SH-specific", "not testable", "other")

genes <- genes %>%
  dplyr::select(-dplyr::any_of(names(int_res)[-1])) %>%
  dplyr::left_join(int_res, by = "Ensembl") %>%
  dplyr::mutate(
    K  = deg(Kelly.Hx.vs.Nx.log2FoldChange, Kelly.Hx.vs.Nx.padj),
    A  = deg(log2FC_SKNAS, padj_SKNAS),
    H  = deg(log2FC_SHSY5Y, padj_SHSY5Y),
    KA = int_sig(intA_log2FC, intA_padj, sign(Kelly.Hx.vs.Nx.log2FoldChange)),
    KH = int_sig(intH_log2FC, intH_padj, sign(Kelly.Hx.vs.Nx.log2FoldChange)),
    int_group = factor(dplyr::case_when(
      K & (is.na(intA_padj) | is.na(intH_padj)) ~ "not testable",
      K & KA & KH & !A & !H                     ~ "Kelly-specific",
      K                                         ~ "shared",
      TRUE                                      ~ "other"), levels = int_levels)) %>%
  dplyr::select(-K, -A, -H, -KA, -KH)

# SK/SH-specific among all genes: the responding line with the stronger
# response gives direction, log2FC and baseMean.
sksh_spec <- master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>%
  dplyr::filter(!Ensembl %in% genes$Ensembl) %>%
  dplyr::inner_join(int_res, by = "Ensembl") %>%
  dplyr::mutate(
    K  = deg(Kelly.Hx.vs.Nx.log2FoldChange, Kelly.Hx.vs.Nx.padj),
    AK = deg(log2FC_SKNAS, padj_SKNAS) & int_sig(intA_log2FC, intA_padj, -sign(log2FC_SKNAS)),
    HK = deg(log2FC_SHSY5Y, padj_SHSY5Y) & int_sig(intH_log2FC, intH_padj, -sign(log2FC_SHSY5Y))) %>%
  dplyr::filter(!K & (AK | HK)) %>%
  dplyr::mutate(use_A = AK & (!HK | abs(log2FC_SKNAS) >= abs(log2FC_SHSY5Y)),
                sk_log2FC   = ifelse(use_A, log2FC_SKNAS, log2FC_SHSY5Y),
                sk_baseMean = ifelse(use_A, baseMean_SKNAS, baseMean_SHSY5Y),
                line = dplyr::case_when(AK & HK ~ "both", AK ~ "SK-N-AS", TRUE ~ "SH-SY5Y"),
                dir  = factor(ifelse(sk_log2FC > 0, "up", "down"), levels = c("up", "down")),
                int_group = factor("SK/SH-specific", levels = int_levels),
                label = ifelse(is.na(symbol) | grepl("^ENSG", symbol), NA, symbol))

tab(dplyr::bind_rows(genes %>% dplyr::select(int_group, dir),
                     sksh_spec %>% dplyr::select(int_group, dir)) %>%
      dplyr::count(int_group, dir) %>%
      tidyr::pivot_wider(names_from = dir, values_from = n, values_fill = 0),
    "Interaction groups by direction (shared, Kelly-specific, not testable, other: list genes; SK/SH-specific: all genes)")
```

</details>

**Interaction groups by direction (shared, Kelly-specific, not testable,
other: list genes; SK/SH-specific: all genes)**

| int_group      |  up | down |
|:---------------|----:|-----:|
| shared         | 381 |   86 |
| Kelly-specific | 245 |   49 |
| SK/SH-specific | 257 |  107 |
| not testable   |   6 |    0 |
| other          |   3 |    2 |

## Candidate score

One score ranks the genes wherever a selection is needed: the genes for
the heatmap, the named genes, and the candidate list at the end. It is a
weighted mean of four percentile ranks (0 = lowest, 1 = highest among
the 772 genes), so the four ingredients are on the same scale regardless
of their units:

| Ingredient | Column | Reading |
|----|----|----|
| hypoxia response | \|log2FC\| Kelly WT (from the lists) | strong effect |
| HIF dependence | \|interaction log2FC\| (from the lists) | strong KO effect: the response depends on the HIF |
| expression | log10 baseMean (from the lists) | robustly measured, relevant amount |
| popularity | log10(`pubmed_total` + 1) | well-studied gene, recognisable to the reader |

`pubmed_total` counts curated gene-to-paper links in NCBI gene2pubmed,
not mentions (see the Dive), so 50 already marks a well-studied gene.
For the 0 genes without a literature record the score is the weighted
mean of the three remaining ingredients - unknown is not scored as zero.
Response and KO effect are correlated (both measure how strongly the
gene reacts), so they share one third of the weight (1/6 each);
expression and popularity get one third each. Popularity counts *for* a
gene here, because the selection is meant to show readers genes they
know; for a novelty-oriented candidate list the sign of that weight
would flip.

<details>

<summary>

Code
</summary>

``` r
# Weighted mean of percentile ranks; a missing ingredient drops out of the
# weights instead of counting as zero.
pct_score <- function(comp, w) {
  wm <- matrix(w, nrow(comp), length(w), byrow = TRUE) * !is.na(comp)
  rowSums(comp * wm, na.rm = TRUE) / rowSums(wm)
}
# Genes of SK-N-AS / SH-SY5Y (no KOs there): response and expression in the
# responding line and popularity, 1/3 each.
line_score <- function(d) pct_score(cbind(dplyr::percent_rank(abs(d$sk_log2FC)),
                                          dplyr::percent_rank(log10(d$sk_baseMean + 1)),
                                          dplyr::percent_rank(log10(d$pubmed_total + 1))),
                                    rep(1/3, 3))

score_w <- c(log2FC = 1/6, KO = 1/6, baseMean = 1/3, popularity = 1/3)

comp <- cbind(log2FC     = dplyr::percent_rank(abs(genes$log2FC)),
              KO         = dplyr::percent_rank(abs(genes$int_log2FC)),
              baseMean   = dplyr::percent_rank(log10(genes$baseMean + 1)),
              popularity = dplyr::percent_rank(log10(genes$pubmed_total + 1)))
genes$score <- pct_score(comp, score_w)

tab(round(cor(comp, method = "spearman", use = "pairwise.complete.obs"), 2) %>%
      as.data.frame() %>% tibble::rownames_to_column(" "),
    "How much the ingredients overlap (Spearman correlation of the percentile ranks)")
```

</details>

**How much the ingredients overlap (Spearman correlation of the
percentile ranks)**

|            | log2FC |    KO | baseMean | popularity |
|:-----------|-------:|------:|---------:|-----------:|
| log2FC     |   1.00 |  0.61 |    -0.22 |      -0.05 |
| KO         |   0.61 |  1.00 |    -0.30 |      -0.03 |
| baseMean   |  -0.22 | -0.30 |     1.00 |       0.42 |
| popularity |  -0.05 | -0.03 |     0.42 |       1.00 |

<details>

<summary>

Code
</summary>

``` r
tab(genes %>% dplyr::filter(!is.na(label)) %>% dplyr::slice_max(score, n = 8) %>%
      dplyr::transmute(gene = label, group = grp6, log2FC = round(log2FC, 1),
                       `KO int.` = round(int_log2FC, 1),
                       baseMean = round(baseMean), pubmed_total, score = round(score, 2)),
    "Highest-scoring genes overall")
```

</details>

**Highest-scoring genes overall**

| gene   | group    | log2FC | KO int. | baseMean | pubmed_total | score |
|:-------|:---------|-------:|--------:|---------:|-------------:|------:|
| EPO    | HIF2A up |   12.5 |    -6.2 |     4152 |         1202 |  0.96 |
| CA9    | HIF1A up |   10.9 |    -6.8 |     2877 |         1333 |  0.94 |
| PFKFB3 | HIF1A up |    5.8 |    -5.3 |     7128 |          390 |  0.93 |
| AQP1   | HIF2A up |    7.7 |    -2.8 |    12405 |          378 |  0.92 |
| BCHE   | HIF2A up |    4.4 |    -4.5 |     2485 |          316 |  0.87 |
| NOD1   | HIF2A up |    3.5 |    -3.7 |     3248 |          515 |  0.87 |
| GPER1  | HIF2A up |    5.6 |    -2.7 |     2112 |          711 |  0.87 |
| FLT1   | HIF2A up |   12.0 |    -8.1 |      275 |         2122 |  0.86 |

# Figure 0: How the data sets meet

One figure for the whole study: every HIF-regulated gene runs from left
to right through what each data set says about it. The ribbons are
coloured by HIF target, so a group can be followed across the axes. The
coloured bar on top names the data set behind each axis:

| Data set | Samples | What it contributes |
|----|----|----|
| Kelly RNA-seq, WT and KOs | Kelly WT 31, HIF1A KO 19, HIF2A KO 16, ARNT KO 14 | which HIF drives the gene (interaction term in the KO), and the direction of the hypoxic response |
| CUT&RUN HIF1B (ARNT), Kelly |  | whether HIF1B binds within 100 kb of the gene, i.e. a likely direct target |
| SK-N-AS and SH-SY5Y | 12 | whether the response is Kelly-specific or shared with the MYCN-non-amplified lines (interaction term across lines) |
| Primary tumour microarray | high-risk neuroblastoma cohort | hazard ratio: does high expression go with better or worse survival |

The first two axes show all 2262 genes of the four full lists, each
once. The CUT&RUN axis splits them; only the genes with a peak are
followed further - they are the gene set of all other figures. HIF
target is taken from the full lists, so a gene on both full lists counts
as `HIF1A+HIF2A` here even if only one list keeps it after the filter.
`not classified` collects `not testable` and `other` (section
*Interaction*); `no data` on the survival axis are the genes missing
from the microarray cohort. Marked: the genes kept by the CUT&RUN filter
(blue), protective (green) and harmful genes (red).

<details>

<summary>

Code
</summary>

``` r
ov_genes <- lists_full %>%
  dplyr::group_by(Ensembl) %>%
  dplyr::summarise(hif = ifelse(dplyr::n() > 1, "HIF1A+HIF2A", hif[1]), dir = dir[1], .groups = "drop") %>%
  dplyr::mutate(hif = factor(hif, levels = hif_levels),
                dir = factor(dir, levels = c("up", "down")),
                # "no peak" first, so it stacks on top and the kept genes continue at the bottom
                cr  = factor(ifelse(Ensembl %in% genes$Ensembl, "HIF1B peak", "no peak"),
                             levels = c("no peak", "HIF1B peak"))) %>%
  dplyr::left_join(genes %>% dplyr::transmute(
    Ensembl,
    int4 = factor(ifelse(int_group %in% c("Kelly-specific", "shared"), as.character(int_group),
                         "not classified"), levels = c("Kelly-specific", "shared", "not classified")),
    prog = factor(dplyr::case_when(is.na(HR)               ~ "no data",
                                   HR_risk == "protective" ~ "protective",
                                   HR_risk == "adverse"    ~ "harmful",
                                   TRUE                    ~ "ns"),
                  levels = c("protective", "ns", "harmful", "no data"))), by = "Ensembl")

ov_axes <- c(dir = "hypoxic response", hif = "HIF target", cr = "CUT&RUN",
             int4 = "cell line context", prog = "survival")
if (!use_cutrun) ov_axes <- ov_axes[names(ov_axes) != "cr"]
ov <- ov_genes %>% dplyr::count(dplyr::across(dplyr::all_of(names(ov_axes)))) %>%
  dplyr::mutate(id = dplyr::row_number())
# Long ("lodes") form: one row per gene group and axis. Genes without a peak
# get no lodes after the CUT&RUN axis, so their ribbons end there.
cr_pos <- match("cr", names(ov_axes))
ov_lodes <- ggalluvial::to_lodes_form(ov, axes = names(ov_axes), key = "axis",
                                      value = "stratum", id = "id") %>%
  dplyr::left_join(ov %>% dplyr::select(id, hif_fill = hif, cr_all = dplyr::any_of("cr")), by = "id") %>%
  dplyr::mutate(pos = as.integer(axis),
                # survival strata coloured: protective green, harmful red
                s_fill = dplyr::case_when(stratum == "protective" ~ "s_protective",
                                          stratum == "harmful"    ~ "s_harmful",
                                          stratum == "HIF1B peak" ~ "s_peak",
                                          TRUE                    ~ "s_other")) %>%
  dplyr::filter(is.na(cr_pos) | !(cr_all %in% "no peak" & pos > cr_pos))

n_tot <- sum(ov$n)
n_out <- if (use_cutrun) sum(ov$n[ov$cr == "no peak"]) else 0
# Data set bar on top, one block per data set
ds <- if (use_cutrun) {
  tibble(xmin = c(0.6, 2.6, 3.6, 4.6), xmax = c(2.4, 3.4, 4.4, 5.4),
         lab = c("Kelly RNA-seq (WT + HIF1A / HIF2A / ARNT KO)", "CUT&RUN HIF1B",
                 "SK-N-AS / SH-SY5Y", "Tumour microarray"),
         fill = c("#B57BB5", "#6A51A3", "#5F7A8F", "#C03A3E"))
} else {
  tibble(xmin = c(0.6, 2.6, 3.6), xmax = c(2.4, 3.4, 4.4),
         lab = c("Kelly RNA-seq (WT + HIF1A / HIF2A / ARNT KO)", "SK-N-AS / SH-SY5Y",
                 "Primary tumour microarray"),
         fill = c("#B57BB5", "#5F7A8F", "#C03A3E"))
}

ggplot(ov_lodes, aes(x = pos, stratum = stratum, alluvium = id, y = n)) +
  # geom_flow (not geom_alluvium): ribbons are merged at every axis, so the
  # picture stays readable; the colour still carries the HIF target across.
  ggalluvial::geom_flow(aes(fill = hif_fill), width = 0.3, alpha = 0.55,
                        curve_type = "sigmoid", aes.bind = "flows", decreasing = NA) +
  ggalluvial::geom_stratum(aes(fill = s_fill), width = 0.3, colour = "grey45",
                           linewidth = 0.3, decreasing = NA) +
  # name and count on two lines, so the label stays inside the box
  geom_text(stat = ggalluvial::StatStratum, decreasing = NA, size = 3.1, lineheight = 0.85,
            aes(label = paste0(after_stat(stratum), "\n", after_stat(count)),
                fontface = ifelse(after_stat(stratum) %in% c("protective", "harmful", "HIF1B peak"),
                                  "bold", "plain"))) +
  { if (use_cutrun) annotate("text", x = cr_pos + 0.3, y = n_tot - n_out / 2, hjust = 0, size = 3.6,
                             colour = "grey35", fontface = "italic",
                             label = paste0(n_out, " genes without a HIF1B peak\nwithin 100 kb ",
                                            "are not followed further")) } +
  geom_rect(data = ds, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = n_tot * 1.05, ymax = n_tot * 1.13, fill = lab),
            show.legend = FALSE) +
  geom_text(data = ds, inherit.aes = FALSE, aes(x = (xmin + xmax) / 2, y = n_tot * 1.09, label = lab),
            colour = "white", fontface = "bold", size = 3.1) +
  scale_fill_manual(values = c(hif_cols, setNames(ds$fill, ds$lab),
                               s_protective = "#A8D5B5", s_harmful = "#F0A9A9", s_peak = "#B9D3EE",
                               s_other = "grey97"),
                    breaks = names(hif_cols), name = "HIF target") +
  scale_x_continuous(breaks = seq_along(ov_axes), labels = unname(ov_axes),
                     expand = expansion(mult = 0.05)) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  coord_cartesian(clip = "off") +
  labs(title = "Every HIF-regulated gene through the data sets",
       subtitle = paste0(n_tot, " genes from the four HIF lists",
                         if (use_cutrun) paste0(", ", n_tot - n_out, " of them with a HIF1B CUT&RUN peak"),
                         "; ribbon width = number of genes, colour = HIF target"),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(),
        axis.text.x = element_text(face = "bold", size = 11.5, colour = "grey15"),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 11, colour = "grey30", margin = margin(t = 2, b = 14)))
```

</details>

**Figure 0. The data sets, gene by gene**

![](Manuscript_Figures_files/figure-gfm/fig0-1.png)<!-- -->

**Survival association does not follow the cell line context (genes with
survival data)**

| int4           | genes | % protective | % ns | % harmful |
|:---------------|------:|-------------:|-----:|----------:|
| Kelly-specific |   247 |           18 |   68 |        14 |
| not classified |     9 |            0 |   89 |        11 |
| shared         |   391 |           17 |   64 |        19 |

# Figure 1: Hypoxia response in Kelly vs SK-N-AS / SH-SY5Y

The heatmap from section 5 of the Dive, now for the HIF-regulated genes:
log2 Hx vs Nx (Hx samples only, every line centered on its own
normoxia), rows grouped by the interaction groups (section
*Interaction*), top to bottom: **Kelly-specific**, **shared** (Kelly
stronger included) and **SK/SH-specific**; `not testable` and `other`
are left out. No HR strip, no primary tumours. The SK/SH-specific genes
are searched in the whole transcriptome; the CUT&RUN filter applies to
the list genes only, as there is no HIF1B CUT&RUN for SK-N-AS and
SH-SY5Y. Two variants, grouped by the cutoff groups and by HIF list, are
in the appendix.

**Row order.** Within each group the rows are split into *clusters* by
direction (induced on top, repressed below, separated by a small gap),
and within a cluster clustered (Ward) on the mean Hx response of all six
panels. The HIF lists are not pre-sorted: the KO columns separate HIF1A
from HIF2A genes by themselves, so the HIF strip still reads as bands.
Clustering on the three lines alone (as in the Dive) mixes them, because
their Hx response in Kelly WT looks alike - the HIFs are told apart only
by the KOs.

**Left strips.** The group strip in the line colours (Kelly-specific in
Kelly’s colour, SK/SH-specific in the baseline lines’ hue); baseMean per
line, and whether the gene is a hypoxia DEG in that line (padj \< 0.05,
\|log2FC\| \> 1; up / down / not / no log2FC), from the master table.

**Example genes.** Six genes, chosen by hand so that Kelly-specific and
shared genes appear with both HIFs: WT1 (Kelly-specific, induced,
HIF1A), ARHGEF28 (Kelly-specific, repressed, HIF2A), EPO (shared,
induced, HIF2A), CA9 (shared, induced, HIF1A), H19 and HIF1A
(SK/SH-specific, induced and repressed). They were picked from the
best-ranked genes of their cluster (half typicality, half candidate
score); a Kelly-specific repressed HIF1A target does not exist after the
CUT&RUN filter. Examples are always named in the heatmap. Shown on the
right as normalized counts, Nx (light) and Hx (dark) for every line, in
the colours of the panel headers. A line joins the Nx and Hx medians of
every line, coloured by that line’s Hx response on the heatmap’s scale.
Counts of SK-N-AS / SH-SY5Y and of the Kelly lines come from two DESeq2
data sets, each normalized on its own (median of ratios); the levels are
comparable in order of magnitude, not exactly.

**Gene set.** At most 1000 rows. With the CUT&RUN-filtered lists every
list gene is shown and the remaining rows are filled with the best
SK/SH-specific genes. With the full lists every group (and HIF list and
direction) is cut to its share of the 1000: list genes by candidate
score, SK/SH-specific genes by the line score (percentile ranks of
\|log2FC\| and baseMean in the responding line and of the popularity,
1/3 each; no KO term - there are no SK-N-AS / SH-SY5Y KOs). Their HIF
strip is grey: they are on no list.

**Named genes.** 50 genes are named, chosen as *typical* for their
group: allocated across the groups by the square root of their size
(large groups get more names, small ones are not left empty), and within
a group ranked half by candidate score and half by how clearly the gene
shows the group’s pattern in the VST response:

| Group | Typical = |
|----|----|
| shared | Kelly and the stronger baseline line both strong (same direction) |
| Kelly-specific | Kelly strong, both baseline lines flat |
| SK/SH-specific | the stronger baseline line strong, Kelly flat |

Within each group up- and down-regulated genes are named in proportion.
The label colour marks the HIF.

<details>

<summary>

Code
</summary>

``` r
hm_panels <- c("SK-N-AS", "SH-SY5Y", "Kelly", "HIF1A KO", "HIF2A KO", "ARNT KO")
hm_lines  <- c("SK-N-AS", "SH-SY5Y", "Kelly")

# Hx response per gene and panel: mean of the Hx samples = log2 vs Nx.
hx_resp_all <- sapply(hm_panels, function(l)
  rowMeans(hm$mat[, hm$cols$line == l & hm$cols$condition == "Hx"]))
hx_resp <- hx_resp_all[, hm_lines]

# Line colours: Kelly and the KOs as in the PCA (XM_SK_compare.Rmd); the two
# baseline lines share one hue in two shades.
line_cols <- c(`SK-N-AS` = "#3F5566", `SH-SY5Y` = "#8DA3B5", Kelly = "#B57BB5",
               `HIF1A KO` = "#4C4FB8", `HIF2A KO` = "#4DAF4A", `ARNT KO` = "#C8922E")
line_names <- c(Kelly = "Kelly WT", setNames(hm_panels[-3], hm_panels[-3]))
hif_cols_hm <- c(hif_cols, `no HIF list` = "grey80")
strip_short <- c(`Kelly + 1 line` = "Kelly + 1", `SK/SH only` = "SK/SH\nonly",
                 `SK/SH-specific` = "SK/SH-\nspecific",
                 `HIF1A+HIF2A up` = "both up", `HIF1A+HIF2A down` = "both down")
hm_title <- "Hypoxic response in MYCN-amplified versus non-amplified neuroblastoma cell lines"
hm_guide <- guide_colourbar(barwidth = unit(6, "lines"), barheight = unit(0.7, "lines"),
                            title.vjust = 0.9)

# How clearly a gene shows the pattern of its group (VST response), for the
# interaction groups and the cutoff groups of the appendix.
typicality <- function(ens, group) {
  r  <- hx_resp[ens, , drop = FALSE]
  aK <- abs(r[, "Kelly"]); aA <- abs(r[, "SK-N-AS"]); aH <- abs(r[, "SH-SY5Y"])
  sA <- sign(r[, "SK-N-AS"]) == sign(r[, "Kelly"]); sH <- sign(r[, "SH-SY5Y"]) == sign(r[, "Kelly"])
  dplyr::case_when(
    group == "shared"                            ~ pmin(aK, pmax(aA * sA, aH * sH)),
    group == "all 3 lines"                       ~ pmin(aK, aA * sA, aH * sH),
    group == "Kelly + 1 line"                    ~ pmin(aK, pmax(aA * sA, aH * sH)) - pmin(aA, aH),
    group %in% c("Kelly-specific", "Kelly only") ~ aK - pmax(aA, aH),
    group %in% c("SK/SH-specific", "SK/SH only") ~ pmax(aA, aH) - aK)
}

# Split n names over groups by sqrt(group size), largest remainder rounding.
alloc <- function(sizes, n) {
  q <- n * sqrt(sizes) / sum(sqrt(sizes))
  k <- floor(q)
  i <- order(q - k, decreasing = TRUE)[seq_len(n - sum(k))]
  k[i] <- k[i] + 1
  setNames(k, names(sizes))
}
pick_typical <- function(d, n) {
  cand <- d %>% dplyr::filter(!is.na(label), !is.na(typical)) %>%
    dplyr::group_by(pattern) %>%
    dplyr::mutate(rank = 0.5 * dplyr::percent_rank(typical) + 0.5 * score) %>%
    dplyr::ungroup()
  k <- alloc(table(droplevels(cand$pattern)), n)
  purrr::imap_dfr(k, function(kk, p) {
    cp <- cand %>% dplyr::filter(pattern == p)
    kd <- alloc(table(droplevels(cp$dir))^2, kk)   # ^2 undoes the sqrt: proportional
    purrr::imap_dfr(kd, function(kx, dx)
      cp %>% dplyr::filter(dir == dx) %>% dplyr::slice_max(rank, n = kx, with_ties = FALSE))
  })
}

# One example per cluster (group x direction, at least 10 genes): the
# best-ranked named gene of the cluster.
pick_examples <- function(top, set) {
  top %>%
    dplyr::inner_join(set %>% dplyr::count(pattern, dir, name = "n_cluster"), by = c("pattern", "dir")) %>%
    dplyr::filter(n_cluster >= 10) %>%
    dplyr::group_by(pattern, dir) %>% dplyr::slice_max(rank, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(subtitle = paste0(gsub("\n", " ", gsub("-\n", "-", dplyr::coalesce(
                                      strip_short[as.character(pattern)], as.character(pattern)))),
                                    ", ", dir, " - ", hif_lab))
}
```

</details>

Normalized counts for the example genes come from the two DESeq2 objects
(`gdrive`); the counts are cached like the VST matrix.

<details>

<summary>

Code
</summary>

``` r
cnt_cache <- file.path(in_dir, "cache", "hx_counts.rds")
# Cached; rebuilt for the old plus the new genes when a requested gene is missing.
load_counts <- function(ens) {
  cnt <- if (file.exists(cnt_cache)) readRDS(cnt_cache)
  if (!is.null(cnt) && all(ens %in% rownames(cnt$mat))) return(cnt)
  ens <- union(rownames(cnt$mat), ens)
  loadNamespace("DESeq2")
  dds_k <- readRDS(file.path(gdrive, "dds_filtered_with_metadata.rds"))
  e <- new.env()
  load(file.path(gdrive, "SKNAS_SHSY5Y.dds"), envir = e)
  norm <- function(d) DESeq2::counts(DESeq2::estimateSizeFactors(d), normalized = TRUE)
  n_k <- norm(dds_k); n_b <- norm(e$dds)
  pad <- function(m) {   # genes missing from one data set stay NA, not 0
    out <- matrix(NA_real_, length(ens), ncol(m), dimnames = list(ens, colnames(m)))
    i <- intersect(ens, rownames(m)); out[i, ] <- m[i, ]; out
  }
  cnt <- list(mat = cbind(pad(n_k), pad(n_b)))
  saveRDS(cnt, cnt_cache)
  cnt
}
cnt <- load_counts(union(genes$Ensembl, sksh_spec$Ensembl))
# Same samples as the heatmap (batches with a normoxia reference).
cnt_cols <- hm$cols %>% dplyr::filter(sample %in% colnames(cnt$mat)) %>%
  dplyr::mutate(line = factor(line, levels = hm_panels),
                condition = factor(condition, levels = c("Nx", "Hx")))
```

</details>

<details>

<summary>

Code
</summary>

``` r
base_means <- master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>%
  dplyr::select(Ensembl, Kelly = baseMean_Kelly, `SK-N-AS` = baseMean_SKNAS,
                `SH-SY5Y` = baseMean_SHSY5Y)

# Hypoxia DEG state per gene and line (master table).
deg_cols <- c(up = "#C03A3E", down = "#4682C4", `not DEG` = "#EFEFEF", `no data` = "grey60")
deg_state <- function(l2fc, padj) dplyr::case_when(
  is.na(l2fc)               ~ "no data",   # padj NA (filtered): not DEG
  deg(l2fc, padj) & l2fc > 0 ~ "up",
  deg(l2fc, padj)            ~ "down",
  TRUE                       ~ "not DEG")
deg_states <- master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>%
  dplyr::transmute(Ensembl,
                   Kelly     = deg_state(Kelly.Hx.vs.Nx.log2FoldChange, Kelly.Hx.vs.Nx.padj),
                   `SK-N-AS` = deg_state(log2FC_SKNAS, padj_SKNAS),
                   `SH-SY5Y` = deg_state(log2FC_SHSY5Y, padj_SHSY5Y)) %>%
  tidyr::pivot_longer(-Ensembl, names_to = "line", values_to = "state")

# Row positions: fixed groups (in `levels` order); within a group one cluster
# per direction (up on top), Ward clustering inside each cluster on the mean
# Hx response of all six panels.
# Gap between groups, half a gap between the two clusters of a group.
hm_rows <- function(ens, split, levels, set) {
  grp <- split[ens]
  g   <- set[match(ens, set$Ensembl), ]
  gap <- max(1, round(length(ens) / 100))
  y <- c(); off <- 0; last <- NULL
  # y runs upwards, so everything is laid out in reverse and the first level
  # ends up on top.
  for (gr in rev(intersect(levels, unique(grp)))) for (d in rev(levels(g$dir))) {
    blk <- ens[grp == gr & g$dir == d]
    if (!length(blk)) next
    if (!is.null(last)) off <- off + if (last == gr) ceiling(gap / 2) else gap
    e <- blk
    if (length(e) > 1)
      e <- e[hclust(dist(hx_resp_all[e, , drop = FALSE]), method = "ward.D2")$order]
    y   <- c(y, setNames(off + seq_along(e), e))
    off <- off + length(e)
    last <- gr
  }
  list(y = y, group = setNames(grp, ens)[names(y)],
       cluster = setNames(paste(grp, g$dir), ens)[names(y)])
}

# Normalized counts of one gene: Nx (light) and Hx (dark) per line.
# A line joins the Nx and Hx medians of each line (dodge 0.8: boxes at -0.2 /
# +0.2), coloured by the line's Hx response on the heatmap scale.
count_panel <- function(e, title, subtitle, x_axis = FALSE, lim = 4) {
  d <- cnt_cols %>% dplyr::mutate(count = cnt$mat[e, sample])
  med <- d %>% dplyr::filter(!is.na(count)) %>%
    dplyr::group_by(line, condition) %>%
    dplyr::summarise(m = stats::median(count + 1), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = condition, values_from = m) %>%
    dplyr::filter(!is.na(Nx), !is.na(Hx)) %>%
    dplyr::mutate(x = as.numeric(line), resp = hx_resp_all[e, as.character(line)])
  ggplot(d, aes(x = line, y = count + 1, fill = line, alpha = condition)) +
    geom_boxplot(position = position_dodge(0.8), width = 0.7, outlier.shape = NA,
                 colour = "grey30", linewidth = 0.25) +
    geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8, seed = 1),
               shape = 21, size = 0.9, stroke = 0.2, colour = "grey15") +
    geom_segment(data = med, aes(x = x - 0.2, xend = x + 0.2, y = Nx, yend = Hx, colour = resp),
                 inherit.aes = FALSE, linewidth = 1.1, lineend = "round") +
    scale_colour_gradient2(low = "#4682C4", mid = "white", high = "#C03A3E",
                           limits = c(-lim, lim), oob = scales::squish, guide = "none") +
    scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                  expand = expansion(mult = 0.08)) +
    scale_fill_manual(values = line_cols, guide = "none") +
    scale_alpha_manual(values = c(Nx = 0.3, Hx = 1), name = NULL,
                       guide = guide_legend(override.aes = list(fill = "grey40"))) +
    scale_x_discrete(labels = line_names) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(face = "bold.italic", size = 10.5, margin = margin(b = 1)),
          plot.subtitle = element_text(size = 8.5, colour = "grey30", margin = margin(b = 2)),
          axis.text.x = if (x_axis) element_text(angle = 45, hjust = 1, size = 8.5) else element_blank(),
          axis.ticks.x = element_blank(), axis.line = element_line(linewidth = 0.25),
          plot.margin = margin(2, 4, 2, 4))
}

hx_heatmap <- function(ens, split, levels, strip_cols, marks, title = NULL, subtitle = NULL, lim = 4,
                       examples = NULL, set) {
  rows <- hm_rows(ens, split, levels, set)
  pos  <- rows$y
  n    <- max(pos)
  m    <- hm$mat[names(pos), , drop = FALSE]

  # Every Hx block gets the same width, however many samples it holds.
  cols <- hm$cols %>%
    dplyr::filter(condition == "Hx") %>%
    dplyr::mutate(line = factor(line, levels = hm_panels)) %>%
    dplyr::arrange(line, batch) %>%
    dplyr::group_by(line) %>%
    dplyr::mutate(xmin = (dplyr::row_number() - 1) / dplyr::n(),
                  xmax = dplyr::row_number() / dplyr::n()) %>%
    dplyr::ungroup()
  long <- tibble(Ensembl = rep(rownames(m), ncol(m)),
                 sample  = rep(colnames(m), each = nrow(m)),
                 value   = as.vector(m)) %>%
    dplyr::mutate(y = pos[Ensembl]) %>%
    dplyr::inner_join(cols %>% dplyr::select(sample, line, xmin, xmax), by = "sample")
  yscale <- scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0), oob = scales::oob_keep)
  strip_x <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9,
                                              margin = margin(t = 2)))

  p_head <- ggplot(tibble(line = factor(hm_panels, levels = hm_panels))) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = line), show.legend = FALSE) +
    geom_text(aes(x = 0.5, y = 0.5, label = line_names[as.character(line)]),
              colour = "white", size = 3.9, fontface = "bold") +
    scale_fill_manual(values = line_cols) +
    facet_grid(. ~ line) +
    scale_x_continuous(expand = c(0, 0)) +
    theme_void(base_size = 10) +
    theme(strip.text = element_blank(), panel.spacing.x = unit(3, "pt"))

  p_main <- ggplot(long, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5, fill = value)) +
    geom_rect() +
    scale_fill_gradient2(low = "#4682C4", mid = "white", high = "#C03A3E",
                         limits = c(-lim, lim), oob = scales::squish,
                         name = "log2 Hx vs Nx", guide = hm_guide) +
    facet_grid(. ~ line) + scale_x_continuous(expand = c(0, 0)) + yscale +
    theme_void(base_size = 10) +
    theme(strip.text = element_blank(), panel.spacing.x = unit(3, "pt"))

  bm <- base_means %>% dplyr::filter(Ensembl %in% names(pos)) %>%
    tidyr::pivot_longer(-Ensembl, names_to = "line", values_to = "baseMean") %>%
    dplyr::mutate(y = pos[Ensembl], line = factor(line, levels = hm_lines))
  p_bm <- ggplot(bm, aes(x = line, y = y, fill = log10(baseMean + 1))) +
    geom_raster() +
    scale_fill_gradient(low = "#F2F0F7", high = "#3F007D", limits = c(0, 4),
                        oob = scales::squish, na.value = "grey90",
                        breaks = 0:4, labels = c("1", "10", "100", "1k", "10k"),
                        name = "baseMean", guide = hm_guide) +
    scale_x_discrete(expand = c(0, 0)) + yscale + theme_void(base_size = 10) + strip_x

  # Hypoxia DEG per line.
  dg <- deg_states %>% dplyr::filter(Ensembl %in% names(pos)) %>%
    dplyr::mutate(y = pos[Ensembl], line = factor(line, levels = hm_lines))
  p_deg <- ggplot(dg, aes(x = line, y = y, fill = state)) +
    geom_raster() +
    scale_fill_manual(values = deg_cols, breaks = intersect(names(deg_cols), dg$state),
                      name = "Hypoxia DEG") +
    scale_x_discrete(expand = c(0, 0)) + yscale + theme_void(base_size = 10) + strip_x

  # HIF list membership of every row.
  tg <- tibble(Ensembl = names(pos), y = pos,
               hif = factor(set$hif_lab[match(names(pos), set$Ensembl)],
                            levels = names(hif_cols_hm)))
  p_tgt <- ggplot(tg, aes(x = "HIF", y = y, fill = hif)) +
    geom_raster() +
    scale_fill_manual(values = hif_cols_hm, breaks = intersect(names(hif_cols_hm), tg$hif),
                      name = "HIF") +
    scale_x_discrete(expand = c(0, 0)) + yscale + theme_void(base_size = 10) + strip_x

  # Group strip, labelled (short name over n) where the group is tall enough.
  gd <- tibble(y = pos, group = rows$group)
  gl <- gd %>% dplyr::group_by(group) %>%
    dplyr::summarise(y = mean(y), n = dplyr::n()) %>%
    dplyr::mutate(short = dplyr::coalesce(strip_short[group], group)) %>%
    # tall enough for the longest text line
    dplyr::filter(n >= 0.0065 * sapply(strsplit(short, "\n"), function(x) max(nchar(x))) *
                    length(pos)) %>%
    # white text on dark strips
    dplyr::mutate(txt = ifelse(colSums(grDevices::col2rgb(strip_cols[group]) *
                                         c(0.299, 0.587, 0.114)) / 255 < 0.6, "white", "grey10"))
  p_grp <- ggplot(gd, aes(x = 1, y = y, fill = group)) +
    geom_raster(show.legend = FALSE) +
    geom_text(data = gl, aes(label = paste0(short, "\n(", n, ")"), colour = txt), angle = 90,
              size = 3.1, lineheight = 0.9) +
    scale_fill_manual(values = strip_cols) + scale_colour_identity() +
    scale_x_continuous(expand = c(0, 0)) + yscale + theme_void()

  # Named genes, repelled along y, boxes in the HIF colour.
  # Example genes (count panels) in bold.
  mk <- marks %>% dplyr::filter(Ensembl %in% names(pos)) %>%
    dplyr::mutate(y = pos[Ensembl],
                  face = ifelse(Ensembl %in% examples$Ensembl, "bold.italic", "italic"))
  lab_args <- list(direction = "y", hjust = 0, nudge_x = 0.25, xlim = c(0.25, NA),
                   size = 3, label.size = 0,
                   label.padding = unit(0.12, "lines"), min.segment.length = 0,
                   box.padding = 0.09, max.overlaps = Inf, seed = 1, show.legend = FALSE,
                   max.iter = 20000)
  p_lab <- ggplot(mk, aes(x = 0, y = y, label = label, fill = hif_lab, fontface = face)) +
    do.call(ggrepel::geom_label_repel,
            c(lab_args, list(alpha = 0.45, colour = NA, segment.colour = "grey60",
                             segment.size = 0.25))) +
    do.call(ggrepel::geom_label_repel,
            c(lab_args, list(fill = NA, colour = "grey10", segment.colour = NA))) +
    scale_fill_manual(values = hif_cols_hm, guide = "none") +
    scale_x_continuous(limits = c(0, 1.6), expand = c(0, 0)) + yscale +
    theme_void()

  # Count panels of the example genes, top to bottom in heatmap order.
  if (!is.null(examples) && nrow(examples)) {
    ex <- examples %>% dplyr::filter(Ensembl %in% names(pos)) %>%
      dplyr::arrange(dplyr::desc(pos[Ensembl]))
    p_cnt <- patchwork::wrap_plots(purrr::pmap(
      list(ex$Ensembl, ex$label, ex$subtitle, seq_len(nrow(ex)) == nrow(ex)),
      count_panel), ncol = 1)
    body_row <- list(p_grp, p_bm, p_deg, p_tgt, p_main, p_lab, p_cnt)
    widths   <- c(0.45, 0.9, 0.9, 0.3, 8, 2, 3.4)
  } else {
    body_row <- list(p_grp, p_bm, p_deg, p_tgt, p_main, p_lab)
    widths   <- c(0.45, 0.9, 0.9, 0.3, 8, 2)
  }
  head_row <- replicate(length(widths), plot_spacer(), simplify = FALSE)
  head_row[[5]] <- p_head
  patchwork::wrap_plots(c(head_row, body_row)) +
    plot_layout(ncol = length(widths), widths = widths,
                heights = c(0.5, 12), guides = "collect") +
    plot_annotation(title = title, subtitle = subtitle,
                    theme = theme(plot.title = element_text(face = "bold", size = 15),
                                  plot.subtitle = element_text(size = 11.5, colour = "grey30",
                                                               margin = margin(t = 2, b = 4)))) &
    theme(legend.position = "bottom", legend.text = element_text(size = 10),
          legend.title = element_text(size = 11), legend.key.size = unit(1, "lines"))
}

hx_pair <- function(..., widths = NULL) {
  patchwork::wrap_plots(lapply(list(...), function(p) patchwork::wrap_elements(full = p)),
                        nrow = 1, widths = widths)
}
```

</details>

<details>

<summary>

Code
</summary>

``` r
# SK/SH-specific genes come from the whole transcriptome (no CUT&RUN there);
# set FALSE to show the list genes only.
hm_with_sksh  <- TRUE
int_hm_levels <- c("Kelly-specific", "shared", if (hm_with_sksh) "SK/SH-specific")
# shared in orange: grey was too close to Kelly's purple in the small UMAP points
int_cols <- c(shared = "#E69F00", `Kelly-specific` = unname(line_cols["Kelly"]),
              `SK/SH-specific` = "#5F7A8F")

sksh_spec$score <- line_score(sksh_spec)

int_all <- dplyr::bind_rows(
  genes %>% dplyr::filter(int_group %in% int_hm_levels) %>%
    dplyr::transmute(Ensembl, label, dir, score, int_group = as.character(int_group),
                     hif_lab = as.character(hif)),
  if (hm_with_sksh) sksh_spec %>% dplyr::transmute(Ensembl, label, dir, score, int_group = "SK/SH-specific",
                                                   hif_lab = "no HIF list")) %>%
  dplyr::filter(Ensembl %in% rownames(hm$mat))

n_int <- min(1000, nrow(int_all))
# CUT&RUN lists: every list gene, then the best SK/SH-specific genes up to
# n_int rows (split over up / down in proportion). Full lists: every group
# (HIF list, direction) cut down to its share of n_int.
take_share <- function(d, n) d %>%
  dplyr::group_by(int_group, hif_lab, dir) %>%
  dplyr::filter(rank(-score, ties.method = "first") <= round(dplyr::n() * n / nrow(d))) %>%
  dplyr::ungroup()
int_set <- if (use_cutrun) {
  is_ss <- int_all$int_group == "SK/SH-specific"
  dplyr::bind_rows(int_all[!is_ss, ], take_share(int_all[is_ss, ], max(0, n_int - sum(!is_ss))))
} else take_share(int_all, n_int)
int_set <- int_set %>%
  # pick_typical() and the examples work on `pattern`
  dplyr::mutate(pattern = factor(int_group, levels = int_hm_levels))

int_set$typical <- typicality(int_set$Ensembl, int_set$pattern)

int_top50 <- pick_typical(int_set, 50)
# Examples, chosen by hand (see text): Kelly-specific and shared with both HIFs,
# one SK/SH-specific gene per direction.
int_ex_genes <- c("WT1", "ARHGEF28", "EPO", "CA9", "H19", "HIF1A")
int_examples <- int_set %>%
  dplyr::filter(label %in% int_ex_genes) %>%
  dplyr::distinct(label, .keep_all = TRUE) %>%
  dplyr::mutate(subtitle = paste0(gsub("\n", " ", gsub("-\n", "-", dplyr::coalesce(
                                    strip_short[as.character(pattern)], as.character(pattern)))),
                                  ", ", dir, " - ", hif_lab))
# every example is named in the heatmap
int_marks <- dplyr::bind_rows(int_top50, int_examples %>% dplyr::filter(!Ensembl %in% int_top50$Ensembl))
split_int <- setNames(as.character(int_set$pattern), int_set$Ensembl)

tab(int_set %>% dplyr::count(pattern, dir) %>%
      tidyr::pivot_wider(names_from = dir, values_from = n, values_fill = 0) %>%
      dplyr::left_join(int_all %>% dplyr::count(pattern = int_group, name = "available"),
                       by = "pattern") %>%
      dplyr::left_join(int_top50 %>% dplyr::count(pattern, name = "named"), by = "pattern"),
    paste0("Heatmap genes (", nrow(int_set), ") by interaction group and direction"))
```

</details>

**Heatmap genes (1000) by interaction group and direction**

| pattern        |  up | down | available | named |
|:---------------|----:|-----:|----------:|------:|
| Kelly-specific | 245 |   49 |       294 |    16 |
| shared         | 381 |   86 |       467 |    20 |
| SK/SH-specific | 169 |   70 |       364 |    14 |

<details>

<summary>

Code
</summary>

``` r
hx_heatmap(int_set$Ensembl, split_int, int_hm_levels, int_cols, int_marks,
           examples = int_examples, set = int_set,
           title = hm_title, subtitle = paste0(nrow(int_set), " genes by interaction Kelly vs SK-N-AS / SH-SY5Y (log2 Hx vs Nx)"))
```

</details>

**Figure 1. Hypoxic response in Kelly vs SK-N-AS / SH-SY5Y**

![](Manuscript_Figures_files/figure-gfm/fig1_int-1.png)<!-- -->

# Figure 2: Protective or harmful?

All 647 genes with survival data (hazard ratio from the high-risk
microarray cohort). `harmful` is what the master table calls `adverse`:
HR \> 1.5 with p \< 0.05; `protective` HR \< 1/1.5 with p \< 0.05. Three
panels per variant:

- **A** - hypoxic response vs survival risk, one point per gene,
  coloured by HIF; `ns` genes grey (HR between 1/1.5 and 1.5, or p ≥
  0.05), HIF1A drawn on top. The numbers in the corners count protective
  / harmful genes per quadrant; named are the 5 genes with the most
  extreme HR per quadrant.

- **B** - waterfall: every gene of a group as one bar, sorted by HR.

- **C** - share of protective and harmful genes per group.

- B and C are alternatives; both are drawn below, each next to A.

- **Panel C in detail.** The dashed lines are the background (table
  below): the share of protective and harmful genes among all genes with
  survival data that are **expressed in Kelly**: baseMean ≥ 10 in Kelly
  (the count filter of the interaction model), or on one of the four
  lists (some list genes are induced from almost nothing, e.g. EPO, and
  must stay in their own background). This is what a random gene set of
  Kelly-expressed genes would show; all array genes would be a laxer
  background, because unexpressed genes are rarely prognostic. The line
  is no significance threshold: a bar beyond it can still be chance in a
  small group.

  **Two questions, two tests.** (1) *Are prognostic genes depleted or
  enriched?* Each side on its own: observed count against N x background
  share (binomial test, `p_prot_bg`, `p_harm_bg`). The expectation is
  scaled to the group size; HIF1A up is significant here because *both*
  sides are short of the background - its genes are less often
  prognostic at all. (2) *Is the split between protective and harmful
  shifted?* Among the prognostic genes of the group only, the harmful
  share against the background’s (`p_split`, binomial test; the Fisher
  test `p_vs_bg` asks the same). **The star in C answers question 2**
  (p_split \< 0.01), placed on the side the split leans to. Question 1
  is in the table.

<details>

<summary>

Code
</summary>

``` r
bg <- master %>%
  dplyr::filter(!is.na(HR), (!is.na(baseMean_Kelly) & baseMean_Kelly >= 10) | Ensembl %in% lists$Ensembl)
bg_prot <- 100 * mean(bg$HR_risk == "protective")
bg_harm <- 100 * mean(bg$HR_risk == "adverse")
bg_n    <- c(prot = sum(bg$HR_risk == "protective"), harm = sum(bg$HR_risk == "adverse"))

bg_row <- function(x, name) tibble(background = name, genes = nrow(x),
  protective = sprintf("%.1f%%", 100 * mean(x$HR_risk == "protective")),
  harmful = sprintf("%.1f%%", 100 * mean(x$HR_risk == "adverse")))
tab(dplyr::bind_rows(bg_row(bg, "baseMean Kelly >= 10 or on a list (used)"),
                     bg_row(dplyr::filter(master, !is.na(HR), !is.na(Kelly.Hx.vs.Nx.padj)),
                            "tested in Kelly (padj not NA)"),
                     bg_row(dplyr::filter(master, !is.na(HR)), "all array genes")),
    "Background for panel C: genes with survival data")
```

</details>

**Background for panel C: genes with survival data**

| background                                | genes | protective | harmful |
|:------------------------------------------|------:|:-----------|:--------|
| baseMean Kelly \>= 10 or on a list (used) | 15435 | 25.1%      | 29.8%   |
| tested in Kelly (padj not NA)             | 23127 | 19.5%      | 25.2%   |
| all array genes                           | 25398 | 18.2%      | 23.9%   |

Four groups, one per HIF list; genes on two lists count in both. A
variant with `HIF1A+HIF2A` as a group of its own was dropped: with so
few genes it added nothing. How HIF, risk and cell line context go
together is shown in Figure 3 rather than by a third colour code here.

<details>

<summary>

Code
</summary>

``` r
fig2_title <- "Survival association of HIF-regulated genes in neuroblastoma"
fig_title_theme <- theme(plot.title = element_text(face = "bold", size = 17),
                         plot.subtitle = element_text(size = 12, colour = "grey30", margin = margin(t = 2, b = 6)))

risk_cols <- c(protective = "#4682C4", ns = "grey80", harmful = "#C03A3E")

g_hr <- genes %>%
  dplyr::filter(!is.na(HR)) %>%
  dplyr::mutate(risk = factor(dplyr::recode(HR_risk, adverse = "harmful"),
                              levels = names(risk_cols)),
                log2HR = log2(HR))

# Variant 1: one row per gene and list, so genes on two lists count in both.
g_hr4 <- lists %>% dplyr::select(Ensembl, group = list) %>%
  dplyr::mutate(group = factor(group, levels = c("HIF1A up", "HIF2A up", "HIF1A down", "HIF2A down"))) %>%
  dplyr::inner_join(g_hr, by = "Ensembl")

# Statistics per group: binomial test harmful vs protective within the group,
# Fisher test against the background, as in the Dive.
risk_stats <- function(d, ...) {
  d %>% dplyr::group_by(...) %>%
    dplyr::summarise(N = dplyr::n(), protective = sum(risk == "protective"),
                     harmful = sum(risk == "harmful"), .groups = "drop") %>%
    dplyr::rowwise() %>%
    dplyr::mutate(pct_prot = 100 * protective / N, pct_harm = 100 * harmful / N,
                  p_binom = if (protective + harmful > 0) binom.test(harmful, protective + harmful)$p.value else NA,
                  OR_harm = unname(fisher.test(matrix(c(harmful, protective,
                                                        bg_n["harm"] - harmful,
                                                        bg_n["prot"] - protective), 2))$estimate),
                  p_vs_bg = fisher.test(matrix(c(harmful, protective,
                                                 bg_n["harm"] - harmful,
                                                 bg_n["prot"] - protective), 2))$p.value,
                  # each side on its own: is the share different from the background line?
                  p_prot_bg = binom.test(protective, N, bg_prot / 100)$p.value,
                  p_harm_bg = binom.test(harmful, N, bg_harm / 100)$p.value,
                  # among the prognostic genes only: is the split shifted?
                  harm_share = if (protective + harmful > 0) 100 * harmful / (protective + harmful) else NA,
                  p_split = if (protective + harmful > 0)
                    binom.test(harmful, protective + harmful, bg_harm / (bg_harm + bg_prot))$p.value else NA) %>%
    dplyr::ungroup()
}
stats_tab <- function(s) {
  s %>% dplyr::mutate(dplyr::across(c(pct_prot, pct_harm, harm_share), ~sprintf("%.1f%%", .x)),
                      OR_harm = round(OR_harm, 2),
                      dplyr::across(c(p_binom, p_vs_bg, p_prot_bg, p_harm_bg, p_split), ~sprintf("%.1e", .x)))
}

# A: quadrant plot. Points coloured by HIF (`colour`), ns genes grey; HIF1A
# drawn last so it lies on top. Corner counts split by `count_by`. Named:
# the `n_lab` genes with the most extreme HR per quadrant.
quad_plot <- function(d, colour, cols, count_by = colour, count_data = d, n_lab = 5) {
  xr <- max(abs(d$log2HR)) * 1.02
  yr <- range(d$log2FC)
  d <- d %>% dplyr::mutate(pt = factor(ifelse(risk == "ns", "ns", as.character(.data[[colour]])),
                                       levels = c("ns", rev(names(cols))))) %>%
    dplyr::arrange(pt)
  cnt <- count_data %>% dplyr::filter(risk != "ns") %>%
    dplyr::count(dir, risk, cat = .data[[count_by]]) %>%
    dplyr::group_by(dir, risk) %>% dplyr::arrange(cat, .by_group = TRUE) %>%
    dplyr::mutate(k = dplyr::row_number() - 1) %>% dplyr::ungroup() %>%
    dplyr::mutate(x = ifelse(risk == "harmful", xr, -xr),
                  hjust = ifelse(risk == "harmful", 1, 0),
                  y = ifelse(dir == "up", yr[2] - k * 0.05 * diff(yr), yr[1] + k * 0.05 * diff(yr)))
  lab <- d %>% dplyr::filter(risk != "ns", !is.na(label)) %>%
    dplyr::group_by(dir, risk) %>% dplyr::slice_max(abs(log2HR), n = n_lab, with_ties = FALSE)
  side <- tibble::tibble(x = c(-1, 1) * (xr + log2(1.5)) / 2, label = c("protective", "harmful"),
                         col = c("#4682C4", "#C03A3E"))
  ggplot(d, aes(log2HR, log2FC)) +
    annotate("rect", xmin = log2(1.5), xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#C03A3E", alpha = .05) +
    annotate("rect", xmin = -Inf, xmax = log2(1/1.5), ymin = -Inf, ymax = Inf, fill = "#4682C4", alpha = .05) +
    geom_text(data = side, aes(x, -Inf, label = label), colour = side$col, vjust = 2.9,
              size = 3.9, fontface = "bold", inherit.aes = FALSE) +
    geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
    geom_vline(xintercept = log2(c(1/1.5, 1.5)), linetype = "dashed", colour = "grey60", linewidth = 0.35) +
    geom_point(aes(colour = pt, alpha = pt == "ns"), size = 2, stroke = 0) +
    scale_alpha_manual(values = c(`FALSE` = 0.65, `TRUE` = 0.45), guide = "none") +
    ggrepel::geom_text_repel(data = lab, aes(label = label, colour = .data[[colour]]), size = 3.4,
                             fontface = "bold.italic", show.legend = FALSE, max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3, box.padding = 0.5,
                             bg.color = "white", bg.r = 0.12, seed = 1) +
    geom_text(data = cnt, aes(x, y, label = n, colour = cat, hjust = hjust),
              size = 5, fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = c(cols, ns = "grey75"), breaks = c(names(cols), "ns"),
                        name = NULL, drop = TRUE) +
    scale_x_continuous(limits = c(-xr, xr)) +
    coord_cartesian(clip = "off") +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = "Survival risk (log2 hazard ratio)",
         y = "Hypoxic response (log2 FC Hx/Nx, Kelly WT)", title = "A",
         subtitle = "Hypoxic response vs survival risk per gene") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "top",
          axis.title = element_text(face = "bold", size = 11),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 10.5))
}

# B: waterfall, one bar per gene, sorted by HR within each facet.
waterfall <- function(d, facet, ncol = 2) {
  w <- d %>% dplyr::group_by(.data[[facet]]) %>% dplyr::arrange(log2HR, .by_group = TRUE) %>%
    dplyr::mutate(xmin = (dplyr::row_number() - 1) / dplyr::n(), xmax = dplyr::row_number() / dplyr::n(),
                  n = dplyr::n()) %>% dplyr::ungroup()
  ggplot(w, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = log2HR, fill = risk)) +
    geom_rect() +
    geom_hline(yintercept = log2(c(1/1.5, 1.5)), linetype = "dashed", colour = "grey55", linewidth = 0.35) +
    geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) +
    geom_text(data = w %>% dplyr::distinct(.data[[facet]], n), inherit.aes = FALSE,
              aes(x = 0.02, y = max(w$log2HR) * 0.95, label = paste0("n = ", n)),
              hjust = 0, size = 2.8, colour = "grey30") +
    scale_fill_manual(values = risk_cols, name = NULL) +
    facet_wrap(facet, ncol = ncol) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
    labs(x = "genes ranked by HR", y = "log2 hazard ratio", title = "B",
         subtitle = "Hazard ratio of every gene, per HIF list") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          legend.position = "top", strip.text = element_text(face = "bold"),
          axis.title = element_text(face = "bold", size = 11),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 10.5))
}

# C: diverging bars, protective left, harmful right, background dashed.
# Star: the protective / harmful split differs from the background's
# (p_split < 0.01), on the side it leans to.
stars <- function(p) ifelse(!is.na(p) & p < 0.01, "*", "")
bg_harm_share <- 100 * bg_harm / (bg_harm + bg_prot)
risk_bars <- function(s, row, facet = NULL) {
  b <- s %>%
    tidyr::pivot_longer(c(pct_prot, pct_harm), names_to = "side", values_to = "pct") %>%
    dplyr::mutate(side = factor(ifelse(side == "pct_prot", "protective", "harmful"),
                                levels = c("protective", "harmful")),
                  x = ifelse(side == "protective", -pct, pct),
                  n = ifelse(side == "protective", protective, harmful),
                  lean = ifelse(harm_share > bg_harm_share, "harmful", "protective"),
                  sig = ifelse(side == lean, stars(p_split), ""),
                  lab = ifelse(side == "protective", paste0(sig, " ", n), paste0(n, " ", sig)),
                  row = forcats::fct_rev(.data[[row]]))
  p <- ggplot(b, aes(x, row, fill = side)) +
    geom_col(width = 0.62) +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
    geom_vline(xintercept = c(-bg_prot, bg_harm), linetype = "dashed", colour = "grey55", linewidth = 0.35) +
    geom_text(aes(label = lab, hjust = ifelse(side == "protective", 1.08, -0.08)), size = 3.4) +
    scale_fill_manual(values = risk_cols[c("protective", "harmful")], name = NULL) +
    scale_x_continuous(labels = function(x) sprintf("%g%%", abs(x)),
                       limits = c(-1, 1) * ceiling(max(c(b$pct, bg_prot, bg_harm)) * 1.25 / 10) * 10,
                       breaks = scales::breaks_pretty(6), expand = expansion(0)) +
    labs(x = "share of genes with survival data", y = NULL, title = "C",
         subtitle = "Prognostic genes per list vs Kelly-expressed background") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          legend.position = "top", axis.title = element_text(face = "bold", size = 11),
          axis.text.y = element_text(size = 10), plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 10.5))
  if (!is.null(facet))
    p <- p + facet_grid(rows = vars(.data[[facet]]), scales = "free_y", space = "free_y", switch = "y") +
      theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold"))
  p
}
```

</details>

Genes on two lists count in both groups in B and C. In A every gene is
drawn and counted once, so the genes on both lists appear as
`HIF1A+HIF2A` (purple points and numbers); the corner counts of A
therefore differ slightly from C.

<details>

<summary>

Code
</summary>

``` r
s1 <- risk_stats(g_hr4, group)
f2_A <- quad_plot(g_hr, "hif", hif_cols)
f2_sub <- "Four HIF lists; hazard ratio from the high-risk microarray cohort"
```

</details>

## Variant A + B: waterfall

<details>

<summary>

Code
</summary>

``` r
f2_A + waterfall(g_hr4, "group") +
  plot_layout(widths = c(10, 7)) +
  plot_annotation(title = fig2_title, subtitle = f2_sub, theme = fig_title_theme)
```

</details>

**Figure 2, variant A + B. Survival association of the HIF-regulated
genes**

![](Manuscript_Figures_files/figure-gfm/fig2_AB-1.png)<!-- -->

## Variant A + C: shares against the background

<details>

<summary>

Code
</summary>

``` r
f2_A + (risk_bars(s1, "group") + labs(title = "B")) +
  plot_layout(widths = c(10, 6)) +
  plot_annotation(title = fig2_title, subtitle = f2_sub, theme = fig_title_theme)
```

</details>

**Figure 2, variant A + C. Survival association of the HIF-regulated
genes**

![](Manuscript_Figures_files/figure-gfm/fig2_AC-1.png)<!-- -->

**Protective vs harmful per group. p_prot_bg / p_harm_bg: each side
against N x background share; harm_share / p_split: harmful share among
the prognostic genes against the background’s (54.3%); p_vs_bg: Fisher
test of the same; p_binom: harmful vs protective 50:50**

| group | N | protective | harmful | pct_prot | pct_harm | p_binom | OR_harm | p_vs_bg | p_prot_bg | p_harm_bg | harm_share | p_split |
|:---|---:|---:|---:|:---|:---|:---|---:|:---|:---|:---|:---|:---|
| HIF1A up | 121 | 16 | 14 | 13.2% | 11.6% | 8.6e-01 | 0.74 | 4.6e-01 | 1.6e-03 | 3.3e-06 | 46.7% | 4.7e-01 |
| HIF2A up | 418 | 83 | 43 | 19.9% | 10.3% | 4.6e-04 | 0.43 | 5.3e-06 | 1.3e-02 | 1.2e-21 | 34.1% | 6.2e-06 |
| HIF1A down | 9 | 2 | 1 | 22.2% | 11.1% | 1.0e+00 | 0.42 | 6.0e-01 | 1.0e+00 | 3.0e-01 | 33.3% | 6.0e-01 |
| HIF2A down | 116 | 12 | 53 | 10.3% | 45.7% | 2.8e-07 | 3.75 | 7.2e-06 | 9.7e-05 | 3.4e-04 | 81.5% | 7.8e-06 |

# Figure 3: UMAP

One point per gene (genes with survival data and expression in all three
lines), embedded on four blocks:

- **hypoxia response in Kelly**: log2 Hx vs Nx (VST)
- **HIF dependence**: Hx response in the HIF1A KO and in the HIF2A KO
  minus the response in WT Kelly, signed by the Kelly direction, so
  negative = the KO loses the response, for induced and repressed genes
  alike
- **responding lines**: log2 Hx vs Nx in SK-N-AS and SH-SY5Y
- **hazard ratio**: log2 HR

Every column is scaled and every block divided by √(number of columns),
so the four blocks weigh the same. Clusters: Leiden on the
15-nearest-neighbour graph of the input space (not the 2D picture),
numbered from most induced to most repressed.

<details>

<summary>

Code
</summary>

``` r
u_genes <- g_hr %>% dplyr::filter(Ensembl %in% rownames(hx_resp))
ue <- u_genes$Ensembl
u_dep <- (hx_resp_all[ue, c("HIF1A KO", "HIF2A KO")] - hx_resp_all[ue, "Kelly"]) *
         sign(hx_resp_all[ue, "Kelly"])
u_blocks <- list(Kelly = cbind(Kelly = hx_resp[ue, "Kelly"]),
                 HIF   = u_dep,
                 lines = hx_resp[ue, c("SK-N-AS", "SH-SY5Y")],
                 HR    = cbind(log2HR = u_genes$log2HR))
u_x <- do.call(cbind, lapply(u_blocks, function(b) scale(b) / sqrt(ncol(b))))
set.seed(1)
u_fit <- uwot::umap(u_x, n_neighbors = 15, min_dist = 0.05, ret_nn = TRUE)

u_nn <- u_fit$nn$euclidean$idx
u_g  <- igraph::simplify(igraph::graph_from_edgelist(
  cbind(rep(seq_len(nrow(u_nn)), ncol(u_nn) - 1), as.vector(u_nn[, -1])), directed = FALSE))
set.seed(1)
u_cl <- igraph::cluster_leiden(u_g, objective_function = "modularity",
                               resolution = 0.8, n_iterations = 10)$membership
u_cl <- as.integer(factor(u_cl, levels = order(-tapply(hx_resp[ue, "Kelly"], u_cl, median))))

ud <- u_genes %>%
  dplyr::mutate(U1 = u_fit$embedding[, 1], U2 = u_fit$embedding[, 2],
                kelly = hx_resp[ue, "Kelly"], dep1 = u_dep[, "HIF1A KO"], dep2 = u_dep[, "HIF2A KO"],
                cluster = factor(u_cl),
                # interaction groups of Figure 1; list genes are never SK/SH-specific
                int3 = factor(ifelse(int_group %in% c("Kelly-specific", "shared"),
                                     as.character(int_group), "not classified"),
                              levels = c("Kelly-specific", "shared", "not classified")))
int3_cols <- c(int_cols[c("Kelly-specific", "shared")], `not classified` = "grey88")
# Set1 with a darker yellow, so cluster 6 stays readable on white
cl_cols   <- setNames(rep(sub("#FFFF33", "#D4B000", RColorBrewer::brewer.pal(9, "Set1")), 3)[seq_along(levels(ud$cluster))],
                      levels(ud$cluster))

umap_theme <- list(theme_void(base_size = 11), coord_equal(),
                   theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
                         plot.background = element_rect(fill = "white", colour = NA)))
umap_cat <- function(col, values, title) {
  ggplot(ud, aes(U1, U2, colour = .data[[col]])) +
    geom_point(size = 0.5) + scale_colour_manual(values = values, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3), nrow = 2)) +
    ggtitle(title) + umap_theme
}
umap_num <- function(col, lim, title, name, low = "#2166AC", high = "#B2182B") {
  ggplot(ud %>% dplyr::arrange(abs(.data[[col]])), aes(U1, U2, colour = .data[[col]])) +
    geom_point(size = 0.5) +
    scale_colour_gradient2(low = low, mid = "grey90", high = high, limits = c(-lim, lim),
                           breaks = c(-lim, 0, lim), oob = scales::squish, name = name,
                           guide = hm_guide) +
    ggtitle(title) + umap_theme
}

# TOP candidates: the three highest candidate scores in every cluster.
top_cand <- ud %>% dplyr::filter(!is.na(label)) %>%
  dplyr::group_by(cluster) %>% dplyr::slice_max(score, n = 3, with_ties = FALSE) %>% dplyr::ungroup()

umap_num("kelly", 3, "Hypoxia response in Kelly", "log2 Hx vs Nx") +
  umap_cat("hif", hif_cols, "HIF target") +
  umap_cat("int3", int3_cols, "Interaction Kelly vs SK-N-AS / SH-SY5Y") +
  umap_num("log2HR", 1, "Hazard ratio", "log2 HR", low = "#4DAC26", high = "#D01C8B") +
  (ggplot(ud, aes(U1, U2, colour = cluster)) + geom_point(size = 0.5) +
     geom_label(data = ud %>% dplyr::group_by(cluster) %>%
                  dplyr::summarise(U1 = median(U1), U2 = median(U2)),
                aes(label = cluster), colour = "grey10", size = 4, label.size = 0,
                fill = scales::alpha("white", 0.7)) +
     scale_colour_manual(values = cl_cols, guide = "none") +
     ggtitle("Leiden clusters") + umap_theme) +
  (ggplot(ud %>% dplyr::arrange(baseMean), aes(U1, U2, colour = log10(baseMean + 1))) +
     geom_point(size = 0.5) +
     geom_point(data = top_cand, shape = 21, size = 1.8, stroke = 0.5, colour = "grey10", fill = NA) +
     ggrepel::geom_text_repel(data = top_cand, aes(label = label), colour = "grey10", size = 2.7,
                              fontface = "bold.italic", max.overlaps = Inf, min.segment.length = 0,
                              segment.size = 0.25, box.padding = 0.35, bg.color = "white",
                              bg.r = 0.12, seed = 1) +
     scale_colour_gradient(low = "#F2F0F7", high = "#3F007D", limits = c(0, 4), oob = scales::squish,
                           breaks = 0:4, labels = c("1", "10", "100", "1k", "10k"),
                           name = "baseMean", guide = hm_guide) +
     ggtitle("Expression, top 3 candidates per cluster") + umap_theme) +
  patchwork::plot_layout(nrow = 2, ncol = 3) +
  plot_annotation(title = "Landscape of HIF-regulated genes in neuroblastoma",
                  subtitle = paste0("UMAP of ", nrow(ud), " genes on hypoxic response, HIF dependence, ",
                                    "response in SK-N-AS / SH-SY5Y and hazard ratio"),
                  theme = fig_title_theme)
```

</details>

**Figure 3. UMAP of the HIF-regulated genes**

![](Manuscript_Figures_files/figure-gfm/fig3-1.png)<!-- -->

**Leiden clusters (647 genes): medians of the response (log2 Hx vs Nx)
and HIF dependence (negative = KO loses the response)**

| cluster | genes | % up | Kelly | SK-N-AS | SH-SY5Y | HIF1A dep | HIF2A dep | % HIF1A | % HIF2A | % Kelly-specific | % shared | HR | % harmful | % protective |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 126 | 100 | 3.15 | 0.52 | 0.58 | 0.21 | -2.09 | 2 | 90 | 42 | 58 | 0.82 | 2 | 24 |
| 2 | 96 | 100 | 1.69 | 1.03 | 1.47 | -1.22 | 0.53 | 99 | 1 | 12 | 86 | 1.01 | 11 | 15 |
| 3 | 103 | 100 | 1.59 | 0.12 | 0.10 | 0.56 | -1.38 | 0 | 99 | 56 | 43 | 0.97 | 2 | 0 |
| 4 | 106 | 97 | 1.07 | 0.27 | 0.01 | 0.21 | -0.86 | 4 | 94 | 44 | 55 | 0.66 | 0 | 51 |
| 5 | 104 | 89 | 0.89 | 0.22 | 0.31 | 0.05 | -0.70 | 8 | 89 | 32 | 64 | 1.37 | 39 | 0 |
| 6 | 60 | 2 | -1.52 | -0.52 | -0.59 | 0.31 | -1.19 | 2 | 98 | 35 | 63 | 2.50 | 90 | 0 |
| 7 | 52 | 0 | -1.69 | -0.17 | -0.51 | 0.04 | -1.14 | 6 | 94 | 44 | 54 | 0.82 | 0 | 25 |

# Figure 4: Gene clusters

The Leiden clusters of Figure 3, each introduced by what it does and
what it means clinically. Four blocks, which line up with the clinical
reading of Figure 5: clusters 1 and 4 together (both induced by HIF2A
and leaning protective), cluster 2 (the classic HIF1A response), cluster
5 (induced by HIF2A, leaning harmful) and cluster 6 (repressed,
harmful). Clusters 3 and 7 carry no clear survival signal and are in the
appendix. (For the full lists the blocks were 1 + 6, 2, 3 and 8; switch
`use_cutrun`.) Per block:

- **Hallmark heading**: the best MSigDB hallmark sets (50 curated
  programs) - a coarse but interpretable name for the cluster.
- **UMAP zoom**: the cluster in colour on all genes in grey.
- **response vs risk**: the scatter of Figure 2A with only the cluster’s
  genes (colour = HIF target, grey = HR not significant, shape =
  interaction group). Axes are the same in every block (x -2 to 2.5, y
  -4 to 10; 97.8% of all genes fit); genes outside sit on the border
  with a small arrow.
- **fingerprint**: four tracks summarising the cluster - direction of
  the hypoxic response, hazard ratio (median and interquartile range),
  HIF target and interaction group. Colours as in the panels beside
  them.
- **GO biological process**: over-representation against the
  Kelly-expressed genes with survival data (the background of Figure
  2C), terms with at least 3 genes and p \< 0.01, redundant terms
  (Jaccard \> 0.5) dropped greedily from the top; the five best
  remaining are shown, the term written on its bar with the number of
  cluster genes in brackets. Full colour: padj \< 0.05.

GO annotation: `go_bp_all` (propagated to parent terms) from the
org.Hs.eg.db sqlite, joined to Ensembl IDs; term names from GO.db.
Hallmark sets are the MSigDB gene symbol GMT, matched on symbols. Both
cached in `cache/`.

<details>

<summary>

Code
</summary>

``` r
# Blocks of Figure 4. The selection belongs to one clustering (seeded, so
# stable as long as the gene set does not change).
# CUT&RUN lists: 1 and 4 together (both HIF2A up, protective-leaning), 2, 5
# and 6; 3 and 7 in the appendix. Full lists: 1 and 6 together, 2, 3, 8.
if (use_cutrun) {
  f4_main <- list(`1 + 4` = c("1", "4"), `2` = "2", `5` = "5", `6` = "6")
  f4_app  <- list(`3` = "3", `7` = "7")
} else {
  f4_main <- list(`1 + 6` = c("1", "6"), `2` = "2", `3` = "3", `8` = "8")
  f4_app  <- list(`4` = "4", `5` = "5", `7` = "7")
}
f4_groups <- c(f4_main, f4_app)
cl_sets <- lapply(f4_groups, function(k) ud$Ensembl[ud$cluster %in% k])
go_univ <- bg$Ensembl

# GO biological process, propagated, from the org.Hs.eg.db sqlite.
go_file <- here::here("6_XM_data_merge", "cache", "go_bp_ensembl.rds")
if (!file.exists(go_file)) {
  con <- DBI::dbConnect(RSQLite::SQLite(), org.Hs.eg.db::org.Hs.eg_dbfile(), flags = RSQLite::SQLITE_RO)
  t2g <- DBI::dbGetQuery(con, "SELECT DISTINCT g.go_id AS term, e.ensembl_id AS gene
                               FROM go_bp_all g JOIN ensembl e ON g._id = e._id")
  DBI::dbDisconnect(con)
  t2n <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = unique(t2g$term),
                                                columns = "TERM", keytype = "GOID"))
  saveRDS(list(t2g = t2g, t2n = t2n), go_file)
}
go_map <- readRDS(go_file)

# MSigDB hallmark sets (gene symbols), downloaded once.
hm_file <- here::here("6_XM_data_merge", "cache", "h.all.v2024.1.Hs.symbols.gmt")
if (!file.exists(hm_file))
  download.file(paste0("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/",
                       "2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt"), hm_file, quiet = TRUE)
hall_t2g <- do.call(rbind, lapply(strsplit(readLines(hm_file), "\t"), function(x)
  tibble(term = sub("^HALLMARK_", "", x[1]), gene = x[-(1:2)])))
ens2sym <- master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>% dplyr::select(Ensembl, symbol)
to_sym  <- function(ens) unique(na.omit(ens2sym$symbol[match(ens, ens2sym$Ensembl)]))
hall_univ <- to_sym(go_univ)

# Both enrichments per block; recomputed only when the blocks or the universe change.
enr_file <- here::here("6_XM_data_merge", "cache", "go_clusters.rds")
enr <- if (file.exists(enr_file)) readRDS(enr_file) else NULL
res_tab <- function(r) if (is.null(r)) tibble() else tibble::as_tibble(r@result)
if (is.null(enr) || !identical(enr$sets, cl_sets) || !identical(enr$univ, go_univ)) {
  enr <- list(sets = cl_sets, univ = go_univ,
              go = lapply(cl_sets, function(g) res_tab(clusterProfiler::enricher(
                     g, universe = go_univ, TERM2GENE = go_map$t2g, TERM2NAME = go_map$t2n,
                     minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1, qvalueCutoff = 1))),
              hall = lapply(cl_sets, function(g) res_tab(clusterProfiler::enricher(
                     to_sym(g), universe = hall_univ, TERM2GENE = hall_t2g,
                     minGSSize = 10, pvalueCutoff = 1, qvalueCutoff = 1))))
  saveRDS(enr, enr_file)
}

# Greedy redundancy filter: walk down by p, keep a term only if it shares
# at most half of its genes (Jaccard) with every term kept so far.
go_top <- function(r, n = 5, jac = 0.5) {
  if (!nrow(r)) return(tibble())
  r <- r %>% dplyr::filter(Count >= 3, pvalue < 0.01) %>% dplyr::arrange(pvalue)
  keep <- integer(0); sets <- strsplit(r$geneID, "/")
  for (i in seq_len(nrow(r))) {
    if (all(vapply(keep, function(j) length(intersect(sets[[i]], sets[[j]])) /
                                     length(union(sets[[i]], sets[[j]])), 0) <= jac)) keep <- c(keep, i)
    if (length(keep) == n) break
  }
  r[keep, ]
}
go_sel   <- purrr::imap_dfr(enr$go, ~ go_top(.x) %>% dplyr::mutate(block = .y))
hall_sel <- purrr::imap_dfr(enr$hall, ~ if (!nrow(.x)) tibble() else .x %>% dplyr::filter(p.adjust < 0.05) %>%
                              dplyr::arrange(pvalue) %>% head(3) %>% dplyr::mutate(block = .y))
# blocks without any term leave no rows; keep the columns the plots filter on
if (!nrow(go_sel))   go_sel   <- tibble(block = character(), Description = character(), Count = integer(),
                                        pvalue = numeric(), p.adjust = numeric())
if (!nrow(hall_sel)) hall_sel <- tibble(block = character(), ID = character(), Count = integer(),
                                        pvalue = numeric(), p.adjust = numeric())

# Hallmark names read as prose; keep the acronyms upper case.
acr <- c("TNFA","NFKB","MYC","E2F","G2M","IL2","IL6","STAT5","STAT3","JAK","KRAS","MTORC1",
         "DNA","UV","ROS","PI3K","AKT","TGF","WNT","P53","IFN","EMT","APC")
nice_term <- function(x) vapply(strsplit(tolower(gsub("_", " ", x)), " "), function(w) {
  up <- toupper(w) %in% acr
  w[up] <- toupper(w[up]); w[!up & seq_along(w) == 1] <- sub("^(.)", "\\U\\1", w[!up & seq_along(w) == 1], perl = TRUE)
  paste(w, collapse = " ") }, "")

tab(hall_sel %>% dplyr::transmute(block, hallmark = nice_term(ID), genes = Count,
                                  p = sprintf("%.1e", pvalue), padj = sprintf("%.1e", p.adjust)),
    "Hallmark sets per block (padj < 0.05, top 3)")
```

</details>

**Hallmark sets per block (padj \< 0.05, top 3)**

| block | hallmark               | genes | p       | padj    |
|:------|:-----------------------|------:|:--------|:--------|
| 1 + 4 | KRAS signaling up      |     9 | 6.8e-04 | 2.4e-02 |
| 2     | Hypoxia                |    13 | 1.6e-09 | 4.7e-08 |
| 2     | Glycolysis             |     7 | 1.3e-03 | 1.9e-02 |
| 6     | MYC targets v2         |     6 | 5.8e-07 | 9.8e-06 |
| 6     | E2F targets            |     6 | 6.8e-04 | 5.8e-03 |
| 3     | Angiogenesis           |     3 | 1.6e-03 | 2.8e-02 |
| 3     | Estrogen response late |     6 | 1.9e-03 | 2.8e-02 |

<details>

<summary>

Code
</summary>

``` r
tab(go_sel %>% dplyr::transmute(block, term = Description, genes = Count,
                                p = sprintf("%.1e", pvalue), padj = sprintf("%.1e", p.adjust)),
    "Top 5 non-redundant GO terms per block (at least 3 genes, p < 0.01)")
```

</details>

**Top 5 non-redundant GO terms per block (at least 3 genes, p \< 0.01)**

| block | term | genes | p | padj |
|:---|:---|---:|:---|:---|
| 1 + 4 | inflammatory response | 23 | 1.3e-06 | 2.5e-03 |
| 1 + 4 | vasculature development | 22 | 1.9e-06 | 2.5e-03 |
| 1 + 4 | renal system process | 9 | 7.2e-06 | 4.8e-03 |
| 1 + 4 | positive regulation of MAPK cascade | 16 | 1.2e-05 | 6.3e-03 |
| 1 + 4 | positive regulation of response to external stimulus | 20 | 1.5e-05 | 6.4e-03 |
| 2 | pyruvate metabolic process | 5 | 2.2e-04 | 1.1e-01 |
| 2 | response to hypoxia | 7 | 4.9e-04 | 1.1e-01 |
| 2 | sarcomere organization | 3 | 8.3e-04 | 1.1e-01 |
| 2 | cell surface receptor signaling pathway via JAK-STAT | 4 | 1.5e-03 | 1.1e-01 |
| 2 | glycogen metabolic process | 3 | 7.0e-03 | 1.7e-01 |
| 5 | nucleosome organization | 8 | 1.8e-07 | 1.9e-04 |
| 5 | innate immune response in mucosa | 4 | 5.0e-06 | 1.4e-03 |
| 5 | cilium movement involved in cell motility | 6 | 2.4e-04 | 2.3e-02 |
| 5 | gastrulation | 4 | 2.7e-03 | 1.4e-01 |
| 5 | female pregnancy | 4 | 2.7e-03 | 1.4e-01 |
| 6 | mitotic DNA replication | 3 | 4.9e-05 | 3.1e-02 |
| 6 | DNA-templated DNA replication | 6 | 7.8e-05 | 3.1e-02 |
| 6 | ribosome biogenesis | 8 | 9.9e-05 | 3.1e-02 |
| 6 | DNA integrity checkpoint signaling | 5 | 2.0e-04 | 3.7e-02 |
| 6 | maturation of SSU-rRNA | 4 | 3.4e-04 | 4.6e-02 |
| 3 | protein activation cascade | 3 | 9.0e-05 | 1.4e-01 |
| 3 | regulation of dopamine secretion | 3 | 3.5e-04 | 2.0e-01 |
| 3 | negative regulation of secretion | 5 | 7.0e-04 | 2.6e-01 |
| 3 | phospholipase C-activating G protein-coupled receptor signaling pathway | 4 | 2.0e-03 | 2.9e-01 |
| 3 | acute inflammatory response | 3 | 2.7e-03 | 2.9e-01 |
| 7 | myeloid leukocyte differentiation | 4 | 1.2e-03 | 4.2e-01 |
| 7 | cartilage development | 3 | 4.3e-03 | 4.6e-01 |
| 7 | organic cation transport | 3 | 4.7e-03 | 4.6e-01 |

<details>

<summary>

Code
</summary>

``` r
# Drawn at print size (A4 portrait), so font sizes are real points.
a4 <- c(w = 8.27, h = 11.69)
int3_shapes <- c(`Kelly-specific` = 17, shared = 16, `not classified` = 1)
f4_base <- 8.5
f4_xlim <- c(-2, 2.5); f4_ylim <- c(-4, 10)   # 97.5% of the genes

# Four tracks in a shared 0..1 coordinate system: direction, hazard ratio,
# HIF target, interaction group.
fingerprint <- function(d) {
  hr_lim <- 2                                     # HR track spans 2^-2 .. 2^2
  sh <- 0.17                                      # half track height
  pc  <- function(x) 100 * mean(x)
  # label of a stacked track: its most frequent category, e.g. "98% down"
  top_cat <- function(x) { t <- sort(table(as.character(x)), decreasing = TRUE)
                           sprintf("%.0f%% %s", 100 * t[[1]] / length(x), names(t)[1]) }
  net <- (pc(d$dir == "up") - pc(d$dir == "down")) / 100
  hr  <- pmin(pmax(quantile(d$log2HR, c(.25, .5, .75)) / (2 * hr_lim) + 0.5, 0.01), 0.99)
  stack <- function(v, levs, y) {
    p <- sapply(levs, function(l) mean(v == l))
    tibble(y = y, lvl = levs, xmin = c(0, head(cumsum(p), -1)), xmax = cumsum(p))
  }
  bars <- dplyr::bind_rows(
    tibble(y = 4, lvl = ifelse(net > 0, "up", "down"),
           xmin = pmin(0.5, 0.5 + net / 2), xmax = pmax(0.5, 0.5 + net / 2)),
    stack(as.character(d$hif), names(hif_cols), 2),
    stack(as.character(d$int3), names(int3_cols), 1))
  fills <- c(up = "#C03A3E", down = "#4682C4", hif_cols, int3_cols)
  labs4 <- tibble(y = 4:1,
                  lab = c("hypoxia", "hazard ratio", "HIF target", "Kelly-specific"),
                  val = c(top_cat(d$dir),
                          sprintf("HR %.2f", 2^median(d$log2HR)),
                          top_cat(d$hif),
                          sprintf("%.0f%%", pc(d$int3 == "Kelly-specific"))))
  ggplot() +
    geom_rect(data = tibble(y = 4:1), aes(xmin = 0, xmax = 1, ymin = y - sh, ymax = y + sh),
              fill = "grey93") +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = y - sh, ymax = y + sh, fill = lvl),
              show.legend = FALSE) +
    # zero / reference marks on the two centred tracks
    geom_segment(data = tibble(y = c(4, 3)), aes(x = 0.5, xend = 0.5, y = y - sh, yend = y + sh),
                 colour = "grey40", linewidth = 0.3) +
    geom_segment(data = tibble(x1 = hr[[1]], x2 = hr[[3]]), aes(x = x1, xend = x2, y = 3, yend = 3),
                 colour = "grey25", linewidth = 0.5) +
    geom_point(data = tibble(x = hr[[2]]), aes(x, 3), size = 1.6, colour = "grey10") +
    geom_text(data = labs4, aes(0, y + sh + 0.1, label = lab), hjust = 0, vjust = 0,
              size = 2.45, colour = "grey35") +
    geom_text(data = labs4, aes(1, y + sh + 0.1, label = val), hjust = 1, vjust = 0,
              size = 2.45, colour = "grey10", fontface = "bold") +
    scale_fill_manual(values = fills) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.75, 4.75), expand = c(0, 0)) +
    theme_void()
}

cluster_block <- function(nm, legend = FALSE) {
  d   <- ud %>% dplyr::filter(cluster %in% f4_groups[[nm]])
  col <- cl_cols[[f4_groups[[nm]][1]]]

  # 0. Header: block name and hallmark sets
  hl <- hall_sel %>% dplyr::filter(block == nm)
  p0 <- ggplot() + theme_void(base_size = f4_base) +
    labs(title = paste0("Cluster ", nm, "  ·  ", nrow(d), " genes"),
         subtitle = if (nrow(hl)) stringr::str_wrap(paste(nice_term(head(hl$ID, 2)),
                                                          collapse = "  ·  "), 40) else
                      "no hallmark set enriched") +
    theme(plot.title = element_text(face = "bold", size = 11.5, colour = col, margin = margin(b = 1)),
          plot.subtitle = element_text(size = 8.5, colour = "grey20", face = "bold", lineheight = 1.05))

  # 1. UMAP zoom: square window around the central 98% of the block
  q1 <- quantile(d$U1, c(.01, .99)); q2 <- quantile(d$U2, c(.01, .99))
  half <- max(diff(q1), diff(q2)) / 2 * 1.2
  p1 <- ggplot(ud, aes(U1, U2)) +
    geom_point(colour = "grey85", size = 0.5) +
    geom_point(data = d, colour = col, size = 1.0) +
    coord_equal(xlim = mean(q1) + c(-half, half), ylim = mean(q2) + c(-half, half)) +
    theme_void(base_size = f4_base) +
    theme(panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3))

  # 2. Response vs risk, fixed axes; genes outside sit on the border with an arrow
  d2 <- d %>%
    dplyr::mutate(pt = factor(ifelse(risk == "ns", "ns", as.character(hif)),
                              levels = c("ns", rev(names(hif_cols)))),
                  cx = pmin(pmax(log2HR, f4_xlim[1]), f4_xlim[2]),
                  cy = pmin(pmax(log2FC, f4_ylim[1]), f4_ylim[2]),
                  oob = cx != log2HR | cy != log2FC) %>%
    dplyr::arrange(pt)
  arr <- d2 %>% dplyr::filter(oob) %>%
    dplyr::mutate(ax = cx - sign(log2HR - cx) * 0.05 * diff(f4_xlim),
                  ay = cy - sign(log2FC - cy) * 0.05 * diff(f4_ylim))
  lab <- d %>% dplyr::filter(!is.na(label)) %>% dplyr::slice_max(score, n = 5, with_ties = FALSE) %>%
    dplyr::mutate(cx = pmin(pmax(log2HR, f4_xlim[1]), f4_xlim[2]),
                  cy = pmin(pmax(log2FC, f4_ylim[1]), f4_ylim[2]))
  dummy <- tidyr::expand_grid(pt = factor(levels(d2$pt), levels = levels(d2$pt)),
                              int3 = factor(levels(d$int3), levels = levels(d$int3))) %>%
    dplyr::mutate(cx = 0, cy = 0)
  p2 <- ggplot(d2, aes(cx, cy)) +
    annotate("rect", xmin = log2(1.5), xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#C03A3E", alpha = .06) +
    annotate("rect", xmin = -Inf, xmax = log2(1/1.5), ymin = -Inf, ymax = Inf, fill = "#4682C4", alpha = .06) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_point(data = dummy, aes(colour = pt, shape = int3), alpha = 0) +
    geom_segment(data = arr, aes(x = ax, y = ay, xend = cx, yend = cy, colour = pt),
                 linewidth = 0.3, show.legend = FALSE,
                 arrow = arrow(length = unit(0.045, "in"), type = "closed")) +
    geom_point(aes(colour = pt, shape = int3), size = 1.9, alpha = 0.8, stroke = 0.5) +
    ggrepel::geom_text_repel(data = lab, aes(label = label), size = 2.9, fontface = "bold.italic",
                             max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25,
                             box.padding = 0.35, bg.color = "white", bg.r = 0.12, seed = 1,
                             xlim = f4_xlim + c(0.1, -0.1), ylim = f4_ylim + c(0.3, -0.3)) +
    scale_colour_manual(values = c(hif_cols, ns = "grey70"), breaks = c(names(hif_cols), "ns"),
                        labels = c(names(hif_cols), "HR not significant"), name = NULL, drop = FALSE) +
    scale_shape_manual(values = int3_shapes, name = NULL, drop = FALSE) +
    coord_cartesian(xlim = f4_xlim, ylim = f4_ylim, expand = FALSE, clip = "on") +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16), order = 1),
           shape = guide_legend(override.aes = list(size = 3, stroke = 0.8, alpha = 1, colour = "grey30"),
                                order = 2)) +
    labs(x = "log2 hazard ratio", y = "log2 FC Hx/Nx") +
    theme_minimal(base_size = f4_base) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2),
          axis.title = element_text(face = "bold", size = 8), axis.text = element_text(size = 7.5),
          plot.margin = margin(1, 3, 1, 1))
  # patchwork does not merge the legends of nested blocks, so only one block draws it
  if (!legend) p2 <- p2 + guides(colour = "none", shape = "none")

  # 3. GO terms, name written on the bar, genes in brackets
  g <- go_sel %>% dplyr::filter(block == nm) %>%
    dplyr::mutate(term = paste0(stringr::str_trunc(Description, 34), " (", Count, ")"),
                  term = factor(term, levels = rev(term)))
  p3 <- if (nrow(g) == 0) {
    ggplot() + annotate("text", 0, 0, label = "no GO term (p < 0.01)", colour = "grey50", size = 2.9) +
      theme_void()
  } else {
    ggplot(g, aes(-log10(pvalue), term)) +
      geom_col(aes(alpha = p.adjust < 0.05), fill = col, width = 0.85) +
      geom_text(aes(x = 0, label = term), hjust = 0, nudge_x = 0.04 * max(-log10(g$pvalue)),
                size = 2.7, colour = "grey10") +
      scale_alpha_manual(values = c(`TRUE` = 0.45, `FALSE` = 0.15), guide = "none") +
      scale_x_continuous(expand = expansion(c(0, 0.02))) +
      labs(x = "GO biological process, -log10 p", y = NULL) +
      theme_minimal(base_size = f4_base) +
      theme(panel.grid = element_blank(), axis.text.y = element_blank(),
            axis.line.x = element_line(linewidth = 0.3, colour = "grey40"),
            axis.ticks.x = element_line(linewidth = 0.3, colour = "grey40"),
            axis.title.x = element_text(size = 8), axis.text.x = element_text(size = 7.5))
  }
  p0 + p1 + p2 + fingerprint(d) + p3 +
    plot_layout(design = "AAA\nBCC\nDEE", widths = c(0.8, 0.35, 1.3), heights = c(0.012, 1, 0.8))
}

fig4_plot <- function(blocks, first_legend) {
  wrap_plots(lapply(blocks, function(k) cluster_block(k, legend = k == first_legend)), ncol = 2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.text = element_text(size = 9),
          legend.key.size = unit(1, "lines"), plot.margin = margin(3, 5, 3, 5))
}
f4_title <- function(sub) plot_annotation(
  title = "Gene clusters of the hypoxic response", subtitle = sub,
  theme = theme(plot.title = element_text(face = "bold", size = 13),
                plot.subtitle = element_text(size = 9, colour = "grey30", margin = margin(t = 1, b = 4))))

# Too large for the IDE plot pane: interactively saved as a PNG in cache/ (not
# committed) and opened in an editor tab; browseURL() fails over SSH.
show_a4 <- function(p, name) {
  if (interactive() && !isTRUE(getOption("knitr.in.progress"))) {
    f <- file.path(in_dir, "cache", paste0(name, "_preview.png"))
    ggsave(f, p, width = a4[["w"]], height = a4[["h"]], dpi = 200, bg = "white")
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      rstudioapi::navigateToFile(f) else message(name, " saved to ", f)
    invisible(NULL)
  } else p
}
```

</details>

<details>

<summary>

Code
</summary>

``` r
show_a4(fig4_plot(names(f4_main), names(f4_main)[1]) +
          f4_title(paste0("Leiden clusters of Figure 3: hallmark programs, location in the UMAP, ",
                          "response vs survival risk (top 5 candidates named),\ncluster fingerprint ",
                          "and GO biological processes (light bars: padj >= 0.05)")),
        "fig4")
```

</details>

**Figure 4. The gene clusters of the hypoxic response**

![](Manuscript_Figures_files/figure-gfm/fig4-1.png)<!-- -->

# Figure 5: The clinical reading

Figures 2-4 say which HIF-regulated genes carry a survival association.
This figure turns that around and asks what a drug would do. The thought
experiment: a compound stabilises HIF1A or HIF2A, every gene on that
HIF’s lists moves in its hypoxic direction - up-list genes up, down-list
genes down. A move is **beneficial** when it pushes a protective gene up
or a harmful gene down, and **adverse** the other way round:

|                               | protective gene | harmful gene |
|-------------------------------|-----------------|--------------|
| gene is induced (up list)     | beneficial      | adverse      |
| gene is repressed (down list) | adverse         | beneficial   |

Genes without a survival association (`ns`) are left out of the count.
As in Figure 2: a gene on two lists counts in both.

**This is a correlation argument, not a causal one.** The hazard ratio
comes from expression differences between tumours, so it measures how a
gene behaves in the disease, not what happens when the gene is moved by
a drug. A gene can mark an aggressive tumour without driving it. The
figure ranks hypotheses to test, nothing more. Two further limits: the
HIF lists come from one cell line (Kelly, MYCN-amplified), and a drug
stabilising a HIF does not reproduce the hypoxic response exactly -
hypoxia moves much else besides.

Panels: **A** the balance of beneficial and adverse moves per HIF; **B**
the HIF2A genes with a survival association in their quadrants, the top
candidates named; **C** one example gene per quadrant of B (highest
candidate score): normalized counts in all lines - the HIF2A KO shows
whether the response depends on HIF2A - and overall survival of the
tumours split at the gene’s median expression. The hallmark programmes
behind the quadrants are in the table below the figure.

Tumour data for the survival curves in panel C (also used for Figures 6
and 7): the 478 primary neuroblastomas of the HR cohort, Agilent array,
best probe per gene, log2 with a floor at 16 (as in the Dive), with MYCN
status and overall survival (death of disease).

<details>

<summary>

Code
</summary>

``` r
# Raw log2 intensities, cached: the 230 MB xlsx is not in git (only needed once).
tu_l2_file <- file.path(in_dir, "cache", "tumour_log2.rds")
if (!file.exists(tu_l2_file)) {
  arr  <- readxl::read_xlsx(file.path(in_dir, "primary_nb_microarra_Counts_4v1.xlsx"))
  scol <- grep("^X\\d", names(arr), value = TRUE)
  lg   <- log2(pmax(as.matrix(arr[, scol]), 16))
  keep <- !is.na(arr$Ensembl) & grepl("^ENSG", arr$Ensembl)
  best <- tibble(i = which(keep), Ensembl = arr$Ensembl[keep], m = rowMeans(lg[keep, ])) %>%
    dplyr::group_by(Ensembl) %>% dplyr::slice_max(m, n = 1, with_ties = FALSE)
  lg <- lg[best$i, ]; rownames(lg) <- best$Ensembl
  saveRDS(lg, tu_l2_file)
}
tu_l2 <- readRDS(tu_l2_file)

tu_meta <- read.csv(file.path(in_dir, "Primary_NB_Microarray_meta", "metadata_nb.csv"),
                    check.names = FALSE)[, -1]
names(tu_meta) <- make.names(names(tu_meta))
tu_meta <- tu_meta %>%
  dplyr::transmute(sample = paste0("X", Scan_Name),
                   MYCN = dplyr::case_when(MYCN == "amplified" ~ "amplified",
                                           grepl("^not amplified", MYCN) ~ "not amplified"),
                   OS = as.numeric(OS), dead = as.integer(death_of_disease == "deceased")) %>%
  dplyr::filter(sample %in% colnames(tu_l2))
```

</details>

<details>

<summary>

Code
</summary>

``` r
f5 <- g_hr4 %>%
  dplyr::mutate(hif = sub(" .*", "", group), dir = sub(".* ", "", group),
                effect = factor(dplyr::case_when(
                  risk == "ns"                            ~ "no association",
                  (dir == "up") == (risk == "protective") ~ "beneficial",
                  TRUE                                    ~ "adverse"),
                  levels = c("beneficial", "adverse", "no association")))
f5_cols <- c(beneficial = "#2E8B57", adverse = "#C03A3E", `no association` = "grey80")

bal <- f5 %>% dplyr::filter(effect != "no association") %>% dplyr::count(hif, effect)
bal_stat <- bal %>% tidyr::pivot_wider(names_from = effect, values_from = n) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(ratio = round(beneficial / adverse, 2),
                p = binom.test(beneficial, beneficial + adverse)$p.value) %>%
  dplyr::ungroup()
tab(bal_stat %>% dplyr::mutate(p = sprintf("%.1e", p)),
    "Gene moves under HIF stabilisation (binomial test beneficial vs adverse)")
```

</details>

**Gene moves under HIF stabilisation (binomial test beneficial vs
adverse)**

| hif   | beneficial | adverse | ratio | p       |
|:------|-----------:|--------:|------:|:--------|
| HIF1A |         17 |      16 |  1.06 | 1.0e+00 |
| HIF2A |        136 |      55 |  2.47 | 4.2e-09 |

<details>

<summary>

Code
</summary>

``` r
# Hallmark enrichment of the four quadrants, to show which program carries the
# balance. Same universe as Figure 4.
quad_sets <- f5 %>% dplyr::filter(effect != "no association") %>%
  dplyr::mutate(q = paste0(hif, " | ", dir, ", ", risk)) %>%
  split(., .$q) %>% lapply(function(x) to_sym(x$Ensembl))
quad_hall <- purrr::imap_dfr(quad_sets, function(g, nm) {
  r <- clusterProfiler::enricher(g, universe = hall_univ, TERM2GENE = hall_t2g,
                                 minGSSize = 10, pvalueCutoff = 1, qvalueCutoff = 1)
  if (is.null(r)) tibble() else tibble::as_tibble(r@result) %>% dplyr::mutate(quad = nm)
})
quad_keep <- quad_hall %>% dplyr::filter(p.adjust < 0.05) %>% dplyr::pull(ID) %>% unique()
tab(quad_hall %>% dplyr::filter(ID %in% quad_keep) %>%
      dplyr::transmute(quadrant = quad, hallmark = nice_term(ID), genes = Count,
                       padj = sprintf("%.1e", p.adjust)) %>%
      dplyr::arrange(quadrant, padj),
    "Hallmark sets enriched in at least one quadrant (padj < 0.05)")
```

</details>

**Hallmark sets enriched in at least one quadrant (padj \< 0.05)**

| quadrant                  | hallmark           | genes | padj    |
|:--------------------------|:-------------------|------:|:--------|
| HIF1A \| up, harmful      | Glycolysis         |     3 | 1.5e-02 |
| HIF1A \| up, harmful      | Spermatogenesis    |     2 | 3.5e-02 |
| HIF1A \| up, harmful      | Hypoxia            |     5 | 3.6e-05 |
| HIF1A \| up, protective   | Glycolysis         |     2 | 1.7e-01 |
| HIF1A \| up, protective   | Hypoxia            |     4 | 3.0e-03 |
| HIF2A \| down, harmful    | E2F targets        |     6 | 2.7e-03 |
| HIF2A \| down, harmful    | MYC targets v2     |     6 | 4.3e-06 |
| HIF2A \| down, protective | Glycolysis         |     1 | 1.9e-01 |
| HIF2A \| up, harmful      | Hypoxia            |     1 | 4.3e-01 |
| HIF2A \| up, harmful      | E2F targets        |     1 | 4.5e-01 |
| HIF2A \| up, protective   | Hedgehog signaling |     3 | 2.7e-02 |
| HIF2A \| up, protective   | Hypoxia            |     1 | 7.1e-01 |
| HIF2A \| up, protective   | Glycolysis         |     1 | 7.1e-01 |

<details>

<summary>

Code
</summary>

``` r
# A: balance of beneficial and adverse moves per HIF
pA <- ggplot(bal %>% dplyr::mutate(x = ifelse(effect == "adverse", -n, n)),
             aes(x, forcats::fct_rev(hif), fill = effect)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_text(aes(label = n, hjust = ifelse(effect == "adverse", 1.3, -0.3)), size = 3.4,
            fontface = "bold", colour = "grey20") +
  geom_text(data = bal_stat, aes(x = 0, y = forcats::fct_rev(hif),
                                 label = sprintf("%.1fx", ratio)), inherit.aes = FALSE,
            vjust = -2.2, size = 3.2, colour = "grey30", fontface = "bold") +
  scale_fill_manual(values = f5_cols, name = NULL) +
  scale_x_continuous(labels = abs, expand = expansion(mult = 0.18)) +
  labs(title = "A", subtitle = "Gene moves if this HIF is stabilised",
       x = "genes with a survival association", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", axis.text.y = element_text(face = "bold", size = 11))

# B: the HIF2A genes with a survival association; beneficial quadrants green
f5c <- f5 %>% dplyr::filter(hif == "HIF2A", effect != "no association")
cand5 <- f5c %>% dplyr::filter(!is.na(label)) %>%
  dplyr::group_by(dir, risk) %>% dplyr::slice_max(score, n = 6, with_ties = FALSE) %>% dplyr::ungroup()
xr <- max(abs(f5c$log2HR)) * 1.02
yr <- range(f5c$log2FC)
pC <- ggplot(f5c, aes(log2HR, log2FC)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf, fill = f5_cols[["beneficial"]], alpha = .07) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = f5_cols[["beneficial"]], alpha = .07) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = f5_cols[["adverse"]], alpha = .07) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = f5_cols[["adverse"]], alpha = .07) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_point(aes(colour = effect), size = 1.9, alpha = 0.65, stroke = 0) +
  ggrepel::geom_text_repel(data = cand5, aes(label = label, colour = effect), size = 3.2,
                           fontface = "bold.italic", show.legend = FALSE, max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.3, box.padding = 0.45,
                           bg.color = "white", bg.r = 0.12, seed = 1,
                           ylim = yr + c(0.11, -0.11) * diff(yr)) +
  annotate("text", x = c(-xr, xr, -xr, xr), y = c(Inf, Inf, -Inf, -Inf), hjust = c(0, 1, 0, 1),
           vjust = c(1.4, 1.4, -0.8, -0.8), size = 3.1, fontface = "bold",
           colour = f5_cols[c("beneficial", "adverse", "adverse", "beneficial")],
           label = c("induced & protective\nbeneficial", "induced & harmful\nadverse",
                     "repressed & protective\nadverse", "repressed & harmful\nbeneficial")) +
  scale_colour_manual(values = f5_cols, name = NULL) +
  scale_x_continuous(limits = c(-xr, xr)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "B", subtitle = "HIF2A genes with a survival association",
       x = "Survival risk (log2 hazard ratio)", y = "Hypoxic response (log2 FC Hx/Nx, Kelly WT)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

# C: one example gene per HIF2A quadrant, the highest candidate score:
# expression in all lines (top) and survival in the tumours (bottom)
gene_desc <- read.delim(file.path(in_dir, "cache", "Homo_sapiens.gene_info.gz"), quote = "") %>%
  dplyr::filter(grepl("Ensembl:ENSG", dbXrefs)) %>%
  dplyr::transmute(Ensembl = sub(".*Ensembl:(ENSG[0-9]+).*", "\\1", dbXrefs), desc = description) %>%
  dplyr::distinct(Ensembl, .keep_all = TRUE)
f5_ex <- f5c %>% dplyr::filter(!is.na(label), Ensembl %in% rownames(cnt$mat), Ensembl %in% rownames(tu_l2)) %>%
  dplyr::mutate(quad = paste0(ifelse(dir == "up", "induced", "repressed"), ", ", risk),
                quad = factor(quad, c("induced, protective", "repressed, harmful",
                                      "induced, harmful", "repressed, protective"))) %>%
  dplyr::group_by(quad) %>% dplyr::slice_max(score, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::arrange(quad) %>%
  dplyr::left_join(gene_desc, by = "Ensembl")
cnt <- load_counts(f5_ex$Ensembl)

km_panel <- function(ens) {
  d <- tu_meta %>% dplyr::mutate(expr = tu_l2[ens, sample]) %>%
    dplyr::filter(!is.na(OS), !is.na(dead), !is.na(expr)) %>%
    dplyr::mutate(grp = factor(ifelse(expr > stats::median(expr), "high", "low"), c("high", "low")),
                  yrs = OS / 365.25)
  fit <- survival::survfit(survival::Surv(yrs, dead) ~ grp, data = d)
  st  <- dplyr::bind_rows(tibble(grp = c("high", "low"), t = 0, s = 1),
                          tibble(grp = rep(sub("grp=", "", names(fit$strata)), fit$strata),
                                 t = fit$time, s = fit$surv))
  p <- 1 - stats::pchisq(survival::survdiff(survival::Surv(yrs, dead) ~ grp, data = d)$chisq, 1)
  ggplot(st, aes(t, s, colour = grp)) +
    geom_step(linewidth = 0.6) +
    annotate("text", x = Inf, y = 0.04, hjust = 1.05, vjust = 0, size = 2.7,
             label = sprintf("log-rank p = %.1e", p)) +
    scale_colour_manual(values = c(high = "grey10", low = "grey65"), name = "expression in tumour") +
    scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
    labs(x = "years", y = "overall survival") +
    theme_classic(base_size = 9) +
    theme(legend.position = "bottom", plot.margin = margin(2, 4, 2, 4))
}
cards <- lapply(seq_len(nrow(f5_ex)), function(i) {
  x <- f5_ex[i, ]
  count_panel(x$Ensembl, x$label,
              paste0(stringr::str_wrap(dplyr::coalesce(x$desc, ""), 34), "\n",
                     x$quad, " - ", x$effect, ", HR ", sprintf("%.2f", x$HR)),
              x_axis = TRUE) +
    theme(plot.title = element_text(colour = f5_cols[[as.character(x$effect)]])) +
    km_panel(x$Ensembl) + plot_layout(ncol = 1, heights = c(1, 0.85))
})
pC_head <- ggplot() + theme_void() +
  labs(title = "C", subtitle = paste0("Example genes, one per quadrant of B (highest candidate score): ",
                                      "expression in the lines (top), survival in the 478 tumours, ",
                                      "split at the median (bottom)")) +
  theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 10.5))

(((pA | pC) + plot_layout(widths = c(1, 1.4))) /
   pC_head / wrap_plots(cards, nrow = 1)) +
  plot_layout(heights = c(1, 0.02, 1.15)) +
  plot_annotation(title = "If a drug stabilised HIF1A or HIF2A, which way would the prognostic genes move?",
                  subtitle = paste0("Beneficial = a protective gene induced or a harmful gene repressed. ",
                                    "Hazard ratio from the high-risk microarray cohort; association, not causation."),
                  theme = fig_title_theme) &
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "grey30"))
```

</details>

**Figure 5. What HIF stabilisation would move**

![](Manuscript_Figures_files/figure-gfm/fig5-1.png)<!-- -->

**Top 5 candidates per HIF, direction and risk class**

| HIF | move | risk | effect | gene | log2FC | HR | baseMean | pubmed_total | score |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|
| HIF1A | down | protective | adverse | LAMA4 | -3.1 | 0.55 | 368 | 141 | 0.58 |
| HIF1A | down | protective | adverse | DAPK2 | -1.1 | 0.62 | 24 | 72 | 0.30 |
| HIF1A | down | harmful | beneficial | C20orf144 | -2.1 | 4.58 | 4 | 3 | 0.20 |
| HIF1A | up | protective | beneficial | BCAM | 8.3 | 0.37 | 423 | 98 | 0.74 |
| HIF1A | up | protective | beneficial | PGM1 | 1.4 | 0.54 | 6152 | 152 | 0.71 |
| HIF1A | up | protective | beneficial | P4HA2 | 3.2 | 0.65 | 2251 | 106 | 0.71 |
| HIF1A | up | protective | beneficial | ANKZF1 | 3.0 | 0.33 | 3806 | 54 | 0.70 |
| HIF1A | up | protective | beneficial | WIPF3 | 6.3 | 0.49 | 650 | 28 | 0.65 |
| HIF1A | up | harmful | adverse | PGK1 | 2.4 | 4.39 | 65124 | 461 | 0.83 |
| HIF1A | up | harmful | adverse | PDK1 | 2.4 | 2.39 | 12051 | 165 | 0.75 |
| HIF1A | up | harmful | adverse | FAM162A | 2.7 | 1.70 | 11823 | 53 | 0.75 |
| HIF1A | up | harmful | adverse | PPP1R13L | 3.5 | 1.67 | 625 | 225 | 0.64 |
| HIF1A | up | harmful | adverse | GYS1 | 2.0 | 5.40 | 3668 | 124 | 0.63 |
| HIF2A | down | protective | adverse | CD44 | -3.6 | 0.65 | 266 | 3514 | 0.69 |
| HIF2A | down | protective | adverse | MMP15 | -2.1 | 0.45 | 1107 | 107 | 0.61 |
| HIF2A | down | protective | adverse | HRK | -2.0 | 0.56 | 625 | 80 | 0.58 |
| HIF2A | down | protective | adverse | REEP1 | -2.5 | 0.51 | 353 | 81 | 0.57 |
| HIF2A | down | protective | adverse | RIMS3 | -1.7 | 0.50 | 6875 | 22 | 0.56 |
| HIF2A | down | harmful | beneficial | MTHFD1 | -2.0 | 4.04 | 8297 | 454 | 0.74 |
| HIF2A | down | harmful | beneficial | MYBBP1A | -1.8 | 1.86 | 6914 | 336 | 0.74 |
| HIF2A | down | harmful | beneficial | NME1 | -1.6 | 4.50 | 21690 | 1149 | 0.73 |
| HIF2A | down | harmful | beneficial | TBX2 | -2.9 | 1.60 | 13298 | 90 | 0.72 |
| HIF2A | down | harmful | beneficial | CABLES1 | -3.7 | 3.41 | 1025 | 77 | 0.70 |
| HIF2A | up | protective | beneficial | ARHGEF6 | 7.2 | 0.66 | 4085 | 101 | 0.85 |
| HIF2A | up | protective | beneficial | HEY1 | 4.0 | 0.66 | 7742 | 208 | 0.84 |
| HIF2A | up | protective | beneficial | TNFAIP3 | 6.5 | 0.65 | 132 | 935 | 0.78 |
| HIF2A | up | protective | beneficial | PIK3R1 | 1.6 | 0.36 | 9573 | 1008 | 0.78 |
| HIF2A | up | protective | beneficial | ACHE | 5.4 | 0.41 | 203 | 375 | 0.78 |
| HIF2A | up | harmful | adverse | ADM | 7.7 | 1.74 | 1109 | 453 | 0.74 |
| HIF2A | up | harmful | adverse | SPNS2 | 6.5 | 1.79 | 1478 | 41 | 0.71 |
| HIF2A | up | harmful | adverse | VGF | 3.4 | 1.54 | 4255 | 98 | 0.71 |
| HIF2A | up | harmful | adverse | H1-2 | 3.0 | 2.04 | 3694 | 282 | 0.71 |
| HIF2A | up | harmful | adverse | CCP110 | 2.4 | 4.24 | 8671 | 131 | 0.68 |

# Primary tumours: how hypoxic?

Do the primary tumours carry the hypoxia signature of the cell lines -
and are they, overall, closer to hypoxic or to normoxic Kelly? Two
questions with two very different footings:

1.  **Relative** (Figure 6): which tumours are more hypoxic than others,
    and does it matter for survival? This only needs the tumours
    themselves and is well founded.
2.  **Absolute** (Figure 7): where do the tumours sit between normoxic
    and hypoxic Kelly? This compares a microarray of tissue with RNA-seq
    of a cell line in culture and is an approximation at best.

Tumour data: the 478 primary neuroblastomas of the HR cohort (Agilent
array; best probe per gene, log2 with a floor at 16, as in the Dive),
with MYCN status and overall survival (death of disease) from the
clinical table.

<details>

<summary>

Code
</summary>

``` r
tu_z <- t(scale(t(tu_l2)))                        # per gene across tumours
tu_z <- tu_z[rowSums(is.na(tu_z)) == 0, ]

# Gene sets. Hallmark sets lose every gene of the four full lists, so they are
# independent of our selection.
ens_of <- function(sym) unique(master$Ensembl[master$symbol %in% sym])
on_lists <- unique(lists_full$Ensembl)
tu_sets <- list(
  `HIF1A induced`    = genes$Ensembl[genes$dir == "up" & genes$hif == "HIF1A"],
  `HIF2A induced`    = genes$Ensembl[genes$dir == "up" & genes$hif == "HIF2A"],
  `repressed`        = genes$Ensembl[genes$dir == "down"],
  `Hallmark hypoxia` = setdiff(ens_of(hall_t2g$gene[hall_t2g$term == "HYPOXIA"]), on_lists),
  `proliferation`    = setdiff(ens_of(hall_t2g$gene[hall_t2g$term %in% c("E2F_TARGETS", "G2M_CHECKPOINT")]),
                               on_lists))
tu_sets <- lapply(tu_sets, intersect, rownames(tu_z))
tu_score <- sapply(tu_sets, function(g) colMeans(tu_z[g, , drop = FALSE]))
tu_score <- cbind(tu_score, `MYCN expression` = tu_z["ENSG00000134323", ])

tab(tibble(set = names(tu_sets), genes = lengths(tu_sets),
           definition = c(
             "on the HIF1A up list only (CUT&RUN-filtered); genes on both up lists are left out",
             "on the HIF2A up list only (CUT&RUN-filtered); genes on both up lists are left out",
             "on any of the two down lists (HIF1A, HIF2A or both; CUT&RUN-filtered)",
             "MSigDB HALLMARK_HYPOXIA without any gene of the four full lists",
             "MSigDB HALLMARK_E2F_TARGETS + G2M_CHECKPOINT without any gene of the four full lists")),
    paste0("Gene sets scored in ", ncol(tu_z), " tumours (genes measured on the array)"))
```

</details>

**Gene sets scored in 478 tumours (genes measured on the array)**

| set | genes | definition |
|:---|---:|:---|
| HIF1A induced | 104 | on the HIF1A up list only (CUT&RUN-filtered); genes on both up lists are left out |
| HIF2A induced | 401 | on the HIF2A up list only (CUT&RUN-filtered); genes on both up lists are left out |
| repressed | 125 | on any of the two down lists (HIF1A, HIF2A or both; CUT&RUN-filtered) |
| Hallmark hypoxia | 153 | MSigDB HALLMARK_HYPOXIA without any gene of the four full lists |
| proliferation | 310 | MSigDB HALLMARK_E2F_TARGETS + G2M_CHECKPOINT without any gene of the four full lists |

## Relative: hypoxia programmes across the tumours

**How the scores are made.** Only tumour data enter here; the cell lines
only define the gene sets. For every gene, its log2 intensity is turned
into a z-score across the 478 tumours (how many standard deviations a
tumour lies above or below that gene’s cohort mean). The **score** of a
tumour for a set is the mean of these z-scores over the set’s genes:
positive = the set is higher than in the average tumour. It is not a
correlation and not a fit. Panel A then correlates these scores between
sets across the 478 tumours (Pearson), panel B compares them between
MYCN-amplified and non-amplified tumours (clinical table; MYCN gain
counts as not amplified; Wilcoxon test), and panel C puts each score
into a Cox model of overall survival (death of disease = event, all
other patients censored at last follow-up), per standard deviation of
the score, alone and together with MYCN amplification.

If the hypoxia programme is active to different degrees in different
tumours, its genes should rise and fall together across the cohort. They
do (table below: the mean pairwise correlation is about ten times that
of random gene sets of the same size). The **induced genes** carry a
real hypoxia signal in the tumours: their score follows the independent
Hallmark hypoxia set (r = 0.71 for HIF1A and HIF2A induced genes
together). The **repressed genes** do not (r = -0.06): in the tumours
they read out proliferation (r = 0.61 with the E2F / G2M set) - they are
the MYC / E2F block of Figures 4 and 5.

**Coherence across tumours: mean pairwise correlation of the set’s
genes**

| set           | genes | mean r | random, mean | random, 95% |
|:--------------|------:|-------:|-------------:|------------:|
| HIF1A induced |   104 |  0.024 |        0.001 |       0.005 |
| HIF2A induced |   401 |  0.028 |        0.002 |       0.003 |
| repressed     |   125 |  0.035 |        0.002 |       0.005 |

<details>

<summary>

Code
</summary>

``` r
tu_d <- tibble(sample = rownames(tu_score)) %>% dplyr::bind_cols(tibble::as_tibble(tu_score)) %>%
  dplyr::inner_join(tu_meta, by = "sample")

# A: how the scores go together
cm <- cor(tu_score)
pA6 <- ggplot(tidyr::expand_grid(a = factor(colnames(cm), colnames(cm)),
                                 b = factor(colnames(cm), rev(colnames(cm)))) %>%
                dplyr::mutate(r = cm[cbind(as.character(a), as.character(b))]),
              aes(a, b, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3.3) +
  scale_fill_gradient2(low = "#4682C4", mid = "white", high = "#C03A3E", limits = c(-1, 1), name = "r") +
  labs(title = "A", subtitle = "Pearson correlation of the scores across 478 tumours", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(),
        plot.title = element_text(face = "bold"))

# B: by MYCN status
tu_long <- tu_d %>% dplyr::filter(!is.na(MYCN)) %>%
  tidyr::pivot_longer(names(tu_sets)[1:4], names_to = "set", values_to = "score") %>%
  dplyr::mutate(set = factor(set, names(tu_sets)[1:4]))
tu_p <- tu_long %>% dplyr::group_by(set) %>%
  dplyr::summarise(p = wilcox.test(score ~ MYCN)$p.value, y = max(score)) %>%
  dplyr::mutate(lab = dplyr::case_when(p < 1e-16 ~ "p < 1e-16", p < 0.001 ~ sprintf("p = %.0e", p),
                                       TRUE ~ sprintf("p = %.2f", p)))
pB6 <- ggplot(tu_long, aes(set, score, fill = MYCN)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.4, width = 0.7, linewidth = 0.3) +
  geom_text(data = tu_p, aes(set, y + 0.12, label = lab), inherit.aes = FALSE, size = 3) +
  scale_fill_manual(values = c(amplified = "#B57BB5", `not amplified` = "#5F7A8F"), name = NULL) +
  labs(title = "B", subtitle = paste0("Score by MYCN status (amplified ", sum(tu_d$MYCN == "amplified", na.rm = TRUE),
                                      ", not amplified ", sum(tu_d$MYCN == "not amplified", na.rm = TRUE),
                                      "); Wilcoxon test"), x = NULL, y = "score (mean z)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold"))

# C: survival, hazard ratio per SD of the score, alone and with MYCN status
cox_row <- function(v, adj) {
  dd <- tu_d %>% dplyr::transmute(OS, dead, x = as.numeric(scale(.data[[v]])), amp = MYCN == "amplified")
  f  <- if (adj) survival::coxph(survival::Surv(OS, dead) ~ x + amp, data = dd) else
                 survival::coxph(survival::Surv(OS, dead) ~ x, data = dd)
  s <- summary(f)$conf.int[1, ]
  tibble(set = v, model = ifelse(adj, "adjusted for MYCN amp", "score alone"),
         HR = s[["exp(coef)"]], lo = s[["lower .95"]], hi = s[["upper .95"]],
         p = summary(f)$coefficients[1, "Pr(>|z|)"])
}
tu_cox <- dplyr::bind_rows(lapply(colnames(tu_score)[1:5], function(v)
  dplyr::bind_rows(cox_row(v, FALSE), cox_row(v, TRUE)))) %>%
  dplyr::mutate(set = factor(set, rev(colnames(tu_score)[1:5])))
pC6 <- ggplot(tu_cox, aes(HR, set, colour = model)) +
  geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.35) +
  scale_x_log10() +
  scale_colour_manual(values = c(`score alone` = "grey20", `adjusted for MYCN amp` = "#E69F00"), name = NULL) +
  labs(title = "C", subtitle = "Cox model, overall survival:\nhazard ratio per SD of the score (95% CI)",
       x = "hazard ratio (log scale)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

pA6 + pB6 + pC6 + plot_layout(widths = c(1, 1.15, 1)) +
  plot_annotation(title = "Hypoxia programmes across primary neuroblastomas",
                  subtitle = paste0(nrow(tu_d), " tumours, ", sum(tu_d$dead, na.rm = TRUE),
                                    " deaths of disease. Score of a tumour = mean z-score (across tumours) ",
                                    "of the genes of a set"),
                  caption = stringr::str_wrap(paste0("Sets: HIF1A / HIF2A induced = genes on the HIF1A / HIF2A up list only ",
                                   "(CUT&RUN-filtered); repressed = genes on any down list; Hallmark hypoxia and ",
                                   "proliferation (E2F + G2M) = MSigDB sets without any list gene. ",
                                   "MYCN expression = z-score of MYCN itself."), 200),
                  theme = fig_title_theme + theme(plot.caption = element_text(size = 9.5, colour = "grey30", hjust = 0)))
```

</details>

**Figure 6. Hypoxia programmes across 478 primary neuroblastomas**

![](Manuscript_Figures_files/figure-gfm/fig6-1.png)<!-- -->

**Cox models: overall survival per SD of the score, alone and with MYCN
amplification**

| set              | model                 |   HR |   lo |   hi | p       |
|:-----------------|:----------------------|-----:|-----:|-----:|:--------|
| proliferation    | adjusted for MYCN amp | 2.00 | 1.54 | 2.59 | 2.2e-07 |
| proliferation    | score alone           | 2.60 | 2.07 | 3.28 | 3.9e-16 |
| Hallmark hypoxia | adjusted for MYCN amp | 1.06 | 0.87 | 1.29 | 5.5e-01 |
| Hallmark hypoxia | score alone           | 1.03 | 0.83 | 1.27 | 7.8e-01 |
| repressed        | adjusted for MYCN amp | 1.73 | 1.35 | 2.20 | 1.3e-05 |
| repressed        | score alone           | 2.46 | 2.06 | 2.93 | 1.3e-23 |
| HIF2A induced    | adjusted for MYCN amp | 0.82 | 0.66 | 1.01 | 6.7e-02 |
| HIF2A induced    | score alone           | 0.51 | 0.42 | 0.63 | 4.3e-10 |
| HIF1A induced    | adjusted for MYCN amp | 1.21 | 1.00 | 1.45 | 4.9e-02 |
| HIF1A induced    | score alone           | 1.21 | 0.98 | 1.49 | 7.3e-02 |

**Reading.** The hypoxia level as such - the generic Hallmark set - is
not prognostic. What matters is *which* programme is up: tumours with a
high **HIF2A** programme are less proliferative, rarely MYCN-amplified
and do better, but most of that goes with MYCN status (adjusted HR in
the table). The **HIF1A** programme is not lower in MYCN-amplified
tumours and leans harmful, also with MYCN in the model. Caution: many
HIF2A targets are also differentiation genes, so a high HIF2A score may
mark a more differentiated tumour rather than more hypoxia.

## Absolute: between normoxic and hypoxic Kelly?

Microarray intensities and RNA-seq counts are on different scales, so
the genes cannot be compared directly. What can be compared is a gene’s
**rank within its sample**, against genes that sit at the same rank in
normoxic Kelly:

1.  In every sample (Kelly WT, SK-N-AS, SH-SY5Y in Nx and Hx; every
    tumour), all genes measured on both platforms are ranked (0 =
    lowest, 1 = highest). RNA-seq counts are divided by the length of
    the canonical transcript first (from Ensembl), as the array has no
    length bias.
2.  Every gene of a set gets 10 **control genes**: unchanged in Kelly
    (padj \>= 0.05), on none of the lists, at the closest rank in
    normoxic Kelly.
3.  Per sample: mean rank of the set minus mean rank of its controls. In
    normoxic Kelly this is 0 by construction; in hypoxic Kelly it is the
    hypoxia shift.
4.  **Position** = this difference / the hypoxia shift of Kelly: **0 =
    like normoxic Kelly, 1 = like hypoxic Kelly**.
5.  The same is done for random sets of genes (with their own controls),
    to see how far platform and tissue alone move a set (grey band,
    95%).

<details>

<summary>

Code
</summary>

``` r
tu_tl_file <- file.path(in_dir, "cache", "ensembl_tx_length.rds")
if (!file.exists(tu_tl_file)) {
  mart <- biomaRt::useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
  saveRDS(biomaRt::getBM(attributes = c("ensembl_gene_id", "ensembl_transcript_id",
                                        "transcript_length", "transcript_is_canonical"), mart = mart),
          tu_tl_file)
}
tu_abs_sets <- list(
  `all induced`            = genes$Ensembl[genes$dir == "up"],
  `HIF1A induced`          = tu_sets[["HIF1A induced"]],
  `HIF2A induced`          = tu_sets[["HIF2A induced"]],
  `induced, shared`        = genes$Ensembl[genes$dir == "up" & genes$int_group == "shared"],
  `induced, Kelly-specific` = genes$Ensembl[genes$dir == "up" & genes$int_group == "Kelly-specific"],
  `all repressed`          = genes$Ensembl[genes$dir == "down"],
  `Hallmark hypoxia`       = tu_sets[["Hallmark hypoxia"]])

tu_pos_file <- file.path(in_dir, "cache", "tumour_position.rds")
tu_pos <- if (file.exists(tu_pos_file)) readRDS(tu_pos_file) else NULL
if (is.null(tu_pos) || !identical(tu_pos$sets, tu_abs_sets)) {
  loadNamespace("DESeq2")
  dk <- readRDS(file.path(gdrive, "dds_filtered_with_metadata.rds")); dk <- dk[, dk$genotype == "WT"]
  e <- new.env(); load(file.path(gdrive, "SKNAS_SHSY5Y.dds"), envir = e); db <- e$dds
  cl <- cbind(DESeq2::counts(dk), DESeq2::counts(db)[match(rownames(dk), rownames(db)), ])
  cl_info <- tibble(sample = colnames(cl), line = c(rep("Kelly", ncol(dk)), as.character(db$Celltype)),
                    cond = c(as.character(dk$condition), ifelse(db$Condition == "Hypoxia", "Hx", "Nx")))
  tl <- readRDS(tu_tl_file) %>% dplyr::filter(transcript_is_canonical %in% 1) %>%
    dplyr::distinct(ensembl_gene_id, .keep_all = TRUE)
  len <- setNames(tl$transcript_length / 1000, tl$ensembl_gene_id)
  kn <- cl_info$line == "Kelly" & cl_info$cond == "Nx"
  univ <- Reduce(intersect, list(rownames(tu_l2), rownames(cl), names(len)))
  univ <- univ[rowSums(is.na(cl[univ, ])) == 0 & rowMeans(cl[univ, kn]) > 0]
  rk <- function(m) apply(m, 2, function(x) (rank(x) - 0.5) / length(x))
  r_cl <- rk(cl[univ, ] / len[univ]); r_tu <- rk(tu_l2[univ, ])
  ref  <- rowMeans(r_cl[, kn])
  changed <- master$Ensembl[!is.na(master$Kelly.Hx.vs.Nx.padj) & master$Kelly.Hx.vs.Nx.padj < 0.05]
  pool <- setdiff(univ, c(changed, on_lists))
  ctrl <- function(g, from) lapply(g, function(x) from[order(abs(ref[from] - ref[x]))[1:10]])
  delta <- function(g, ct, R) colMeans(R[g, , drop = FALSE]) -
    colMeans(t(sapply(seq_along(g), function(i) colMeans(R[ct[[i]], , drop = FALSE]))))
  set.seed(1)
  res <- purrr::imap(tu_abs_sets, function(g, nm) {
    g <- intersect(g, univ); ct <- ctrl(g, pool)
    null <- replicate(30, { a <- sample(pool, length(g)); rest <- setdiff(pool, a)
                            mean(delta(a, ctrl(a, rest), r_tu)) })
    list(n = length(g), cl = delta(g, ct, r_cl), tu = delta(g, ct, r_tu), null = null)
  })
  tu_pos <- list(sets = tu_abs_sets, res = res, cl_info = cl_info, n_univ = length(univ))
  saveRDS(tu_pos, tu_pos_file)
}

# Positions on the Kelly Nx (0) to Kelly Hx (1) scale
pos_tab <- purrr::imap_dfr(tu_pos$res, function(x, nm) {
  hx <- mean(x$cl[tu_pos$cl_info$line == "Kelly" & tu_pos$cl_info$cond == "Hx"])
  dplyr::bind_rows(
    tibble(set = nm, who = "tumour", pos = x$tu / hx),
    tu_pos$cl_info %>% dplyr::mutate(set = nm, who = paste(line, cond), pos = x$cl / hx) %>%
      dplyr::select(set, who, pos)) %>%
    dplyr::mutate(n = x$n, null_lo = quantile(x$null / hx, .025), null_hi = quantile(x$null / hx, .975))
}) %>% dplyr::mutate(set = factor(set, rev(names(tu_abs_sets))))

tab(pos_tab %>% dplyr::filter(who == "tumour") %>% dplyr::group_by(set) %>%
      dplyr::summarise(genes = n[1], median = round(median(pos), 2), `10%` = round(quantile(pos, .1), 2),
                       `90%` = round(quantile(pos, .9), 2),
                       `% beyond normoxic Kelly` = round(100 * mean(pos > 0)),
                       `null band` = sprintf("%.2f to %.2f", null_lo[1], null_hi[1])) %>%
      dplyr::arrange(dplyr::desc(set)),
    paste0("Tumour position on the scale normoxic Kelly (0) to hypoxic Kelly (1); ",
           tu_pos$n_univ, " genes on both platforms"))
```

</details>

**Tumour position on the scale normoxic Kelly (0) to hypoxic Kelly (1);
19558 genes on both platforms**

| set | genes | median | 10% | 90% | % beyond normoxic Kelly | null band |
|:---|---:|---:|---:|---:|---:|:---|
| all induced | 511 | -0.39 | -0.49 | -0.30 | 0 | -0.08 to 0.16 |
| HIF1A induced | 99 | -0.37 | -0.45 | -0.25 | 0 | -0.19 to 0.23 |
| HIF2A induced | 396 | -0.40 | -0.52 | -0.29 | 0 | -0.13 to 0.18 |
| induced, shared | 306 | -0.46 | -0.56 | -0.37 | 0 | -0.14 to 0.17 |
| induced, Kelly-specific | 200 | -0.26 | -0.42 | -0.11 | 2 | -0.12 to 0.20 |
| all repressed | 125 | 0.76 | 0.59 | 0.87 | 100 | -0.25 to 0.33 |
| Hallmark hypoxia | 138 | -0.23 | -0.64 | 0.29 | 26 | -0.47 to 0.45 |

<details>

<summary>

Code
</summary>

``` r
# numeric y throughout, so the null bands can sit under the boxes
pos_tab <- pos_tab %>% dplyr::mutate(y = as.integer(set))
lines_pt <- pos_tab %>% dplyr::filter(who != "tumour", !grepl("^Kelly", who)) %>%
  dplyr::group_by(set, y, who) %>% dplyr::summarise(pos = mean(pos), .groups = "drop")
ggplot(pos_tab %>% dplyr::filter(who == "tumour"), aes(pos, y)) +
  geom_rect(data = pos_tab %>% dplyr::distinct(y, null_lo, null_hi),
            aes(xmin = null_lo, xmax = null_hi, ymin = y - 0.4, ymax = y + 0.4),
            inherit.aes = FALSE, fill = "grey88") +
  geom_vline(xintercept = c(0, 1), colour = c("#4682C4", "#C03A3E"), linewidth = 0.6) +
  annotate("text", x = c(0, 1), y = length(tu_abs_sets) + 0.75, label = c("Kelly Nx", "Kelly Hx"),
           colour = c("#4682C4", "#C03A3E"), fontface = "bold", size = 3.6) +
  geom_boxplot(aes(group = y), orientation = "y", width = 0.5, outlier.size = 0.4, fill = "grey97",
               linewidth = 0.35) +
  geom_point(data = lines_pt, aes(pos, y, shape = who, colour = who), size = 2.6, stroke = 0.9) +
  scale_y_continuous(breaks = seq_along(levels(pos_tab$set)), labels = levels(pos_tab$set)) +
  scale_shape_manual(values = c(`SH-SY5Y Nx` = 1, `SH-SY5Y Hx` = 16, `SK-N-AS Nx` = 2, `SK-N-AS Hx` = 17), name = NULL) +
  scale_colour_manual(values = c(`SH-SY5Y Nx` = "#8DA3B5", `SH-SY5Y Hx` = "#8DA3B5",
                                 `SK-N-AS Nx` = "#3F5566", `SK-N-AS Hx` = "#3F5566"), name = NULL) +
  coord_cartesian(clip = "off", ylim = c(0.5, length(tu_abs_sets) + 0.5)) +
  labs(title = "Where do the tumours sit between normoxic and hypoxic Kelly?",
       subtitle = "Boxes: 478 tumours; grey band: random gene sets (platform and tissue alone); symbols: baseline lines",
       x = "position (0 = like normoxic Kelly, 1 = like hypoxic Kelly)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(colour = "grey30", margin = margin(b = 14)))
```

</details>

**Figure 7. Primary tumours between normoxic and hypoxic Kelly**

![](Manuscript_Figures_files/figure-gfm/fig7-1.png)<!-- -->

**Reading.** Two things are reliable, one is not:

- **No tumour reaches the hypoxic state of Kelly.** For every set the
  tumours stay well left of 1.
- **The repressed genes cannot answer the question.** They sit far
  towards “hypoxic” - but so do normoxic SK-N-AS and SH-SY5Y. These
  genes are the proliferation block, low wherever cells divide less than
  Kelly in culture; a tumour divides far less than a cell line.
- **The induced genes put the tumours *below* normoxic Kelly.** Taken at
  face value the tumours would be less hypoxic than a culture at 21%
  O2 - which is implausible, tissue is never that well oxygenated. More
  likely the induced genes are diluted by non-tumour cells in the
  tissue, or depend on a cell state that the culture has and the tumour
  lacks. With the generic Hallmark set the tumours stay inside the band
  of random gene sets, i.e. they cannot be told apart from normoxic
  Kelly at all.

So the honest answer: in absolute terms the tumours do **not** show a
strong hypoxia signature of the Kelly kind; whether they are “normoxic”
cannot be said, because the comparison with a cell line is dominated by
tissue and cell state. The relative picture (Figure 6) is the solid one.

# TOP candidates

The ten highest-scoring genes per HIF list (genes on two lists can
appear in both). The full scored table is exported as
`manuscript_gene_scores.xlsx`.

**TOP candidates per list**

| list | gene | HIF | interaction | log2FC | KO int. | baseMean | pubmed_total | HR | risk | score |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|:---|---:|
| HIF1A up | CA9 | HIF1A | shared | 10.9 | -6.8 | 2877 | 1333 | 1.49 | ns | 0.94 |
| HIF1A up | PFKFB3 | HIF1A | shared | 5.8 | -5.3 | 7128 | 390 | 1.47 | ns | 0.93 |
| HIF1A up | NOG | HIF1A+HIF2A | shared | 12.1 | -5.5 | 1660 | 114 | 1.08 | ns | 0.84 |
| HIF1A up | PGK1 | HIF1A | shared | 2.4 | -2.2 | 65124 | 461 | 4.39 | harmful | 0.83 |
| HIF1A up | BIRC3 | HIF1A+HIF2A | Kelly-specific | 5.2 | -3.0 | 465 | 510 | 0.75 | ns | 0.80 |
| HIF1A up | MCHR1 | HIF1A+HIF2A | shared | 6.1 | -2.0 | 1472 | 200 | 1.01 | ns | 0.79 |
| HIF1A up | PDK1 | HIF1A | shared | 2.4 | -1.7 | 12051 | 165 | 2.39 | harmful | 0.75 |
| HIF1A up | FAM162A | HIF1A | shared | 2.7 | -3.6 | 11823 | 53 | 1.70 | harmful | 0.75 |
| HIF1A up | TLX1 | HIF1A+HIF2A | shared | 11.7 | -3.6 | 208 | 126 | 1.07 | ns | 0.75 |
| HIF1A up | BCAM | HIF1A | shared | 8.3 | -3.1 | 423 | 98 | 0.37 | protective | 0.74 |
| HIF1A down | LAMA4 | HIF1A | shared | -3.1 | 1.1 | 368 | 141 | 0.55 | protective | 0.58 |
| HIF1A down | GSC | HIF1A | shared | -4.0 | 1.9 | 9 | 57 | 1.41 | ns | 0.46 |
| HIF1A down | PKNOX2 | HIF1A | shared | -1.1 | 1.5 | 31 | 39 | 0.81 | ns | 0.33 |
| HIF1A down | NIPAL4 | HIF1A | shared | -1.9 | 1.3 | 7 | 47 | NA | NA | 0.31 |
| HIF1A down | DAPK2 | HIF1A | shared | -1.1 | 1.0 | 24 | 72 | 0.62 | protective | 0.30 |
| HIF1A down | LINC02875 | HIF1A+HIF2A | Kelly-specific | -2.4 | 1.3 | 20 | 13 | NA | NA | 0.29 |
| HIF1A down | SYT16 | HIF1A | shared | -1.2 | 1.0 | 63 | 23 | 1.21 | ns | 0.26 |
| HIF1A down | CFAP221 | HIF1A | shared | -2.6 | 1.3 | 6 | 14 | 0.81 | ns | 0.25 |
| HIF1A down | LINC01121 | HIF1A | shared | -2.3 | 2.1 | 3 | 3 | 1.36 | ns | 0.22 |
| HIF1A down | C20orf144 | HIF1A | shared | -2.1 | 1.8 | 4 | 3 | 4.58 | harmful | 0.20 |
| HIF2A up | EPO | HIF2A | shared | 12.5 | -6.2 | 4152 | 1202 | 0.96 | ns | 0.96 |
| HIF2A up | AQP1 | HIF2A | shared | 7.7 | -2.8 | 12405 | 378 | 0.87 | ns | 0.92 |
| HIF2A up | BCHE | HIF2A | Kelly-specific | 4.4 | -4.5 | 2485 | 316 | 0.95 | ns | 0.87 |
| HIF2A up | NOD1 | HIF2A | Kelly-specific | 3.5 | -3.7 | 3248 | 515 | 0.88 | ns | 0.87 |
| HIF2A up | GPER1 | HIF2A | Kelly-specific | 5.6 | -2.7 | 2112 | 711 | 1.28 | ns | 0.87 |
| HIF2A up | FLT1 | HIF2A | Kelly-specific | 12.0 | -8.1 | 275 | 2122 | 0.94 | ns | 0.86 |
| HIF2A up | ARHGEF6 | HIF2A | shared | 7.2 | -7.1 | 4085 | 101 | 0.66 | protective | 0.85 |
| HIF2A up | PAX7 | HIF2A | shared | 5.7 | -4.3 | 1122 | 302 | 0.89 | ns | 0.85 |
| HIF2A up | SST | HIF2A | shared | 4.4 | -2.6 | 24463 | 138 | 0.94 | ns | 0.84 |
| HIF2A up | NOG | HIF1A+HIF2A | shared | 12.1 | -5.5 | 1660 | 114 | 1.08 | ns | 0.84 |
| HIF2A down | SLC6A2 | HIF2A | Kelly-specific | -2.6 | 2.3 | 4686 | 558 | 0.80 | ns | 0.82 |
| HIF2A down | ADAMTS9 | HIF2A | Kelly-specific | -3.6 | 2.5 | 1252 | 161 | 1.20 | ns | 0.76 |
| HIF2A down | MTHFD1 | HIF2A | shared | -2.0 | 1.4 | 8297 | 454 | 4.04 | harmful | 0.74 |
| HIF2A down | GRK5 | HIF2A | Kelly-specific | -2.2 | 2.0 | 2824 | 223 | NA | NA | 0.74 |
| HIF2A down | MYBBP1A | HIF2A | Kelly-specific | -1.8 | 1.6 | 6914 | 336 | 1.86 | harmful | 0.74 |
| HIF2A down | NME1 | HIF2A | Kelly-specific | -1.6 | 1.3 | 21690 | 1149 | 4.50 | harmful | 0.73 |
| HIF2A down | HGF | HIF2A | Kelly-specific | -1.9 | 1.5 | 2451 | 1743 | 1.08 | ns | 0.73 |
| HIF2A down | HTR3A | HIF2A | shared | -3.5 | 2.0 | 600 | 190 | 0.73 | ns | 0.72 |
| HIF2A down | TBX2 | HIF2A | Kelly-specific | -2.9 | 1.5 | 13298 | 90 | 1.60 | harmful | 0.72 |
| HIF2A down | ARHGEF28 | HIF2A | Kelly-specific | -5.0 | 2.9 | 1277 | 50 | 1.13 | ns | 0.71 |

# Appendix: Figure 1 variants

Earlier versions of Figure 1, kept for comparison: rows grouped by fixed
log2FC cutoffs (“responding lines”) instead of the interaction term, and
by HIF list.

## Responding lines (cutoff groups)

Kelly is MYCN-amplified, SK-N-AS and SH-SY5Y are not. A line *responds*
when the gene is a hypoxia DEG there (padj \< 0.05, \|log2FC\| \> 1,
either direction); it is *flat* when \|log2FC\| \<= 0.5. “Only” groups
require the other lines to be flat, not merely to miss the DEG cutoff:

| Group | Kelly | SK-N-AS / SH-SY5Y |
|----|----|----|
| all 3 lines | DEG | both DEG |
| Kelly + 1 line | DEG | one DEG |
| Kelly only | DEG | both flat |
| Kelly, SK/SH unclear | DEG | neither DEG nor both flat (0.5 \< \|log2FC\| \<= 1, or not testable) |
| other | below the DEG cutoff in the master table |  |

`other` are the few list genes that miss the DEG cutoff in the master
table’s Kelly contrast (borderline, log2FC from a slightly different
model). Genes without a log2FC in a line count as neither DEG nor flat -
not measured is not the same as not responding. The mirror group,
**SK/SH only** (DEG in SK-N-AS or SH-SY5Y, flat in Kelly), cannot occur
among the list genes, which are Kelly DEGs by definition; it is built
from all genes for the variant heatmap.

<details>

<summary>

Code
</summary>

``` r
flat <- function(l2fc) !is.na(l2fc) & abs(l2fc) <= 0.5
pat_levels <- c("all 3 lines", "Kelly + 1 line", "Kelly only", "Kelly, SK/SH unclear", "other")

genes <- genes %>%
  dplyr::mutate(
    K  = deg(Kelly.Hx.vs.Nx.log2FoldChange, Kelly.Hx.vs.Nx.padj),
    A  = deg(log2FC_SKNAS, padj_SKNAS),
    H  = deg(log2FC_SHSY5Y, padj_SHSY5Y),
    pattern = factor(dplyr::case_when(K & A & H   ~ "all 3 lines",
                                      K & (A | H) ~ "Kelly + 1 line",
                                      K & flat(log2FC_SKNAS) & flat(log2FC_SHSY5Y) ~ "Kelly only",
                                      K           ~ "Kelly, SK/SH unclear",
                                      TRUE        ~ "other"),
                     levels = pat_levels)) %>%
  dplyr::select(-K, -A, -H)

tab(as.data.frame.matrix(table(genes$grp6, genes$pattern)) %>% tibble::rownames_to_column("group"),
    "Genes per group and responding lines")
```

</details>

**Genes per group and responding lines**

| group | all 3 lines | Kelly + 1 line | Kelly only | Kelly, SK/SH unclear | other |
|:---|---:|---:|---:|---:|---:|
| HIF1A up | 41 | 51 | 5 | 21 | 1 |
| HIF1A+HIF2A up | 0 | 9 | 1 | 13 | 0 |
| HIF2A up | 36 | 120 | 97 | 238 | 2 |
| HIF1A down | 1 | 1 | 1 | 8 | 0 |
| HIF1A+HIF2A down | 0 | 0 | 0 | 1 | 0 |
| HIF2A down | 3 | 25 | 26 | 69 | 2 |

**SK/SH only.** From all genes of the master table: hypoxia DEG in
SK-N-AS or SH-SY5Y (the overlap of the two is small, so one line is
enough) and flat in Kelly WT (\|log2FC\| \<= 0.5). Direction and
expression are taken from the line with the stronger response. These
genes are on none of the HIF lists.

<details>

<summary>

Code
</summary>

``` r
sk_all <- master %>% dplyr::distinct(Ensembl, .keep_all = TRUE) %>%
  dplyr::mutate(A = deg(log2FC_SKNAS, padj_SKNAS), H = deg(log2FC_SHSY5Y, padj_SHSY5Y)) %>%
  dplyr::filter((A | H) & flat(Kelly.Hx.vs.Nx.log2FoldChange)) %>%
  dplyr::mutate(use_A = A & (!H | abs(log2FC_SKNAS) >= abs(log2FC_SHSY5Y)),
                sk_log2FC   = ifelse(use_A, log2FC_SKNAS, log2FC_SHSY5Y),
                sk_baseMean = ifelse(use_A, baseMean_SKNAS, baseMean_SHSY5Y),
                line = dplyr::case_when(A & H ~ "both", A ~ "SK-N-AS", TRUE ~ "SH-SY5Y"),
                dir  = factor(ifelse(sk_log2FC > 0, "up", "down"), levels = c("up", "down")),
                pattern = factor("SK/SH only"),
                label = ifelse(is.na(symbol) | grepl("^ENSG", symbol), NA, symbol))

tab(sk_all %>% dplyr::count(line, dir) %>%
      tidyr::pivot_wider(names_from = dir, values_from = n, values_fill = 0),
    paste0("SK/SH only: ", nrow(sk_all), " genes, by responding line and direction"))
```

</details>

**SK/SH only: 459 genes, by responding line and direction**

| line    |  up | down |
|:--------|----:|-----:|
| SH-SY5Y |  40 |   73 |
| SK-N-AS | 244 |   82 |
| both    |  16 |    4 |

**List genes: cutoff groups (rows) vs interaction groups (columns)**

| cutoff group         | shared | Kelly-specific | not testable | other |
|:---------------------|-------:|---------------:|-------------:|------:|
| all 3 lines          |     81 |              0 |            0 |     0 |
| Kelly + 1 line       |    206 |              0 |            0 |     0 |
| Kelly only           |     20 |            110 |            0 |     0 |
| Kelly, SK/SH unclear |    160 |            184 |            6 |     0 |
| other                |      0 |              0 |            0 |     5 |

## Figure 4: the remaining clusters

The clusters not in Figure 4 (CUT&RUN lists: 3 and 7; full lists: 4, 5
and 7). Same layout.

<details>

<summary>

Code
</summary>

``` r
# empty for the CUT&RUN lists until the clusters are chosen
if (length(f4_app)) show_a4(fig4_plot(names(f4_app), "4") +
          f4_title(paste("Clusters", paste(names(f4_app), collapse = ", "), "- not in Figure 4")),
        "fig4_rest")
```

</details>

**Figure 4, appendix: clusters without a clear program**

![](Manuscript_Figures_files/figure-gfm/fig4_rest-1.png)<!-- -->

## Variant: rows grouped by responding lines

The heatmap of Figure 1 with rows grouped by the cutoff groups, top to
bottom: Kelly only, Kelly + 1 line, all 3 lines, SK/SH only.
`Kelly, SK/SH unclear` and `other` are left out. Gene set: the list
genes of the three clear groups, at most 1000, by candidate score per
HIF and direction in proportion to group size; below them the top 50
**SK/SH only** genes by the line score. Named and example genes as in
Figure 1, with *typical* =

| Group | Typical = |
|----|----|
| all 3 lines | weakest of the three responses is still large (same direction as Kelly) |
| Kelly + 1 line | Kelly and the responding line strong, the third line flat |
| Kelly only | Kelly strong, both baseline lines flat |
| SK/SH only | the stronger baseline line strong, Kelly flat |

<details>

<summary>

Code
</summary>

``` r
hm_levels <- c("Kelly only", "Kelly + 1 line", "all 3 lines", "SK/SH only")
pat_greys <- c(`Kelly only` = "#636363", `Kelly + 1 line` = "#969696",
               `all 3 lines` = "#BDBDBD", `SK/SH only` = "#D9D9D9")
grp6_cols <- c(`HIF1A up` = "#F8766D", `HIF1A+HIF2A up` = "#8E7CC3", `HIF2A up` = "#00BFC4",
               `HIF1A down` = "#FCC5C0", `HIF1A+HIF2A down` = "#D2C9E6", `HIF2A down` = "#A6E6E8")

g_hm <- genes %>% dplyr::filter(Ensembl %in% rownames(hm$mat), pattern %in% hm_levels)

# At most 1000 list genes: the best-scoring share of every group.
n_top <- min(1000, nrow(g_hm))
hm_list <- g_hm %>%
  dplyr::group_by(grp6) %>%
  dplyr::filter(rank(-score, ties.method = "first") <= round(dplyr::n() * n_top / nrow(g_hm))) %>%
  dplyr::ungroup()

# SK/SH only: top 50 by their own score (response and expression in the
# responding line, popularity; NA renormalised as above).
sk_hm <- sk_all %>% dplyr::filter(Ensembl %in% rownames(hm$mat))
sk_hm$score <- line_score(sk_hm)
sk_top <- sk_hm %>% dplyr::slice_max(score, n = 50, with_ties = FALSE)

# Heatmap gene set: list genes plus SK/SH only (no HIF, no grp6).
hm_set <- dplyr::bind_rows(
  hm_list %>% dplyr::mutate(pattern = as.character(pattern), hif_lab = as.character(hif),
                            grp6 = as.character(grp6)),
  sk_top %>% dplyr::transmute(Ensembl, label, dir, score, pattern = "SK/SH only",
                              hif_lab = "no HIF list", grp6 = "SK/SH only")) %>%
  dplyr::mutate(pattern = factor(pattern, levels = hm_levels))

hm_set$typical <- typicality(hm_set$Ensembl, hm_set$pattern)
top50    <- pick_typical(hm_set, 50)
examples <- pick_examples(top50, hm_set)
split_pat  <- setNames(as.character(hm_set$pattern), hm_set$Ensembl)
split_grp6 <- setNames(as.character(hm_set$grp6), hm_set$Ensembl)
cnt <- load_counts(examples$Ensembl)

tab(hm_set %>% dplyr::count(pattern, dir) %>%
      tidyr::pivot_wider(names_from = dir, values_from = n, values_fill = 0) %>%
      dplyr::left_join(top50 %>% dplyr::count(pattern, name = "named"), by = "pattern"),
    paste0("Heatmap genes (", nrow(hm_set), ") by responding lines and direction, and how many are named"))
```

</details>

**Heatmap genes (467) by responding lines and direction, and how many
are named**

| pattern        |  up | down | named |
|:---------------|----:|-----:|------:|
| Kelly only     | 103 |   27 |    14 |
| Kelly + 1 line | 180 |   26 |    17 |
| all 3 lines    |  77 |    4 |    11 |
| SK/SH only     |  40 |   10 |     8 |

<details>

<summary>

Code
</summary>

``` r
hx_heatmap(hm_set$Ensembl, split_pat, hm_levels, pat_greys, top50, examples = examples, set = hm_set,
           title = hm_title, subtitle = paste0(nrow(hm_list), " HIF-regulated genes + ", nrow(sk_top), " SK/SH only (log2 Hx vs Nx; grouped by responding lines)"))
```

</details>

**Figure 1, variant: grouped by responding lines**

![](Manuscript_Figures_files/figure-gfm/fig1-1.png)<!-- -->

**Heatmap genes per responding-lines group: composition and median
absolute response per line**

| pattern | genes | % up | % HIF1A | % HIF2A | Kelly \|log2\| | SK-N-AS \|log2\| | SH-SY5Y \|log2\| |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Kelly only | 130 | 79 | 5 | 95 | 1.50 | 0.22 | 0.20 |
| Kelly + 1 line | 206 | 87 | 25 | 70 | 1.56 | 0.82 | 0.98 |
| all 3 lines | 81 | 95 | 52 | 48 | 2.40 | 1.54 | 1.66 |
| SK/SH only | 50 | 80 | 0 | 0 | 0.09 | 1.67 | 0.47 |

## Variant: rows grouped by HIF list

Same genes, same names, but the rows grouped by HIF and direction
instead of responding lines (the analogue of 5b in the Dive, right).
This puts the HIF1A / HIF2A contrast first and leaves the MYCN context
to be read from the SK-N-AS and SH-SY5Y columns.

<details>

<summary>

Code
</summary>

``` r
hx_pair(
  hx_heatmap(hm_set$Ensembl, split_pat, hm_levels, pat_greys, top50, set = hm_set,
             title = "Grouped by responding lines"),
  hx_heatmap(hm_set$Ensembl, split_grp6, c(grp6_levels, "SK/SH only"),
             c(grp6_cols, `SK/SH only` = "#D9D9D9"), top50, set = hm_set,
             title = "Grouped by HIF list"))
```

</details>

**Figure 1, variant: responding lines (left) vs HIF list (right)**

![](Manuscript_Figures_files/figure-gfm/fig1_variant-1.png)<!-- -->

# Export

<details>

<summary>

Code
</summary>

``` r
openxlsx::write.xlsx(
  genes %>%
    dplyr::left_join(lists %>% dplyr::group_by(Ensembl) %>%
                       dplyr::summarise(lists = paste(list, collapse = ", ")), by = "Ensembl") %>%
    dplyr::mutate(in_heatmap_fig1 = Ensembl %in% int_set$Ensembl,
                  named_fig1      = Ensembl %in% int_marks$Ensembl,
                  in_heatmap_variant = Ensembl %in% hm_set$Ensembl,
                  named_variant      = Ensembl %in% top50$Ensembl,
                  umap_cluster = ud$cluster[match(Ensembl, ud$Ensembl)]) %>%
    dplyr::arrange(dplyr::desc(score)),
  here::here("6_XM_data_merge", "manuscript_gene_scores.xlsx"), overwrite = TRUE)
```

</details>
