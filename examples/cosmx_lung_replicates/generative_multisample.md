Replicate Sections Under the Generative Model
================

Three serial sections of one lung tumor, corrected for admixture one at
a time, come out different for reasons that have nothing to do with the
tissue: each fit decides on its own which source–target pairs to
correct, which cell type each gene belongs to (and so where it may never
be removed), and which genes to retain as induced expression, and any of
these decisions can fall differently in two sections of the same block.
Each fit also describes a cell type’s own expression with programs of
its own, and these decide how much of a gene the type does not own is
taken as the cell’s own expression rather than admixture. This notebook
corrects the three sections as replicates: every section is fitted on
its own first, the decisions of those fits are pooled, every section is
fitted again with the pooled decisions, and once more with one set of
expression programs per cell type shared by the three sections, while
the amounts removed stay each section’s own. The notebook checks the
correction against the audit, with the admixture estimates before and
after it in every section, measures how well the sections agree on each
cell type’s expression before and after, and saves the corrected counts
with the model’s per-cell results as one SingleCellExperiment.

The method is described in
[docs/multisample.md](../../docs/multisample.md) (the section on the
generative model across samples) and the model in
[docs/generative.md](../../docs/generative.md).

## Inputs

The sections are the published CosMx lung cancer dataset (He et al.,
2022): the combined flat-file archive at
`https://nanostring-public-share.s3.us-west-2.amazonaws.com/SMI-Compressed/All+SMI+Flat+data.tar.gz`
(11 GB, eight sections of five patients) and the cell types of the
dataset’s Giotto object (`SMI_Giotto_Object.RData`, from the Lung5
example of this repository). `extract_giotto_metadata.R` writes the
object’s cell metadata to a CSV, and `prepare_cosmx_sections.py` writes
each section as a bundle cellAdmix reads. The cells’ centroids and areas
come from the section’s metadata file, in the molecules’ frame; the
negative-probe molecules are kept as control features, outside the gene
matrix (`controls()` on a dataset counts them per cell); and the
published cell types are mapped to one scheme across the cohort (the
patient-specific tumor labels become “malignant”, the T cell subtypes
are merged by lineage, the two dendritic cell labels are merged):

``` bash
tar -xzf All+SMI+Flat+data.tar.gz --wildcards '*_tx_file.csv' '*_metadata_file.csv'
Rscript extract_giotto_metadata.R SMI_Giotto_Object.RData giotto_cell_metadata.csv.gz
python prepare_cosmx_sections.py . giotto_cell_metadata.csv.gz data Lung5_Rep1 Lung5_Rep2 Lung5_Rep3
```

The three sections of patient Lung5 are serial sections of one block,
98,000 to 100,000 cells and 26 to 33 million molecules each on the
960-gene panel.

``` r
sections <- c("Lung5_Rep1", "Lung5_Rep2", "Lung5_Rep3")
load_section <- function(name) {
  ann <- read.csv(file.path("data", name, "cell_annotation.csv.gz"), stringsAsFactors = FALSE)
  cellAdmix(file.path("data", name), output_dir = file.path("out_r", name),
    annotation = setNames(ann$annotation, ann$cell_id), num_threads = 8)
}
collection <- cellAdmixCollection(setNames(lapply(sections, load_section), sections))
show(collection$samples())
```

| sample      | annotated\_cells | cell\_types | output\_dir                                                                                    |
| :---------- | ---------------: | ----------: | :--------------------------------------------------------------------------------------------- |
| Lung5\_Rep1 |            98002 |          15 | /home/pkharchenko/cellAdmix/cellAdmix-core/examples/cosmx\_lung\_replicates/out\_r/Lung5\_Rep1 |
| Lung5\_Rep2 |           100335 |          15 | /home/pkharchenko/cellAdmix/cellAdmix-core/examples/cosmx\_lung\_replicates/out\_r/Lung5\_Rep2 |
| Lung5\_Rep3 |            97809 |          15 | /home/pkharchenko/cellAdmix/cellAdmix-core/examples/cosmx\_lung\_replicates/out\_r/Lung5\_Rep3 |

## Per-section fits and audits

The recommended configuration starts the generative model’s expression
programs from each section’s own factorization, so the first step is the
ordinary fit, once per section (cached under each section’s output
directory), followed by the admixture audit, which finds the
source–target pairs. The collection gathers the audits.

``` r
collection$fit()
audits <- collection$audit_admixture()
show(head(audits$pairs(detected_only = TRUE), 8))
```

| source       | target      | admixed\_molecules |  rate | detected | n\_samples | n\_samples\_detected | n\_samples\_reliable |
| :----------- | :---------- | -----------------: | ----: | :------- | ---------: | -------------------: | -------------------: |
| monocyte     | DC          |            1088197 | 0.180 | TRUE     |          3 |                    3 |                    3 |
| CD4+ T cells | B cells     |             832042 | 0.159 | TRUE     |          3 |                    3 |                    3 |
| fibroblast   | plasmablast |             760816 | 0.117 | TRUE     |          3 |                    3 |                    3 |
| fibroblast   | DC          |             668392 | 0.111 | TRUE     |          3 |                    3 |                    3 |
| DC           | fibroblast  |             626387 | 0.057 | TRUE     |          3 |                    3 |                    3 |
| DC           | endothelial |             545978 | 0.079 | TRUE     |          3 |                    3 |                    3 |
| CD4+ T cells | plasmablast |             496923 | 0.077 | TRUE     |          3 |                    3 |                    3 |
| CD4+ T cells | fibroblast  |             477680 | 0.043 | TRUE     |          3 |                    3 |                    3 |

## The annotation across the sections

Before anything is fitted together, the annotation tree drawn over all
three sections shows whether each cell type sits with its own
counterparts in the other sections. A type nearer to another type in its
own section than to its counterpart elsewhere would be a label mismatch
between sections, or a difference too large for the sections to share
decisions, and would have to be settled first. (The strips give the type
and the section of every label; branches under the dashed line are sets
the model cannot tell apart.)

``` r
audits$plot_annotation_tree()
```

<img src="generative_multisample_files/figure-gfm/tree-1.png" alt="" width="768" style="display: block; margin: auto;" />

## The generative model on every section alike

`fit_generative()` on the collection’s audit fits each section on its
own, pools the decisions of those fits (the pairs with their gene sets,
the gene ownership, the genes the screens selected), and fits each
section again with the pooled decisions. A pair that no section detects
on its own is tested once on the three sections’ summed evidence, and
fitted in every section when it passes. A gene the sections’ own fits
assign to different owners is contested and protected in both. The
sections are then fitted once more with one set of expression programs
per cell type, the union of the programs their fits ended with, held
fixed; each cell still weights the programs its own way. A cell type’s
own expression is so described alike in every section, and a gene the
type does not own is divided alike between the cell’s own expression and
admixture. The amounts, the source profiles, the dose priors and every
cell’s admixed fraction, stay each section’s own. The fit warns about
this annotation’s close-type sets (the T cell labels, NK cells, DC and
monocytes), labels whose expression profiles lie within the distance the
model cannot tell apart; the material of one in the other is treated as
admixture, and the tree above shows the sets.

``` r
model <- audits$fit_generative(num_threads = 8)
show(summary(model$decisions))
```

| decision        |   n | from\_one\_sample |
| :-------------- | --: | ----------------: |
| pairs           | 181 |                 9 |
| owned genes     | 960 |                 0 |
| contested genes | 269 |                 0 |
| induced grants  |  93 |                35 |

``` r
support <- model$decision_support()
show(as.data.frame.matrix(table(support$decision, support$n_samples)))
```

|  1 |  2 |   3 |
| -: | -: | --: |
| 35 | 26 |  32 |
|  9 | 13 | 159 |

``` r
show(head(celladmix_contested_genes(model$decisions), 10))
```

| gene   | owner        | co\_owner   |
| :----- | :----------- | :---------- |
| CLEC2D | CD4+ T cells | Treg        |
| HLA-B  | Treg         | macrophage  |
| VSIR   | monocyte     | neutrophil  |
| HLA-A  | Treg         | macrophage  |
| SOX4   | epithelial   | endothelial |
| CXCL12 | fibroblast   | macrophage  |
| NPPC   | neutrophil   | macrophage  |
| TGFB2  | neutrophil   | epithelial  |
| APOD   | fibroblast   | Treg        |
| BTG1   | CD8+ T cells | Treg        |

The pairs added by the pooled test, which no section detects on its own:

``` r
own <- do.call(rbind, lapply(audits$audits, function(a) {
  p <- a$pairs()
  p[p$detected, c("source", "target")]
}))
fitted <- model$decisions$pairs[, c("source", "target")]
show(fitted[!paste(fitted$source, fitted$target) %in% paste(own$source, own$target), ])
```

| source       | target       |
| :----------- | :----------- |
| B cells      | malignant    |
| CD4+ T cells | malignant    |
| CD8+ T cells | epithelial   |
| CD8+ T cells | malignant    |
| CD8+ T cells | mast         |
| malignant    | B cells      |
| malignant    | CD8+ T cells |
| mast         | CD8+ T cells |
| neutrophil   | CD8+ T cells |
| NK           | epithelial   |
| NK           | mast         |
| NK           | monocyte     |
| Treg         | fibroblast   |

Thirteen pairs pass the pooled test, among them malignant cells into B
cells and into CD4+ and CD8+ T cells. All are small: no section
estimates any of them above 1.7% of the target type’s molecules.

## Correction and verification

`correct()` gives the per-section corrections; the corrected counts of a
section keep its own cell ids, and the combined counts carry
`<section>_<cell_id>`. Treg, with 56 to 277 cells per section, is too
small a population for the audit to establish admixture into it, so its
cells are left as they are.

``` r
correction <- model$correct()
removed <- correction$summary()
show(reshape(removed[, c("sample", "label", "removed_fraction")], idvar = "label",
  timevar = "sample", direction = "wide"))
```

| label        | removed\_fraction.Lung5\_Rep1 | removed\_fraction.Lung5\_Rep2 | removed\_fraction.Lung5\_Rep3 |
| :----------- | ----------------------------: | ----------------------------: | ----------------------------: |
| B cells      |                         0.275 |                         0.279 |                         0.256 |
| CD4+ T cells |                         0.274 |                         0.281 |                         0.284 |
| CD8+ T cells |                         0.363 |                         0.385 |                         0.365 |
| DC           |                         0.400 |                         0.397 |                         0.379 |
| endothelial  |                         0.179 |                         0.204 |                         0.185 |
| epithelial   |                         0.174 |                         0.191 |                         0.194 |
| fibroblast   |                         0.174 |                         0.194 |                         0.174 |
| macrophage   |                         0.143 |                         0.152 |                         0.113 |
| malignant    |                         0.036 |                         0.042 |                         0.037 |
| mast         |                         0.359 |                         0.365 |                         0.340 |
| monocyte     |                         0.320 |                         0.350 |                         0.299 |
| neutrophil   |                         0.199 |                         0.194 |                         0.207 |
| NK           |                         0.361 |                         0.391 |                         0.347 |
| plasmablast  |                         0.235 |                         0.240 |                         0.231 |
| Treg         |                         0.000 |                         0.000 |                         0.000 |

The per-section audit verifies each correction against the withheld
markers: the share of the admixture-linked excess removed per section,
and whether any type lost its own markers. The warnings name the pairs
whose admixture the correction left largely in place: pairs between
close types (NK cells into DC, endothelial cells and macrophages,
monocytes into endothelial cells), whose markers are contested between
the two types and so protected in both, and pairs into macrophages and
neutrophils from B cells, mast cells and DC, among them DC into
macrophages, which the map below marks as unreliable.

``` r
report <- audits$evaluate(correction)
show(report$summary()[, c("sample", "leakage_removed_overall", "own_marker_false_removal")], digits = 4)
```

| sample      | leakage\_removed\_overall | own\_marker\_false\_removal |
| :---------- | ------------------------: | --------------------------: |
| Lung5\_Rep1 |                    0.8667 |                           0 |
| Lung5\_Rep2 |                    0.8892 |                           0 |
| Lung5\_Rep3 |                    0.8975 |                           0 |

The audit’s estimate of admixture between every source and target type,
before the correction and what remains after it, one row per section on
one color scale. The correction should empty the matrices alike in every
section; what remains sits on the close-type pairs named above. A pair
drawn as an outline has an estimate the audit marks as unreliable: fewer
than three of its markers are three times higher in the source than in
the target, so the excess may be the target’s own expression of genes
both types carry (dendritic cells into macrophages, whose markers are
CD74 and HLA-DR). A value in parentheses belongs to a pair the section
did not detect itself, corrected because the other sections detect it or
the pooled test does. A blank cell is a pair the correction does not fit
in that section: the audit estimated it there without detecting it in
any section, or could not estimate it (`skipped_pairs()` gives the
reason, in these sections a target type with too few cells, Treg).

``` r
report$plot_map()
```

<img src="generative_multisample_files/figure-gfm/admixture-maps-1.png" alt="" width="1056" style="display: block; margin: auto;" />

``` r
report$plot_remaining()
```

<img src="generative_multisample_files/figure-gfm/remaining-1.png" alt="" width="864" style="display: block; margin: auto;" />

## Replicate agreement

The point of treating the sections alike is that each cell type stays
comparable between them after the correction. Per cell type, the
correlation of one section’s pooled expression (log of one plus the
counts per gene) with the pooled expression of the other two sections,
averaged over the sections, before and after the correction. Admixture
from a section’s own neighborhoods lowers this correlation; a correction
that treats the sections alike should not lower it.

``` r
sce <- correction$to_sce()
cd <- SummarizedExperiment::colData(sce)
pseudobulk <- function(m, labels) {
  keep <- !is.na(labels)
  groups <- Matrix::fac2sparse(factor(labels[keep]))
  as.matrix(m[, keep, drop = FALSE] %*% Matrix::t(groups))
}
replicate_agreement <- function(assay_name) {
  m <- SummarizedExperiment::assay(sce, assay_name)
  pb <- lapply(sections, function(s) pseudobulk(m[, cd$sample == s], cd$cell_type[cd$sample == s]))
  names(pb) <- sections
  types <- Reduce(intersect, lapply(pb, colnames))
  sapply(types, function(t) mean(sapply(sections, function(s) {
    others <- Reduce(`+`, lapply(pb[setdiff(sections, s)], function(x) x[, t]))
    cor(log1p(pb[[s]][, t]), log1p(others))
  })))
}
agreement <- data.frame(uncorrected = replicate_agreement("counts"), corrected = replicate_agreement("corrected"))
agreement$cell_type <- rownames(agreement)
rownames(agreement) <- NULL
show(agreement[, c("cell_type", "uncorrected", "corrected")], digits = 4)
```

| cell\_type   | uncorrected | corrected |
| :----------- | ----------: | --------: |
| B cells      |      0.9904 |    0.9936 |
| CD4+ T cells |      0.9902 |    0.9924 |
| CD8+ T cells |      0.9862 |    0.9887 |
| DC           |      0.9925 |    0.9927 |
| endothelial  |      0.9931 |    0.9953 |
| epithelial   |      0.9927 |    0.9942 |
| fibroblast   |      0.9940 |    0.9963 |
| macrophage   |      0.9902 |    0.9933 |
| malignant    |      0.9946 |    0.9965 |
| mast         |      0.9874 |    0.9876 |
| monocyte     |      0.9881 |    0.9898 |
| neutrophil   |      0.9886 |    0.9899 |
| NK           |      0.9831 |    0.9863 |
| plasmablast  |      0.9903 |    0.9934 |
| Treg         |      0.8664 |    0.8664 |

``` r
ggplot(agreement, aes(uncorrected, corrected, label = cell_type)) +
  geom_abline(slope = 1, intercept = 0, color = "grey70") +
  geom_point(color = "steelblue4", size = 2.4) +
  ggrepel::geom_text_repel(size = 2.8, max.overlaps = Inf, seed = 1) +
  labs(x = "correlation between sections, original counts", y = "correlation between sections, corrected counts") +
  theme_minimal(base_size = 11)
```

<img src="generative_multisample_files/figure-gfm/agreement-1.png" alt="" width="624" style="display: block; margin: auto;" />

How far the three corrections still differ: per cell type and pair of
sections, the correlation of the removed share across genes, the genes
removed in one section only, and the distance between the sections’
profiles of the type before and after the correction. The correction of
replicates should not drive that distance up.

``` r
div <- model$divergence()
show(aggregate(cbind(correlation, genes_removed_in_one_only, tv_before, tv_after) ~ cell_type, div, mean))
```

| cell\_type   | correlation | genes\_removed\_in\_one\_only | tv\_before | tv\_after |
| :----------- | ----------: | ----------------------------: | ---------: | --------: |
| B cells      |       0.985 |                             0 |      0.070 |     0.069 |
| CD4+ T cells |       0.985 |                             0 |      0.066 |     0.067 |
| CD8+ T cells |       0.983 |                             0 |      0.067 |     0.063 |
| DC           |       0.969 |                             0 |      0.060 |     0.053 |
| endothelial  |       0.989 |                             0 |      0.064 |     0.060 |
| epithelial   |       0.970 |                             0 |      0.059 |     0.057 |
| fibroblast   |       0.990 |                             0 |      0.057 |     0.052 |
| macrophage   |       0.987 |                             0 |      0.069 |     0.066 |
| malignant    |       0.998 |                             0 |      0.065 |     0.063 |
| mast         |       0.974 |                             0 |      0.068 |     0.065 |
| monocyte     |       0.981 |                             0 |      0.068 |     0.062 |
| neutrophil   |       0.986 |                             0 |      0.066 |     0.068 |
| NK           |       0.990 |                             0 |      0.075 |     0.070 |
| plasmablast  |       0.978 |                             0 |      0.057 |     0.053 |

## Expression profiles

The corrected expression profile of a cell type is its pooled corrected
counts per gene, as counts per million; the genes whose share in the
malignant cells the correction changed most, in all three sections:

``` r
type_profiles <- function(m, labels) {
  pb <- pseudobulk(m, labels)
  sweep(pb, 2, pmax(colSums(pb), 1), "/") * 1e6
}
profiles <- list()
for (name in sections) {
  cols <- cd$sample == name
  profiles[[paste(name, "before")]] <- type_profiles(SummarizedExperiment::assay(sce, "counts")[, cols], cd$cell_type[cols])
  profiles[[paste(name, "after")]] <- type_profiles(SummarizedExperiment::assay(sce, "corrected")[, cols], cd$cell_type[cols])
}
change <- sapply(sections, function(name) profiles[[paste(name, "after")]][, "malignant"] - profiles[[paste(name, "before")]][, "malignant"])
top <- names(sort(rowMeans(abs(change)), decreasing = TRUE))[1:12]
tab <- do.call(cbind, lapply(sections, function(name) {
  data.frame(before = round(profiles[[paste(name, "before")]][top, "malignant"]),
    after = round(profiles[[paste(name, "after")]][top, "malignant"]))
}))
colnames(tab) <- paste(rep(sections, each = 2), c("before", "after"))
show(cbind(gene = top, tab))
```

| gene     | Lung5\_Rep1 before | Lung5\_Rep1 after | Lung5\_Rep2 before | Lung5\_Rep2 after | Lung5\_Rep3 before | Lung5\_Rep3 after |
| :------- | -----------------: | ----------------: | -----------------: | ----------------: | -----------------: | ----------------: |
| S100A6   |              34412 |             35684 |              31679 |             33073 |              34708 |             36060 |
| CD74     |               1139 |                 2 |               1253 |                 2 |               1287 |                 2 |
| IGKC     |                920 |                 3 |               1213 |                 3 |               1323 |                 3 |
| OLFM4    |              27459 |             28474 |              24655 |             25740 |              33268 |             34564 |
| COL1A1   |               1186 |                 2 |               1097 |                 2 |               1017 |                 2 |
| KRT19    |              31025 |             32172 |              24553 |             25634 |              25853 |             26861 |
| IGHG1    |                893 |                 3 |               1129 |                 3 |               1065 |                 3 |
| HLA-DRB1 |                879 |                 2 |                870 |                 2 |                935 |                 2 |
| IGHA1    |                678 |                 3 |                929 |                 3 |                963 |                 3 |
| IGHG2    |                713 |                 3 |                945 |                 3 |                842 |                 3 |
| CXCL8    |                658 |                 2 |                656 |                 2 |                693 |                 2 |
| TYK2     |              20516 |             20985 |              25833 |             26616 |              21919 |             22409 |

## Cell states before and after

A UMAP of 5,000 cells per section, from the original counts and from the
corrected counts, colored by the annotated type. Admixture blurs the
boundaries between types, since a contaminated cell carries part of its
neighbor’s profile; the correction should sharpen them in every section
alike. The table gives the share of each cell’s nearest neighbors in the
embedding that carry its own type.

``` r
states <- list()
for (name in sections) {
  states[[paste(name, "before")]] <- collection$datasets[[name]]$cell_state_umap(cells_max = 5000, num_threads = 8)
  states[[paste(name, "after")]] <- correction$corrections[[name]]$cell_state_umap(cells_max = 5000, num_threads = 8)
}
types <- sort(unique(unlist(lapply(states, function(s) as.character(s$cell_type)))))
palette <- setNames(grDevices::hcl.colors(length(types), "Dark 3"), types)
df <- do.call(rbind, lapply(names(states), function(k) {
  s <- states[[k]]
  data.frame(panel = k, umap_1 = s$umap_1, umap_2 = s$umap_2, cell_type = as.character(s$cell_type))
}))
df$panel <- factor(df$panel, levels = c(paste(sections, "before"), paste(sections, "after")))
ggplot(df, aes(umap_1, umap_2, color = cell_type)) +
  geom_point(size = 0.3, alpha = 0.7) +
  facet_wrap(~ panel, nrow = 2, scales = "free") +
  scale_color_manual(values = palette, name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_classic(base_size = 10) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
```

<img src="generative_multisample_files/figure-gfm/umap-1.png" alt="" width="1248" style="display: block; margin: auto;" />

``` r
knn_purity <- function(s, k = 15) {
  # the share of each cell's k nearest neighbors in the embedding with the cell's own type
  xy <- cbind(s$umap_1, s$umap_2); lab <- as.character(s$cell_type)
  keep <- !is.na(lab); xy <- xy[keep, ]; lab <- lab[keep]
  d <- as.matrix(dist(xy)); diag(d) <- Inf
  same <- vapply(seq_len(nrow(d)), function(i) mean(lab[order(d[i, ])[seq_len(k)]] == lab[[i]]), numeric(1))
  mean(same)
}
show(data.frame(section = sections,
  before = sapply(sections, function(n) knn_purity(states[[paste(n, "before")]])),
  after = sapply(sections, function(n) knn_purity(states[[paste(n, "after")]]))))
```

| section     | before | after |
| :---------- | -----: | ----: |
| Lung5\_Rep1 |  0.707 | 0.814 |
| Lung5\_Rep2 |  0.690 | 0.817 |
| Lung5\_Rep3 |  0.672 | 0.808 |

## Saving the corrected data

The correction of all three sections is one `SingleCellExperiment`
(`correction$to_sce()`, built above): the corrected counts as the assay
`corrected` and the original counts as `counts`; per cell the section,
the type, the molecules before and after and the fraction removed, the
main contaminating source and the ambient fraction; the coordinates and
each cell’s contamination fraction from every source and its neighbors
of every type as reduced dimensions; per gene the share removed and the
owning type; and the model’s pairs and induced genes in
`metadata(sce)$celladmix`. The layout is the one the Python package
writes to AnnData (see [docs/outputs.md](../../docs/outputs.md)), so
`lstar` or `zellkonverter` carry it to an h5ad file, and
`celladmix_add_to_seurat()` adds the same content to a Seurat object.

``` r
sce
```

    ## class: SingleCellExperiment 
    ## dim: 960 296146 
    ## metadata(1): celladmix
    ## assays(2): corrected counts
    ## rownames(960): FZD4 RPL34 ... AREG MMP16
    ## rowData names(2): removed_fraction owner
    ## colnames(296146): Lung5_Rep1_c_1_1_1 Lung5_Rep1_c_1_1_2 ... Lung5_Rep3_c_3_30_4632
    ##   Lung5_Rep3_c_3_30_4636
    ## colData names(10): sample cell_type ... contamination_fraction ambient_fraction
    ## reducedDimNames(3): spatial celladmix_contamination celladmix_neighbors
    ## mainExpName: NULL
    ## altExpNames(0):

``` r
saveRDS(sce, "out_r/replicates_corrected.rds")
```
