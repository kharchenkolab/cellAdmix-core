Neighbor Influences Across Patients
================

Eight sections of five lung tumors, three of one patient and two of
another, are corrected for admixture patient by patient and then asked
the same question in every section: which genes rise in each cell type
with the number of neighboring cells of each other type, beyond what
admixture from those neighbors and the cells’ own expression account
for. The notebook shows whether the sections’ annotations agree, the
correction with its checks and the admixture estimates before and after
it, the standard overview of the influences the association test
detects, how well a patient’s result reproduces between its sections
(the floor any difference between patients has to clear), the influences
every patient shares, one comparison between two patients, and one
influence checked against the raw counts and the map. The corrected
counts, the model’s per-cell results and the test’s table end up in one
SingleCellExperiment.

The published cohort has no outcome labels, so the comparison shows the
procedure and its floor, not a biological contrast. The method is
described in [docs/multisample.md](../../docs/multisample.md) (the
section on several patients) and the test in
[docs/generative.md](../../docs/generative.md).

## Inputs

The sections are the published CosMx lung cancer dataset (He et al.,
2022), prepared as in the [replicate
example](../cosmx_lung_replicates/generative_multisample.md):
`prepare_cosmx_sections.py` writes each section as a bundle with the
cells’ centroids and areas from the section’s metadata file, the
negative-probe molecules kept as control features outside the gene
matrix, and the published cell types mapped to one scheme across the
cohort (the patient-specific tumor labels become “malignant”).
`data/<section>` links to the prepared bundles and `out_r/<section>`
holds each section’s factorization; the three Lung5 sections reuse the
replicate example’s.

``` r
patient <- c(Lung5_Rep1 = "Lung5", Lung5_Rep2 = "Lung5", Lung5_Rep3 = "Lung5", Lung6 = "Lung6",
  Lung9_Rep1 = "Lung9", Lung9_Rep2 = "Lung9", Lung12 = "Lung12", Lung13 = "Lung13")
sections <- names(patient)
load_section <- function(name) {
  ann <- read.csv(file.path("data", name, "cell_annotation.csv.gz"), stringsAsFactors = FALSE)
  cellAdmix(file.path("data", name), output_dir = file.path("out_r", name),
    annotation = setNames(ann$annotation, ann$cell_id), num_threads = 8)
}
collection <- cellAdmixCollection(setNames(lapply(sections, load_section), sections))
labels_of <- function(name) collection$datasets[[name]]$annotation(as_vector = TRUE)
show(data.frame(section = sections, patient = unname(patient),
  cells = sapply(sections, function(s) length(labels_of(s))),
  malignant_cells = sapply(sections, function(s) sum(labels_of(s) == "malignant", na.rm = TRUE))))
```

| section     | patient |  cells | malignant\_cells |
| :---------- | :------ | -----: | ---------------: |
| Lung5\_Rep1 | Lung5   |  98002 |            18600 |
| Lung5\_Rep2 | Lung5   | 100335 |            19110 |
| Lung5\_Rep3 | Lung5   |  97809 |            16555 |
| Lung6       | Lung6   |  89975 |            66981 |
| Lung9\_Rep1 | Lung9   |  87606 |            39422 |
| Lung9\_Rep2 | Lung9   | 139504 |            96822 |
| Lung12      | Lung12  |  71304 |            18512 |
| Lung13      | Lung13  |  81236 |            26311 |

## Per-section fits and audits

The generative model’s expression programs start from each section’s own
factorization, so the first step is the ordinary fit per section (cached
under its output directory), then the admixture audit, which finds the
source and target pairs of each section. The collection gathers the
audits.

``` r
collection$fit()
audits <- collection$audit_admixture()
pairs <- audits$pairs(by_sample = TRUE, detected_only = TRUE)
show(data.frame(section = sections, detected_pairs = as.integer(table(factor(pairs$sample, levels = sections)))))
```

| section     | detected\_pairs |
| :---------- | --------------: |
| Lung5\_Rep1 |             157 |
| Lung5\_Rep2 |             158 |
| Lung5\_Rep3 |             158 |
| Lung6       |              73 |
| Lung9\_Rep1 |             131 |
| Lung9\_Rep2 |              79 |
| Lung12      |              95 |
| Lung13      |              80 |

## Do the sections’ annotations agree?

The annotation tree over all sections arranges every section’s labels by
the distance between their pooled expression profiles. A type should sit
with its counterparts in the other sections; a label that joins another
type of its own section first is not the same expression population as
its counterparts. `annotation_agreement()` lists such labels: per
section and type, the total-variation distance of the type’s profile to
the same type in the patient’s other sections and in the other patients,
and to the nearest other type of the same section.

``` r
audits$plot_annotation_tree()
```

<img src="generative_cohort_files/figure-gfm/tree-1.png" alt="" width="864" style="display: block; margin: auto;" />

``` r
agree <- audits$annotation_agreement(groups = patient)
off <- agree[agree$nearer_to_another_type, c("sample", "type", "n_cells", "within_group_distance",
  "between_group_distance", "nearest_type", "nearest_type_distance")]
show(off)
```

| sample      | type         | n\_cells | within\_group\_distance | between\_group\_distance | nearest\_type | nearest\_type\_distance |
| :---------- | :----------- | -------: | ----------------------: | -----------------------: | :------------ | ----------------------: |
| Lung12      | B cells      |     1356 |                      NA |                    0.208 | CD4+ T cells  |                   0.117 |
| Lung9\_Rep1 | B cells      |      871 |                   0.203 |                    0.202 | CD8+ T cells  |                   0.183 |
| Lung9\_Rep2 | B cells      |      757 |                   0.203 |                    0.252 | neutrophil    |                   0.191 |
| Lung12      | CD4+ T cells |     2276 |                      NA |                    0.228 | CD8+ T cells  |                   0.088 |
| Lung13      | CD4+ T cells |     9406 |                      NA |                    0.183 | CD8+ T cells  |                   0.176 |
| Lung6       | CD4+ T cells |     1118 |                      NA |                    0.179 | CD8+ T cells  |                   0.129 |
| Lung9\_Rep1 | CD4+ T cells |     4036 |                   0.132 |                    0.183 | CD8+ T cells  |                   0.129 |
| Lung12      | CD8+ T cells |     1310 |                      NA |                    0.235 | CD4+ T cells  |                   0.088 |
| Lung13      | CD8+ T cells |     3251 |                      NA |                    0.196 | CD4+ T cells  |                   0.176 |
| Lung6       | CD8+ T cells |     1230 |                      NA |                    0.174 | CD4+ T cells  |                   0.129 |
| Lung9\_Rep1 | CD8+ T cells |     2323 |                   0.153 |                    0.189 | Treg          |                   0.126 |
| Lung9\_Rep2 | CD8+ T cells |     1679 |                   0.153 |                    0.256 | Treg          |                   0.143 |
| Lung12      | DC           |     1188 |                      NA |                    0.203 | macrophage    |                   0.108 |
| Lung9\_Rep1 | DC           |     2059 |                   0.201 |                    0.191 | macrophage    |                   0.162 |
| Lung12      | endothelial  |     3121 |                      NA |                    0.239 | mast          |                   0.143 |
| Lung12      | epithelial   |     2154 |                      NA |                    0.217 | malignant     |                   0.171 |
| Lung12      | fibroblast   |    16548 |                      NA |                    0.237 | endothelial   |                   0.148 |
| Lung12      | macrophage   |     1291 |                      NA |                    0.225 | DC            |                   0.108 |
| Lung6       | macrophage   |     6884 |                      NA |                    0.218 | DC            |                   0.193 |
| Lung9\_Rep1 | macrophage   |     4080 |                   0.164 |                    0.213 | DC            |                   0.162 |
| Lung12      | malignant    |    18512 |                      NA |                    0.278 | epithelial    |                   0.171 |
| Lung13      | malignant    |    26311 |                      NA |                    0.359 | CD8+ T cells  |                   0.281 |
| Lung6       | malignant    |    66981 |                      NA |                    0.388 | epithelial    |                   0.384 |
| Lung12      | mast         |     1076 |                      NA |                    0.262 | neutrophil    |                   0.117 |
| Lung12      | monocyte     |      143 |                      NA |                    0.220 | DC            |                   0.136 |
| Lung9\_Rep1 | monocyte     |     1702 |                   0.175 |                    0.193 | macrophage    |                   0.166 |
| Lung12      | neutrophil   |    16699 |                      NA |                    0.162 | CD4+ T cells  |                   0.113 |
| Lung12      | NK           |      567 |                      NA |                    0.223 | CD8+ T cells  |                   0.107 |
| Lung6       | NK           |      184 |                      NA |                    0.205 | CD8+ T cells  |                   0.179 |
| Lung9\_Rep1 | NK           |      746 |                   0.179 |                    0.193 | CD8+ T cells  |                   0.135 |
| Lung9\_Rep2 | NK           |     1182 |                   0.179 |                    0.229 | CD8+ T cells  |                   0.157 |
| Lung6       | Treg         |      319 |                      NA |                    0.170 | CD8+ T cells  |                   0.146 |
| Lung9\_Rep1 | Treg         |     1269 |                   0.161 |                    0.173 | CD8+ T cells  |                   0.126 |
| Lung9\_Rep2 | Treg         |     1716 |                   0.161 |                    0.254 | CD8+ T cells  |                   0.143 |

No Lung5 label is marked: the three sections agree on every type. In the
two Lung9 sections 12 of the 30 labels lie nearer to another type of
their section than to their counterparts, the T cell labels and NK cells
nearest to each other (0.13 to 0.16) and the B cells and myeloid labels
just farther. Lung12 stands apart as a whole: 13 of its 15 labels are
marked, its immune labels nearest to each other and its fibroblasts to
its endothelial cells, so its labels are not the populations they name
in the other patients, and a comparison of its influences with theirs
carries that difference. Lung6 and Lung13 have one section each and so
only other patients to be compared with; their CD4+ and CD8+ T cells lie
nearer to each other (0.13 to 0.18) than to any other patient’s (0.17 to
0.20), a difference between patients larger than that between the two T
cell labels. The malignant cells differ most between patients (0.28 to
0.39), as tumors do. Decisions are pooled only within a patient, so a
label that does not match another patient’s leaves the fit itself
unchanged.

## The generative model per patient

`fit_generative(groups = ...)` treats each patient’s sections as
replicates: it fits each section on its own, pools the decisions within
each patient’s sections and not across patients (a pair that none of a
patient’s sections detects on its own is tested once on their summed
evidence and fitted in all of them when it passes), fits each section
again with its group’s decisions, and once more with one set of
expression programs per cell type shared by the patient’s sections. The
sections of one patient so describe each cell type alike and agree after
the correction; different patients keep their own decisions and
programs, since their differences are part of what the analysis
compares. The amounts, the source profiles and every cell’s admixed
fraction stay the section’s own. A gene the sections’ own fits assign to
different owners is contested and protected in both types. The table
counts each group’s decisions; a patient with one section keeps its own
fit’s decisions and programs.

``` r
model <- audits$fit_generative(groups = patient, num_threads = 8)
counts <- sapply(model$decisions, function(d) { s <- summary(d); setNames(s$n, s$decision) })
show(cbind(decision = rownames(counts), as.data.frame(counts)))
```

| decision        | Lung12 | Lung13 | Lung5 | Lung6 | Lung9 |
| :-------------- | -----: | -----: | ----: | ----: | ----: |
| pairs           |     95 |     80 |   181 |    73 |   154 |
| owned genes     |    960 |    960 |   960 |   960 |   960 |
| contested genes |      0 |      0 |   269 |     0 |   371 |
| induced grants  |      6 |     19 |    93 |    25 |    23 |

## Correction and verification

The fraction of each type’s molecules removed per section, and the
audit’s check of each correction against the withheld markers: the
share of the admixture-linked excess removed, and whether any type lost
its own markers. The fit’s notices (not shown) name pairs of source
types whose profiles lie within the distance the model cannot tell apart
(the T cell labels, NK cells, DC and monocytes), and the check’s notices
name pairs between such types whose admixture the correction left in
place because their markers are contested and so protected in both.

``` r
correction <- model$correct()
removed <- correction$summary()
wide <- reshape(removed[, c("sample", "label", "removed_fraction")], idvar = "label", timevar = "sample", direction = "wide")
names(wide) <- sub("^removed_fraction\\.", "", names(wide))
show(wide[, c("label", sections)])
```

| label        | Lung5\_Rep1 | Lung5\_Rep2 | Lung5\_Rep3 | Lung6 | Lung9\_Rep1 | Lung9\_Rep2 | Lung12 | Lung13 |
| :----------- | ----------: | ----------: | ----------: | ----: | ----------: | ----------: | -----: | -----: |
| B cells      |       0.275 |       0.279 |       0.256 | 0.198 |       0.226 |       0.388 |  0.399 |  0.000 |
| CD4+ T cells |       0.274 |       0.281 |       0.284 | 0.291 |       0.401 |       0.323 |  0.365 |  0.359 |
| CD8+ T cells |       0.363 |       0.385 |       0.365 | 0.433 |       0.379 |       0.324 |  0.398 |  0.342 |
| DC           |       0.400 |       0.397 |       0.379 | 0.382 |       0.375 |       0.328 |  0.358 |  0.354 |
| endothelial  |       0.179 |       0.204 |       0.185 | 0.254 |       0.275 |       0.271 |  0.263 |  0.102 |
| epithelial   |       0.174 |       0.191 |       0.194 | 0.202 |       0.214 |       0.229 |  0.326 |  0.000 |
| fibroblast   |       0.174 |       0.194 |       0.174 | 0.258 |       0.255 |       0.282 |  0.245 |  0.217 |
| macrophage   |       0.143 |       0.152 |       0.113 | 0.250 |       0.330 |       0.267 |  0.379 |  0.196 |
| malignant    |       0.036 |       0.042 |       0.037 | 0.026 |       0.039 |       0.055 |  0.146 |  0.049 |
| mast         |       0.359 |       0.365 |       0.340 | 0.039 |       0.318 |       0.421 |  0.276 |  0.350 |
| monocyte     |       0.320 |       0.350 |       0.299 | 0.108 |       0.338 |       0.332 |  0.000 |  0.000 |
| neutrophil   |       0.199 |       0.194 |       0.207 | 0.118 |       0.225 |       0.147 |  0.272 |  0.000 |
| NK           |       0.361 |       0.391 |       0.347 | 0.000 |       0.411 |       0.397 |  0.131 |  0.000 |
| plasmablast  |       0.235 |       0.240 |       0.231 | 0.177 |       0.235 |       0.188 |  0.315 |  0.233 |
| Treg         |       0.000 |       0.000 |       0.000 | 0.042 |       0.320 |       0.294 |  0.000 |  0.305 |

``` r
report <- audits$evaluate(correction)
show(report$summary()[, c("sample", "leakage_removed_overall", "own_marker_false_removal")], digits = 4)
```

| sample      | leakage\_removed\_overall | own\_marker\_false\_removal |
| :---------- | ------------------------: | --------------------------: |
| Lung5\_Rep1 |                    0.8667 |                      0.0000 |
| Lung5\_Rep2 |                    0.8892 |                      0.0000 |
| Lung5\_Rep3 |                    0.8975 |                      0.0000 |
| Lung6       |                    0.8752 |                      0.0000 |
| Lung9\_Rep1 |                    0.8169 |                      0.0000 |
| Lung9\_Rep2 |                    0.8782 |                      0.0001 |
| Lung12      |                    0.9522 |                      0.0000 |
| Lung13      |                    0.7095 |                      0.0000 |

The audit’s estimate of admixture between every source and target type,
before the correction and what remains after it, for one section of each
of the two patients with several sections, on one color scale. A pair
drawn as an outline has an estimate the audit marks as unreliable: fewer
than three of its markers are three times higher in the source than in
the target, so the excess may be the target’s own expression of genes
both types carry, and the estimate multiplies it by a small share of the
source’s transcripts. Dendritic cells into macrophages is such a pair in
every section: its markers are the antigen-presentation genes CD74 and
HLA-DR, which macrophages express almost as highly, and much of what
stays after the correction is on genes the correction may not remove
from macrophages. A value in parentheses belongs to a pair the section
did not detect itself, corrected because the patient’s other sections
detect it or their pooled test does; a blank cell is a pair the
correction does not fit in that section. The table lists the marked
pairs among the detected ones.

``` r
report$plot_map(samples = c("Lung5_Rep1", "Lung9_Rep1"))
```

<img src="generative_cohort_files/figure-gfm/admixture-maps-1.png" alt="" width="1056" style="display: block; margin: auto;" />

``` r
pairs_all <- audits$pairs(by_sample = TRUE, detected_only = TRUE)
marked <- pairs_all[!pairs_all$reliable, c("sample", "source", "target", "rate", "n_markers", "n_specific_markers")]
cat(sprintf("detected pairs: %d; marked unreliable: %d, carrying %.1f%% of the estimated admixed molecules\n",
  nrow(pairs_all), nrow(marked), 100 * sum(pairs_all$admixed_molecules[!pairs_all$reliable]) / sum(pairs_all$admixed_molecules)))
```

    ## detected pairs: 931; marked unreliable: 43, carrying 11.5% of the estimated admixed molecules

``` r
show(marked[order(marked$source, marked$target, marked$sample), ], digits = 3)
```

| sample      | source       | target       |  rate | n\_markers | n\_specific\_markers |
| :---------- | :----------- | :----------- | ----: | ---------: | -------------------: |
| Lung12      | CD4+ T cells | B cells      | 0.054 |         20 |                    2 |
| Lung12      | CD4+ T cells | CD8+ T cells | 0.063 |         20 |                    1 |
| Lung6       | CD4+ T cells | CD8+ T cells | 0.264 |          7 |                    1 |
| Lung6       | CD4+ T cells | fibroblast   | 0.062 |          7 |                    2 |
| Lung9\_Rep2 | CD4+ T cells | fibroblast   | 0.086 |          7 |                    1 |
| Lung12      | CD4+ T cells | neutrophil   | 0.044 |         20 |                    2 |
| Lung12      | CD4+ T cells | plasmablast  | 0.026 |         20 |                    2 |
| Lung9\_Rep2 | CD4+ T cells | plasmablast  | 0.040 |          7 |                    2 |
| Lung13      | CD8+ T cells | CD4+ T cells | 0.062 |         18 |                    0 |
| Lung5\_Rep2 | CD8+ T cells | CD4+ T cells | 0.045 |         20 |                    1 |
| Lung9\_Rep1 | CD8+ T cells | CD4+ T cells | 0.051 |         20 |                    0 |
| Lung9\_Rep2 | CD8+ T cells | CD4+ T cells | 0.075 |         20 |                    2 |
| Lung13      | CD8+ T cells | DC           | 0.026 |         20 |                    1 |
| Lung13      | CD8+ T cells | macrophage   | 0.039 |         18 |                    2 |
| Lung5\_Rep1 | CD8+ T cells | NK           | 0.021 |         17 |                    0 |
| Lung5\_Rep2 | CD8+ T cells | NK           | 0.034 |         20 |                    0 |
| Lung9\_Rep1 | CD8+ T cells | NK           | 0.054 |         20 |                    1 |
| Lung13      | CD8+ T cells | Treg         | 0.063 |         20 |                    2 |
| Lung9\_Rep1 | CD8+ T cells | Treg         | 0.052 |         20 |                    1 |
| Lung12      | DC           | B cells      | 0.049 |         11 |                    0 |
| Lung9\_Rep1 | DC           | B cells      | 0.089 |         16 |                    2 |
| Lung13      | DC           | CD4+ T cells | 0.155 |         13 |                    0 |
| Lung12      | DC           | macrophage   | 0.218 |         11 |                    0 |
| Lung13      | DC           | macrophage   | 0.231 |         13 |                    1 |
| Lung5\_Rep1 | DC           | macrophage   | 0.067 |         14 |                    0 |
| Lung5\_Rep2 | DC           | macrophage   | 0.037 |         17 |                    0 |
| Lung5\_Rep3 | DC           | macrophage   | 0.063 |         16 |                    2 |
| Lung6       | DC           | macrophage   | 0.375 |         20 |                    2 |
| Lung9\_Rep1 | DC           | macrophage   | 0.293 |         16 |                    0 |
| Lung5\_Rep1 | DC           | monocyte     | 0.012 |         15 |                    1 |
| Lung5\_Rep2 | DC           | monocyte     | 0.030 |         17 |                    1 |
| Lung5\_Rep3 | DC           | monocyte     | 0.049 |         16 |                    1 |
| Lung9\_Rep1 | DC           | monocyte     | 0.083 |         16 |                    0 |
| Lung13      | fibroblast   | CD4+ T cells | 0.072 |         20 |                    1 |
| Lung12      | neutrophil   | DC           | 0.118 |         20 |                    2 |
| Lung12      | neutrophil   | endothelial  | 0.130 |         20 |                    2 |
| Lung12      | neutrophil   | epithelial   | 0.130 |         20 |                    1 |
| Lung12      | neutrophil   | fibroblast   | 0.097 |         20 |                    1 |
| Lung12      | neutrophil   | malignant    | 0.091 |         20 |                    0 |
| Lung13      | plasmablast  | DC           | 0.124 |         13 |                    2 |
| Lung13      | Treg         | CD4+ T cells | 0.087 |         20 |                    0 |
| Lung13      | Treg         | CD8+ T cells | 0.118 |         20 |                    0 |
| Lung9\_Rep1 | Treg         | CD8+ T cells | 0.103 |         20 |                    1 |

## The association test and the overview of influences

`responses()` runs the association test on every cell type of every
section: for each target type, gene and neighboring type, the extra
molecules of the gene per neighboring cell of that type, after the
cell’s own expression (the type’s pooled profile scaled to the cell)
and the admixture from each neighbor have been accounted for. The table
carries the rate per neighbor with its error and z, the dose (how many
such neighbors a target cell has) and the removal. It takes one to two
minutes per section for all types.

The overview condenses the table to one dot per neighboring type (rows)
and target type (columns). Panel a shows what passed: the number of
genes rising with the neighbor (a ring for those the test called),
colored by the share of the target’s molecules the response accounts
for. Panel b shows the effect size: the response to one neighbor as a
percentage of a target cell’s molecules, summed over one gene set for
every section (the genes rising with that neighbor in any section),
filled where the estimate exceeds twice its error. Hatched cells have
fewer than 0.05 neighbors of the type per target cell. The first figure
shows one section of each of the two patients with several sections.

``` r
resp_all <- model$responses()
summ_all <- celladmix_influence_summary(resp_all)
celladmix_plot_influence_overview(summ_all, samples = c("Lung5_Rep1", "Lung9_Rep1"))
```

<img src="generative_cohort_files/figure-gfm/responses-1.png" alt="" width="1056" style="display: block; margin: auto;" />

The rest of the notebook follows one target, the malignant cells, across
all eight sections. The same overview with the sections as columns shows
how each neighboring type’s influence on the tumor cells reproduces
between a patient’s sections and differs between patients.

``` r
resp <- resp_all[resp_all$target == "malignant", ]
summ <- summ_all[summ_all$target == "malignant", ]
celladmix_plot_influence_overview(summ, columns = "sample", target = "malignant", samples = sections)
```

<img src="generative_cohort_files/figure-gfm/responses-malignant-1.png" alt="" width="1056" style="display: block; margin: auto;" />

``` r
# the effect size in percent of a cell's molecules per neighbor, blank where it is below twice its error or rests on few contacts
summ$shown <- ifelse(summ$effect >= 2 * summ$effect_se & !summ$low_dose, sprintf("%.2f", 100 * summ$effect), "")
effect <- reshape(summ[, c("source", "sample", "shown")], idvar = "source", timevar = "sample", direction = "wide")
names(effect) <- sub("^shown\\.", "", names(effect))
show(effect[, c("source", sections)])
```

| source       | Lung5\_Rep1 | Lung5\_Rep2 | Lung5\_Rep3 | Lung6 | Lung9\_Rep1 | Lung9\_Rep2 | Lung12 | Lung13 |
| :----------- | :---------- | :---------- | :---------- | :---- | :---------- | :---------- | :----- | :----- |
| B cells      |             |             |             |       |             |             | 0.05   |        |
| CD4+ T cells |             | 0.35        | 0.19        |       | 0.03        |             |        | 0.29   |
| CD8+ T cells |             |             |             |       |             | 0.04        |        | 0.31   |
| DC           |             | 0.03        | 0.04        |       |             |             |        | 0.13   |
| endothelial  | 0.15        | 0.21        | 0.11        | 0.04  |             | 0.03        |        |        |
| epithelial   | 0.16        | 0.38        | 0.25        | 0.09  |             | 0.04        | 0.08   |        |
| fibroblast   | 0.57        | 0.49        | 0.50        | 0.44  | 0.08        | 0.07        | 0.10   | 0.13   |
| macrophage   | 0.25        | 0.26        | 0.29        | 0.34  | 0.11        | 0.09        |        | 0.17   |
| mast         | 0.14        | 0.25        | 0.07        |       |             |             | 0.10   | 0.12   |
| monocyte     |             |             |             |       |             |             |        |        |
| neutrophil   | 0.21        | 0.13        | 0.25        |       | 0.03        | 0.07        | 0.09   |        |
| NK           |             |             |             |       |             | 0.04        | 0.05   |        |
| plasmablast  | 0.23        | 0.47        | 0.45        |       |             |             | 0.07   | 0.07   |
| Treg         |             |             |             |       |             |             |        |        |

## Reproducibility within a patient: the floor

Two sections of one tumor should give the same rates. Per pair of
sections, the difference of the rates in units of its error over all
rows (gene by neighboring type), the share of rows that differ at |z|
above 3, the correlation of the rates among the rows strong in either
section (z at least 3), and the correlation of the per-pair effect size
across the neighboring types. Serial sections of one patient set the
floor: a difference between patients is credible only well above what
two sections of one tumor show.

``` r
difference <- function(resp, a, b) {
  # two sections side by side: the rate difference in units of its error, per gene and neighboring type
  x <- resp[resp$sample == a & is.na(resp$reason), ]; y <- resp[resp$sample == b & is.na(resp$reason), ]
  key <- intersect(paste(x$source, x$gene), paste(y$source, y$gene))
  x <- x[match(key, paste(x$source, x$gene)), ]; y <- y[match(key, paste(y$source, y$gene)), ]
  se <- sqrt(x$contact_se^2 + y$contact_se^2)
  ok <- is.finite(x$contact_rate) & is.finite(y$contact_rate) & is.finite(se) & se > 0
  z <- ((x$contact_rate - y$contact_rate) / se)[ok]
  strong <- ((x$z >= 3) | (y$z >= 3))[ok]
  strong[is.na(strong)] <- FALSE
  data.frame(rows = sum(ok), rows_above_3 = sum(abs(z) > 3), share = mean(abs(z) > 3), strong_rows = sum(strong),
    rate_correlation_strong = cor(x$contact_rate[ok][strong], y$contact_rate[ok][strong]))
}
pairs <- list(c("Lung5_Rep1", "Lung5_Rep2"), c("Lung5_Rep1", "Lung5_Rep3"), c("Lung5_Rep2", "Lung5_Rep3"), c("Lung9_Rep1", "Lung9_Rep2"),
  c("Lung5_Rep1", "Lung9_Rep1"), c("Lung5_Rep1", "Lung6"), c("Lung5_Rep1", "Lung12"), c("Lung5_Rep1", "Lung13"))
eff <- reshape(summ[, c("source", "sample", "effect")], idvar = "source", timevar = "sample", direction = "wide")
names(eff) <- sub("^effect\\.", "", names(eff))
floor <- do.call(rbind, lapply(pairs, function(p) {
  d <- difference(resp, p[[1]], p[[2]])
  e <- eff[, p]; e <- e[complete.cases(e), ]
  cbind(comparison = paste(p[[1]], "vs", p[[2]]), d, effect_correlation_over_types = cor(e[[1]], e[[2]]))
}))
show(floor)
```

| comparison                 |  rows | rows\_above\_3 | share | strong\_rows | rate\_correlation\_strong | effect\_correlation\_over\_types |
| :------------------------- | ----: | -------------: | ----: | -----------: | ------------------------: | -------------------------------: |
| Lung5\_Rep1 vs Lung5\_Rep2 | 13440 |             53 | 0.004 |          197 |                     0.123 |                            0.797 |
| Lung5\_Rep1 vs Lung5\_Rep3 | 13440 |             47 | 0.003 |          203 |                     0.467 |                            0.879 |
| Lung5\_Rep2 vs Lung5\_Rep3 | 13440 |             56 | 0.004 |          208 |                     0.192 |                            0.915 |
| Lung9\_Rep1 vs Lung9\_Rep2 | 13440 |             23 | 0.002 |          133 |                     0.000 |                            0.299 |
| Lung5\_Rep1 vs Lung9\_Rep1 | 13440 |             92 | 0.007 |          169 |                   \-0.115 |                          \-0.163 |
| Lung5\_Rep1 vs Lung6       | 13440 |            148 | 0.011 |          239 |                   \-0.185 |                            0.566 |
| Lung5\_Rep1 vs Lung12      | 13440 |             88 | 0.007 |          186 |                     0.362 |                            0.708 |
| Lung5\_Rep1 vs Lung13      | 13440 |            103 | 0.008 |          229 |                   \-0.093 |                          \-0.244 |

## Influences shared by every patient

Per gene and neighboring type, the number of sections in which the gene
rises with that neighbor at z 3 or more and the number of patients with
at least one such section. The rows at the top are the influences most
patients show, those rising in a majority of the patients. Beside them
stand the test’s caveats, from any section where the row is strong:
“several sources” when the gene rises with three or more neighboring
types, so that no single type accounts for it (a regional state, or a
response beyond the nearest neighbors); “source carries the gene” when
the neighbor expresses the gene at twice the malignant level or more, so
that the association may be admixture left in the cells. The cell type
with the highest level of the gene over the cohort, and how far that
level stands above the median type (`specificity`), say whether the gene
belongs to any cell type at all.

``` r
# the original counts, the corrections, the model's per-cell results and the test's table in one object
sce <- correction$to_sce(resp_all)
cd <- SummarizedExperiment::colData(sce)
counts <- SummarizedExperiment::assay(sce, "counts")
labelled <- !is.na(cd$cell_type)
level <- sapply(split(which(labelled), cd$cell_type[labelled]), function(i) Matrix::rowSums(counts[, i, drop = FALSE]))
level <- sweep(level, 2, colSums(level), "/")
specificity <- apply(level, 1, max) / apply(level, 1, stats::median)
top_type <- colnames(level)[max.col(level, ties.method = "first")]
names(top_type) <- rownames(level)
d <- resp[is.na(resp$reason), ]
d$strong <- !is.na(d$z) & d$z >= 3
d$patient <- patient[d$sample]
key <- paste(d$source, d$gene)
by_row <- data.frame(source = d$source[!duplicated(key)], gene = d$gene[!duplicated(key)], row.names = key[!duplicated(key)])
by_row$sections <- as.integer(tapply(d$strong, key, sum)[rownames(by_row)])
by_row$patients <- as.integer(tapply(ifelse(d$strong, d$patient, NA), key, function(p) length(unique(p[!is.na(p)])))[rownames(by_row)])
by_row$rate <- as.numeric(tapply(d$contact_rate, key, median)[rownames(by_row)])
by_row$rate_min <- as.numeric(tapply(d$contact_rate, key, min)[rownames(by_row)])
by_row$rate_max <- as.numeric(tapply(d$contact_rate, key, max)[rownames(by_row)])
by_row$neighbors <- as.numeric(tapply(d$mean_neighbors, key, mean)[rownames(by_row)])
by_row$caveats <- as.character(tapply(ifelse(d$strong, d$caveats, ""), key, function(x) {
  x <- unique(unlist(strsplit(x[nzchar(x)], "; "))); paste(sort(x), collapse = "; ")
})[rownames(by_row)])
by_row$top_type <- unname(top_type[by_row$gene])
by_row$specificity <- unname(specificity[by_row$gene])
n_patients <- length(unique(d$patient))
cat("rows by the number of patients in which the gene rises with the neighbor:\n")
```

    ## rows by the number of patients in which the gene rises with the neighbor:

``` r
print(table(by_row$patients[by_row$patients > 0]))
```

    ## 
    ##   1   2   3   4 
    ## 564  49  10   3

``` r
shared <- by_row[by_row$patients > n_patients / 2, ]
shared <- shared[order(nzchar(shared$caveats), -shared$patients, -shared$sections, -shared$rate), ]
rownames(shared) <- NULL
show(shared, digits = 3)
```

| source       | gene     | sections | patients |  rate | rate\_min | rate\_max | neighbors | caveats                                  | top\_type   | specificity |
| :----------- | :------- | -------: | -------: | ----: | --------: | --------: | --------: | :--------------------------------------- | :---------- | ----------: |
| fibroblast   | CCND1    |        6 |        4 | 0.015 |     0.004 |     0.067 |     0.875 |                                          | epithelial  |       4.010 |
| fibroblast   | KRT6A    |        5 |        3 | 0.025 |     0.000 |     0.311 |     0.875 |                                          | malignant   |      10.131 |
| macrophage   | TACSTD2  |        4 |        3 | 0.010 |     0.000 |     0.041 |     0.386 |                                          | malignant   |       7.753 |
| fibroblast   | KRT16    |        3 |        3 | 0.005 |     0.000 |     0.032 |     0.875 |                                          | malignant   |       3.983 |
| fibroblast   | COL9A2   |        6 |        4 | 0.022 |     0.000 |     0.116 |     0.875 | several sources                          | neutrophil  |       1.524 |
| fibroblast   | DUSP5    |        5 |        4 | 0.020 |     0.008 |     0.272 |     0.875 | several sources                          | plasmablast |       1.737 |
| fibroblast   | SERPINA1 |        5 |        3 | 0.025 |     0.000 |     0.093 |     0.875 | several sources                          | epithelial  |       8.481 |
| fibroblast   | KRT6C    |        5 |        3 | 0.020 |     0.000 |     0.086 |     0.875 | several sources                          | malignant   |       4.874 |
| macrophage   | DUSP5    |        4 |        3 | 0.035 |     0.000 |     0.173 |     0.386 | several sources                          | plasmablast |       1.737 |
| CD4+ T cells | COL9A2   |        4 |        3 | 0.027 |     0.000 |     0.522 |     0.163 | several sources                          | neutrophil  |       1.524 |
| macrophage   | NPPC     |        4 |        3 | 0.015 |     0.003 |     0.052 |     0.386 | several sources; source carries the gene | neutrophil  |       1.518 |
| macrophage   | HSPB1    |        3 |        3 | 0.012 |     0.000 |     0.091 |     0.386 | several sources                          | malignant   |       2.937 |
| macrophage   | HSPA1A   |        3 |        3 | 0.006 |     0.000 |     0.054 |     0.386 | several sources                          | NK          |       2.969 |

The rows without caveats come first. COL9A2, which the uncaveated
ranking would have put on top, rises with fibroblasts and with several
other neighboring types in the same sections. Its level is highest in
neutrophils and barely above the median cell type: it makes up about 1%
of every type’s molecules, and in malignant cells it grows with the
cell’s segmented area rather than with its molecules, as the negative
control probes do. It is not admixture from fibroblasts, whose own
markers show no excess left after the correction, and not a response any
one neighbor explains; whatever its spatial pattern is, it should not be
read as an influence of fibroblasts. The plot gives the rate per
neighbor of the leading rows without caveats in every section, with
twice the standard error.

``` r
top <- head(shared[!nzchar(shared$caveats), ], 8)
pts <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
  r <- resp[resp$source == top$source[[i]] & resp$gene == top$gene[[i]], ]
  r <- r[match(sections, r$sample), ]
  data.frame(influence = paste(top$gene[[i]], "with", top$source[[i]], "neighbors"), section = factor(sections, levels = sections),
    patient = unname(patient[sections]), rate = r$contact_rate, se = r$contact_se)
}))
pts$influence <- factor(pts$influence, levels = unique(pts$influence))
ggplot(pts, aes(section, rate, color = patient)) +
  geom_hline(yintercept = 0, color = "#cccccc", linewidth = 0.3) +
  geom_pointrange(aes(ymin = rate - 2 * se, ymax = rate + 2 * se), size = 0.3) +
  facet_wrap(~ influence, nrow = 2, scales = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = NULL, y = "molecules per neighbor", title = "the influences most patients show: the rate per neighbor in every section, with twice its error") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
```

<img src="generative_cohort_files/figure-gfm/shared-plot-1.png" alt="" width="1344" style="display: block; margin: auto;" />

## A comparison between two patients

Lung5 and Lung9 are the two patients with several sections. The quantity
compared is the rate relative to the gene’s baseline, the extra
molecules per neighbor as a fraction of the gene’s molecules per
malignant cell in the same section, which removes the difference in
baseline expression between two tumors (a gene expressed twenty times
lower in one tumor cannot rise by the same number of molecules), and the
comparison is restricted to genes both patients’ malignant cells express
(at least 0.05 molecules per cell). A patient’s value is the mean over
its sections, with an error that is the larger of its between-section
spread and its measurement error, divided by the number of sections; a
patient with one section borrows the between-section spread pooled over
the patients that have several. The same procedure applied to a false
split of Lung5, one section against the other two, gives the floor.

``` r
resp$per_cell <- resp$observed / resp$n_cells
resp$relative_rate <- resp$contact_rate / pmax(resp$per_cell, 1e-9)
resp$relative_se <- resp$contact_se / pmax(resp$per_cell, 1e-9)
patient_table <- function(resp, mapping) {
  # per gene, neighboring type and patient: the mean over the sections, the spread between them, their number and the mean squared error within them
  d <- resp[is.na(resp$reason), ]
  d$patient <- mapping[d$sample]
  d$err2 <- ifelse(is.finite(d$relative_se), d$relative_se^2, NA)
  row <- paste(d$source, d$gene); groups <- sort(unique(d$patient))
  stat <- function(v, f) sapply(groups, function(p) {
    t <- tapply(v[d$patient == p], row[d$patient == p], f)
    as.numeric(t[unique(row)])
  })
  rows <- unique(row)
  list(rows = rows, source = d$source[match(rows, row)], gene = d$gene[match(rows, row)],
    mean = stat(d$relative_rate, mean), sd = stat(d$relative_rate, function(x) if (length(x) > 1) sd(x) else NA),
    n = stat(d$relative_rate, length), within = stat(d$err2, function(x) mean(x, na.rm = TRUE)))
}
compare <- function(resp, mapping, a, b, pooled_between, genes) {
  t <- patient_table(resp, mapping)
  var_of <- function(p) {
    n <- t$n[, p]
    between <- if (max(n, na.rm = TRUE) > 1) t$sd[, p]^2 else pooled_between[t$rows]
    between[is.na(between)] <- 0; within <- t$within[, p]; within[is.na(within)] <- 0
    pmax(between, within) / n
  }
  z <- (t$mean[, a] - t$mean[, b]) / sqrt(var_of(a) + var_of(b))
  out <- data.frame(source = t$source, gene = t$gene, a = t$mean[, a], b = t$mean[, b], z = z)
  names(out)[3:4] <- c(a, b)
  out[out$gene %in% genes, ]
}
t <- patient_table(resp, patient)
multi <- colnames(t$n)[apply(t$n, 2, max, na.rm = TRUE) > 1]
pooled_between <- setNames(rowMeans(t$sd[, multi, drop = FALSE]^2, na.rm = TRUE), t$rows)
base <- resp[!duplicated(paste(resp$sample, resp$gene)), ]
base$patient <- patient[base$sample]
baseline <- tapply(base$per_cell, list(base$gene, base$patient), mean)
genes <- rownames(baseline)[baseline[, "Lung5"] >= 0.05 & baseline[, "Lung9"] >= 0.05]
between <- compare(resp, patient, "Lung5", "Lung9", pooled_between, genes)
split <- ifelse(sections == "Lung5_Rep1", "Lung5 Rep1", ifelse(patient == "Lung5", "Lung5 others", patient))
names(split) <- sections
false_split <- compare(resp, split, "Lung5 Rep1", "Lung5 others", pooled_between, genes)
cat(sprintf("genes both patients express: %d; rows: %d\n", length(genes), nrow(between)))
```

    ## genes both patients express: 931; rows: 13034

``` r
cat(sprintf("Lung5 against Lung9: %d rows with |z| > 3 (%.4f)\n", sum(abs(between$z) > 3, na.rm = TRUE), mean(abs(between$z) > 3, na.rm = TRUE)))
```

    ## Lung5 against Lung9: 67 rows with |z| > 3 (0.0051)

``` r
cat(sprintf("false split of Lung5: %d rows with |z| > 3 (%.4f)\n", sum(abs(false_split$z) > 3, na.rm = TRUE), mean(abs(false_split$z) > 3, na.rm = TRUE)))
```

    ## false split of Lung5: 0 rows with |z| > 3 (0.0000)

``` r
dose <- tapply(resp$mean_neighbors, list(resp$source, patient[resp$sample]), mean, na.rm = TRUE)
top <- head(between[order(-abs(between$z)), ], 12)
top$neighbors_per_cell_Lung5 <- dose[top$source, "Lung5"]
top$neighbors_per_cell_Lung9 <- dose[top$source, "Lung9"]
top$caveats <- by_row[paste(top$source, top$gene), "caveats"]
top$top_type <- unname(top_type[top$gene])
rownames(top) <- NULL
show(top, digits = 4)
```

| source     | gene   |  Lung5 |  Lung9 |       z | neighbors\_per\_cell\_Lung5 | neighbors\_per\_cell\_Lung9 | caveats                                  | top\_type   |
| :--------- | :----- | -----: | -----: | ------: | --------------------------: | --------------------------: | :--------------------------------------- | :---------- |
| fibroblast | WNT11  | 0.2724 | 0.0091 | 12.9712 |                      0.7749 |                      0.5353 |                                          | neutrophil  |
| fibroblast | TGFBR2 | 0.0775 | 0.0009 | 11.7238 |                      0.7749 |                      0.5353 |                                          | endothelial |
| fibroblast | IGKC   | 0.0599 | 0.0000 | 11.4686 |                      0.7749 |                      0.5353 | several sources; source carries the gene | plasmablast |
| fibroblast | KRT6A  | 0.1087 | 0.0000 | 10.2855 |                      0.7749 |                      0.5353 |                                          | malignant   |
| fibroblast | IGHA1  | 0.0562 | 0.0000 |  9.5471 |                      0.7749 |                      0.5353 | several sources; source carries the gene | plasmablast |
| monocyte   | KRT7   | 0.1398 | 0.0000 |  9.1469 |                      0.0385 |                      0.0319 |                                          | epithelial  |
| macrophage | CLDN4  | 0.0455 | 0.0000 |  8.8372 |                      0.2349 |                      0.1185 |                                          | malignant   |
| epithelial | UBE2C  | 0.0776 | 0.0000 |  8.3371 |                      0.2354 |                      0.0864 | several sources                          | neutrophil  |
| fibroblast | EPHB3  | 0.0794 | 0.0001 |  7.9644 |                      0.7749 |                      0.5353 |                                          | malignant   |
| macrophage | CXCL5  | 0.2372 | 0.0309 |  7.7170 |                      0.2349 |                      0.1185 | several sources                          | malignant   |
| macrophage | KRT23  | 0.1402 | 0.0033 |  7.6515 |                      0.2349 |                      0.1185 | several sources                          | malignant   |
| fibroblast | COL6A1 | 0.0859 | 0.0000 |  7.2350 |                      0.7749 |                      0.5353 | source carries the gene                  | fibroblast  |

A difference between the patients carries the caveats of its row: a gene
that rises with several neighboring types in one tumor differs between
tumors in the region it marks rather than in a response to that
neighbor, and a gene the neighbor carries differs with the admixture the
fit left.

## One influence inspected

The most widely shared influence without caveats, checked against the
raw counts: the gene’s molecules per thousand in malignant cells, by the
number of cells of the neighboring type among the cell’s fifteen nearest
neighbors, before and after the correction, in every section. An
association that the correction leaves in place is not admixture from
that neighbor; a gene the tumor cells own is never removed, so its two
curves coincide. The map shows one section’s densest region of such
contacts, with the malignant cells colored by the gene’s count and the
neighboring type marked.

``` r
corrected <- SummarizedExperiment::assay(sce, "corrected")
neighbors <- SingleCellExperiment::reducedDim(sce, "celladmix_neighbors")
clean <- shared[!nzchar(shared$caveats), ]
src <- clean$source[[1]]; gene <- clean$gene[[1]]
rows <- list()
for (name in sections) {
  cols <- which(cd$sample == name)
  mal <- !is.na(cd$cell_type[cols]) & cd$cell_type[cols] == "malignant"
  tot <- Matrix::colSums(counts[, cols])
  b <- as.numeric(counts[gene, cols]); a <- as.numeric(corrected[gene, cols])
  k <- neighbors[cols, src]
  for (bin in list(c(0, 0, "0"), c(1, 1, "1"), c(2, 2, "2"), c(3, 99, "3 or more"))) {
    sel <- mal & k >= as.numeric(bin[[1]]) & k <= as.numeric(bin[[2]])
    if (sum(sel) >= 50) {
      rows[[length(rows) + 1]] <- data.frame(section = name, neighbors = bin[[3]], cells = sum(sel),
        before = 1000 * sum(b[sel]) / sum(tot[sel]), after = 1000 * sum(a[sel]) / sum(tot[sel]))
    }
  }
}
curve <- do.call(rbind, rows)
curve$section <- factor(curve$section, levels = sections)
curve$neighbors <- factor(curve$neighbors, levels = c("0", "1", "2", "3 or more"))
long <- rbind(data.frame(curve[, c("section", "neighbors")], counts = "original counts", value = curve$before),
  data.frame(curve[, c("section", "neighbors")], counts = "corrected counts", value = curve$after))
ggplot(long, aes(neighbors, value, color = counts, group = counts)) +
  geom_line() + geom_point() +
  facet_wrap(~ section, nrow = 2) +
  scale_color_manual(values = c("original counts" = "#1f5f99", "corrected counts" = "#d95f02"), name = NULL) +
  labs(x = paste(src, "cells among the 15 nearest"), y = paste(gene, "molecules per 1000 in malignant cells")) +
  theme_classic(base_size = 9)
```

<img src="generative_cohort_files/figure-gfm/followup-1.png" alt="" width="1344" style="display: block; margin: auto;" />

``` r
name <- "Lung5_Rep1"
cols <- which(cd$sample == name)
xy <- SingleCellExperiment::reducedDim(sce, "spatial")[cols, ]
labels <- cd$cell_type[cols]
mal <- !is.na(labels) & labels == "malignant"
k <- neighbors[cols, src]
b <- as.numeric(counts[gene, cols])
near <- mal & k >= 1
xb <- seq(min(xy[, 1]), max(xy[, 1]), length.out = 6); yb <- seq(min(xy[, 2]), max(xy[, 2]), length.out = 6)
h <- table(cut(xy[near, 1], xb, include.lowest = TRUE), cut(xy[near, 2], yb, include.lowest = TRUE))
ij <- which(h == max(h), arr.ind = TRUE)[1, ]   # the fifth of the section with the most such contacts
win <- xy[, 1] >= xb[ij[[1]]] & xy[, 1] <= xb[ij[[1]] + 1] & xy[, 2] >= yb[ij[[2]]] & xy[, 2] <= yb[ij[[2]] + 1]
is_src <- !is.na(labels) & labels == src
df <- data.frame(x = xy[, 1], y = xy[, 2], kind = ifelse(mal, "malignant", ifelse(is_src, src, "other")), value = log1p(b))[win, ]
ggplot() +
  geom_point(data = df[df$kind == "other", ], aes(x, y), size = 0.3, color = "#dddddd") +
  geom_point(data = df[df$kind == src, ], aes(x, y), size = 0.6, color = "#e6862c") +
  geom_point(data = df[df$kind == "malignant", ], aes(x, y, color = value), size = 0.7) +
  scale_color_viridis_c(name = paste(gene, "molecules per\nmalignant cell, log(1 + n)")) +
  coord_fixed() +
  labs(title = paste0(sub("_", " ", name), ": ", gene, " in malignant cells, ", src, " cells in orange"), x = NULL, y = NULL) +
  theme_classic(base_size = 9)
```

<img src="generative_cohort_files/figure-gfm/map-1.png" alt="" width="672" style="display: block; margin: auto;" />

## What the notebook delivers

The result of the analysis is one `SingleCellExperiment`
(`correction$to_sce(resp_all)`, built above, in the layout of
[docs/outputs.md](../../docs/outputs.md)): the corrected and the
original counts of all eight sections, each cell’s section, type,
removal, contamination fraction by source and neighbors of every type,
and in `metadata(sce)$celladmix` the model’s pairs and induced genes,
the association test’s table for every target type, with its caveats,
and its summary. The overview and the shared influences describe the
cohort; the caveats and the audit’s marks say which of its rows and
pairs to read with care. The comparison between patients is the
procedure with its floor: without outcome labels, a difference between
two tumors says that their malignant cells respond differently to the
same neighbor, not why. A patient with one section has no spread of its
own, so its differences rest on a borrowed error and should be read with
that in mind.

``` r
dir.create("out_r/cohort", showWarnings = FALSE, recursive = TRUE)
saveRDS(sce, "out_r/cohort/cohort_corrected.rds")
sce
```

    ## class: SingleCellExperiment 
    ## dim: 960 765771 
    ## metadata(1): celladmix
    ## assays(2): corrected counts
    ## rownames(960): FZD4 RPL34 ... AREG MMP16
    ## rowData names(2): removed_fraction owner
    ## colnames(765771): Lung5_Rep1_c_1_1_1 Lung5_Rep1_c_1_1_2 ... Lung13_c_8_20_4003 Lung13_c_8_20_4004
    ## colData names(10): sample cell_type ... contamination_fraction ambient_fraction
    ## reducedDimNames(3): spatial celladmix_contamination celladmix_neighbors
    ## mainExpName: NULL
    ## altExpNames(0):
