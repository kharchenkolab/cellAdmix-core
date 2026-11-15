"""Write each section of the published CosMx lung cancer dataset (He et al., 2022) as a
bundle in the Xenium layout that cellAdmix reads, with the published cell types.

Inputs: the flat files of the sections (the combined archive
https://nanostring-public-share.s3.us-west-2.amazonaws.com/SMI-Compressed/All+SMI+Flat+data.tar.gz
unpacked, or one section's "Flat_files_and_images" folder) and the cell metadata of the
published Giotto object (SMI_Giotto_Object.RData, from the dataset's Giotto tutorial),
exported with `extract_giotto_metadata.R` to a CSV with one row per cell.

Usage: python prepare_cosmx_sections.py <flat files root> <giotto metadata csv> <out dir> <section> [<section> ...]
Each section becomes <out dir>/<section>/ with transcripts.parquet, cells.parquet,
experiment.xenium and cell_annotation.csv.gz. Molecules without a cell and system controls are
dropped; the negative probes (NegPrb) and false codewords (FalseCode) of each cell are kept as
control molecules, written after all gene molecules, marked by `codeword_category`
("negative_control_probe", "negative_control_codeword") and `is_gene` false as in Xenium
bundles, and counted per cell in cells.parquet. Pixels become micrometers (0.18 um per pixel, z steps of 0.8 um); cell centroids
and areas come from the section's metadata file, in the molecules' frame. Cell ids follow the
Giotto object ("c_<slide>_<fov>_<cell>"). The annotation has two levels shared across the
cohort: `annotation`, the published types with the patient-specific tumor labels merged into
"malignant", the T cell subtypes merged by lineage (CD4+, CD8+, Treg) and the two dendritic
cell labels merged; `cell_type_coarse`, as in the Lung5 example (immune types other than
macrophages pooled)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq

FINE = {"B-cell": "B cells", "T CD4 naive": "CD4+ T cells", "T CD4 memory": "CD4+ T cells", "T CD8 naive": "CD8+ T cells",
        "T CD8 memory": "CD8+ T cells", "Treg": "Treg", "mDC": "DC", "pDC": "DC"}
COARSE = {"B cells": "immune other", "CD4+ T cells": "immune other", "CD8+ T cells": "immune other", "DC": "immune other",
          "NK": "immune other", "Treg": "immune other", "mast": "immune other", "monocyte": "immune other",
          "neutrophil": "immune other", "plasmablast": "immune other", "endothelial": "endothelial", "epithelial": "epithelial",
          "fibroblast": "fibroblast", "macrophage": "macrophage", "malignant": "malignant"}
PX, ZSTEP = 0.18, 0.8


CONTROLS = {"NegPrb": "negative_control_probe", "FalseCode": "negative_control_codeword"}


def write_section(flat_root, meta, out_root, section):
    src = next(Path(flat_root).rglob(f"{section}_tx_file.csv"))
    meta = meta[meta.Run_Tissue_name == section].copy()
    slide = int(meta.slide_ID_numeric.iloc[0])
    fine = meta.cell_type.map(lambda t: "malignant" if str(t).startswith("tumor") else FINE.get(t, t))
    ann = pd.DataFrame(dict(cell_id=meta.cell_ID.astype(str), annotation=fine.to_numpy(),
                            cell_type_coarse=fine.map(COARSE).to_numpy(), niche=meta.niche.to_numpy()))
    known = set(ann.cell_id)
    out = Path(out_root) / section
    out.mkdir(parents=True, exist_ok=True)
    writer, tid, controls = None, 0, []
    totals = {c: {} for c in ("predesigned_gene", *CONTROLS.values())}
    for chunk in pd.read_csv(src, usecols=["fov", "cell_ID", "x_global_px", "y_global_px", "z", "target", "CellComp"],
                             chunksize=2_000_000):
        chunk = chunk[(chunk.cell_ID != 0) & ~chunk.target.str.startswith("SystemControl")]
        cell = "c_" + str(slide) + "_" + chunk.fov.astype(str) + "_" + chunk.cell_ID.astype(str)
        keep = cell.isin(known).to_numpy()
        chunk, cell = chunk[keep], cell[keep]
        category = np.full(len(chunk), "predesigned_gene", dtype=object)
        for prefix, name in CONTROLS.items():
            category[chunk.target.str.startswith(prefix).to_numpy()] = name
        gene = category == "predesigned_gene"
        nucleus = (chunk.CellComp == "Nuclear").to_numpy().astype(np.uint8)
        ids = np.zeros(len(chunk), dtype=np.uint64)
        ids[gene] = np.arange(tid, tid + int(gene.sum()), dtype=np.uint64)
        tbl = pa.table({"transcript_id": pa.array(ids),
                        "cell_id": pa.array(cell.to_numpy().astype(str)), "overlaps_nucleus": pa.array(nucleus),
                        "feature_name": pa.array(chunk.target.to_numpy().astype(str)),
                        "x_location": pa.array((chunk.x_global_px * PX).to_numpy().astype(np.float32)),
                        "y_location": pa.array((chunk.y_global_px * PX).to_numpy().astype(np.float32)),
                        "z_location": pa.array((chunk.z * ZSTEP).to_numpy().astype(np.float32)),
                        "qv": pa.array(np.full(len(chunk), 40.0, dtype=np.float32)),
                        "fov_name": pa.array(chunk.fov.astype(str).to_numpy()),
                        "nucleus_distance": pa.array(np.where(nucleus == 1, 0.0, 1.0).astype(np.float32)),
                        "codeword_index": pa.array(np.zeros(len(chunk), dtype=np.int32)),
                        "codeword_category": pa.array(category.astype(str)),
                        "is_gene": pa.array(gene)})
        if writer is None:
            writer = pq.ParquetWriter(out / "transcripts.parquet", tbl.schema)
        writer.write_table(tbl.filter(pa.array(gene)))
        controls.append(tbl.filter(pa.array(~gene)))
        tid += int(gene.sum())
        for name, counts in totals.items():
            for c, k in cell[category == name].value_counts().items():
                counts[c] = counts.get(c, 0) + int(k)
    # the control molecules after all gene molecules, numbered after them
    controls = pa.concat_tables(controls)
    controls = controls.set_column(0, "transcript_id", pa.array(np.arange(tid, tid + len(controls), dtype=np.uint64)))
    writer.write_table(controls)
    writer.close()
    flat = pd.read_csv(next(Path(flat_root).rglob(f"{section}_metadata_file.csv")),
                       usecols=["fov", "cell_ID", "Area", "CenterX_global_px", "CenterY_global_px"])
    flat.index = "c_" + str(slide) + "_" + flat.fov.astype(str) + "_" + flat.cell_ID.astype(str)
    at = flat.reindex(meta.cell_ID.astype(str))
    if at.Area.isna().any():
        raise ValueError(f"{section}: {int(at.Area.isna().sum())} cells of the annotation are missing from the metadata file")
    cells = pd.DataFrame(dict(cell_id=meta.cell_ID.astype(str).to_numpy(),
                              x_centroid=(at.CenterX_global_px * PX).to_numpy(float),
                              y_centroid=(at.CenterY_global_px * PX).to_numpy(float)))
    cells["transcript_counts"] = cells.cell_id.map(totals["predesigned_gene"]).fillna(0).astype(int)
    cells["control_probe_counts"] = cells.cell_id.map(totals["negative_control_probe"]).fillna(0).astype(int)
    cells["control_codeword_counts"] = cells.cell_id.map(totals["negative_control_codeword"]).fillna(0).astype(int)
    cells["unassigned_codeword_counts"] = 0
    cells["deprecated_codeword_counts"] = 0
    cells["total_counts"] = cells.transcript_counts + cells.control_probe_counts + cells.control_codeword_counts
    cells["cell_area"] = at.Area.to_numpy(float) * PX ** 2
    cells["nucleus_area"] = np.nan
    cells = cells[cells.transcript_counts > 0]
    cells.to_parquet(out / "cells.parquet", index=False)
    genes = sorted(set(pq.read_table(out / "transcripts.parquet", columns=["feature_name"],
                                     filters=[("is_gene", "==", True)]).column(0).to_pylist()))
    (out / "experiment.xenium").write_text(json.dumps({
        "major_version": 4, "minor_version": 0, "patch_version": 0, "run_name": f"CosMx {section}", "region_name": section,
        "preservation_method": "FFPE", "num_cells": int(len(cells)), "pixel_size": PX, "z_step_size": ZSTEP,
        "panel_num_targets_predesigned": len(genes), "analysis_sw_version": "cosmx_flat_files",
        "transcripts_parquet_filepath": "transcripts.parquet", "images": {}}, indent=4))
    ann[ann.cell_id.isin(set(cells.cell_id))].to_csv(out / "cell_annotation.csv.gz", index=False)
    print(f"{section}: slide {slide}, {tid} gene molecules ({int(cells.control_probe_counts.sum())} negative probes, "
          f"{int(cells.control_codeword_counts.sum())} false codewords), {len(cells)} cells, {len(genes)} genes", flush=True)


if __name__ == "__main__":
    flat_root, meta_csv, out_root, sections = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    meta = pd.read_csv(meta_csv, usecols=["cell_ID", "fov", "Run_Tissue_name", "slide_ID_numeric", "cell_type", "niche"])
    for section in sections:
        write_section(flat_root, meta, out_root, section)
