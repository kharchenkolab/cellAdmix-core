"""Read 10x Atera output bundles by writing their Xenium-layout tables.

An Atera output directory carries an ``experiment.spatial`` manifest and
stores molecules, cells and the cell-feature matrix as zipped Zarr stores
(``transcripts.zarr.zip``, ``cells.zarr.zip``, ``cell_feature_matrix.zarr.zip``).
The cellAdmix store builder reads the Xenium layout, so this module writes the
same records into Xenium-named Parquet tables plus an ``experiment.xenium``
manifest, once per bundle, and the rest of the pipeline reads that directory
as an ordinary Xenium bundle:

- ``transcripts.parquet``: transcript_id, cell_id, overlaps_nucleus,
  feature_name, x_location, y_location, z_location, qv, codeword_index,
  codeword_category, is_gene
- ``cells.parquet``: cell_id, x_centroid, y_centroid, transcript_counts,
  cell_area, nucleus_area, nucleus_count
- ``cell_boundaries.parquet`` and ``nucleus_boundaries.parquet``: cell_id,
  vertex_x, vertex_y

Cell ids take the Xenium string form: the eight hexadecimal digits of the
integer id prefix written with the letters a-p (0 -> a, ..., 15 -> p), then
``-`` and the dataset suffix, so (25465, 1) becomes ``aaaagdhj-1``. Molecules
that the Zarr store marks with the id pair (4294967295, 4294967295) are
unassigned and get ``UNASSIGNED``. The feature type of each gene in the
cell-feature matrix ("Gene Expression", "Negative Control Probe", ...) becomes
the molecule's ``codeword_category``, and ``is_gene`` is true for
"Gene Expression" features only.

Reading the Zarr stores requires the ``zarr`` package (version 3 or later).
The conversion also runs as a command, which is how the R package reaches it::

    python -m celladmix.atera [--force] <atera_outs_dir> <out_dir>
"""

from __future__ import annotations

import hashlib
import json
import struct
import sys
import time
from pathlib import Path

import numpy as np

ATERA_MANIFEST = "experiment.spatial"
XENIUM_MANIFEST = "experiment.xenium"
ZARR_STORES = ("transcripts.zarr.zip", "cells.zarr.zip", "cell_feature_matrix.zarr.zip")
XENIUM_TABLES = ("transcripts.parquet", "cells.parquet", "cell_boundaries.parquet", "nucleus_boundaries.parquet")
# Written last, so its presence marks a complete conversion of the recorded source files.
SOURCE_RECORD = "atera_source.json"
# Subdirectory of a cellAdmix output directory that holds the converted tables.
CACHE_DIRNAME = "atera_xenium"
# Molecules of a tile converted at a time: one row group each, so memory is bounded by the chunk
# and every string column stays under Arrow's 2 GB offset limit (a tile can hold over 100 million molecules).
TILE_ROWS_PER_CHUNK = 8_000_000

_LETTERS = np.frombuffer(b"abcdefghijklmnop", dtype=np.uint8)
_UNASSIGNED = np.uint32(0xFFFFFFFF)
_MANIFEST_FIELDS = ("run_name", "region_name", "pixel_size", "z_step_size", "num_cells",
                    "panel_wta", "chemistry_version", "analysis_sw_version")


def atera_bundle_dir(path) -> Path | None:
    """The bundle directory when ``path`` is an Atera bundle or its manifest, else None.

    A directory counts as an Atera bundle when it has ``experiment.spatial``
    and no ``experiment.xenium``; a directory with both is read as Xenium.
    """
    if path is None:
        return None
    path = Path(path)
    if path.is_file() and path.name == ATERA_MANIFEST:
        path = path.parent
    if path.is_dir() and (path / ATERA_MANIFEST).exists() and not (path / XENIUM_MANIFEST).exists():
        return path
    return None


def is_atera_bundle(path) -> bool:
    """Whether ``path`` is an Atera output directory or its ``experiment.spatial``."""
    return atera_bundle_dir(path) is not None


def xenium_cell_ids(pairs: np.ndarray) -> np.ndarray:
    """Convert (prefix, suffix) uint32 id pairs to Xenium cell id strings."""
    pairs = np.asarray(pairs)
    prefix = pairs[:, 0].astype(np.uint64)
    digits = np.stack([(prefix >> np.uint64(4 * (7 - k))) & np.uint64(15) for k in range(8)], axis=1)
    body = np.ascontiguousarray(_LETTERS[digits.astype(np.int64)]).view("S8").ravel().astype(str)
    out = np.char.add(np.char.add(body, "-"), pairs[:, 1].astype(str)).astype(object)
    out[(pairs[:, 0] == _UNASSIGNED) | (pairs[:, 1] == _UNASSIGNED)] = "UNASSIGNED"
    return out


def _zip_central_directory(path: Path) -> bytes:
    """The central directory of a zip archive: one entry per member with its
    name, sizes and CRC-32, so it identifies the archive's content."""
    size = path.stat().st_size
    with open(path, "rb") as handle:
        tail_length = min(size, 22 + 65535)
        handle.seek(size - tail_length)
        tail = handle.read(tail_length)
        position = tail.rfind(b"PK\x05\x06")
        if position < 0:
            raise ValueError(f"{path} is not a zip archive")
        cd_size, cd_offset = struct.unpack_from("<II", tail, position + 12)
        if cd_size == 0xFFFFFFFF or cd_offset == 0xFFFFFFFF:
            # Zip64: the locator before the end record points to the zip64 end record.
            locator = size - tail_length + position - 20
            handle.seek(locator)
            block = handle.read(20)
            if len(block) != 20 or block[:4] != b"PK\x06\x07":
                raise ValueError(f"{path}: zip64 end record locator not found")
            (record_offset,) = struct.unpack_from("<Q", block, 8)
            handle.seek(record_offset)
            record = handle.read(56)
            if len(record) != 56 or record[:4] != b"PK\x06\x06":
                raise ValueError(f"{path}: zip64 end record not found")
            cd_size, cd_offset = struct.unpack_from("<QQ", record, 40)
        handle.seek(cd_offset)
        directory = handle.read(cd_size)
    if len(directory) != cd_size:
        raise ValueError(f"{path}: central directory is truncated")
    return directory


def _file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _content_signature(path: Path) -> str:
    """MD5 of a Zarr zip archive's central directory, or of the whole file
    for the manifest (and for an archive whose directory cannot be read)."""
    if path.name != ATERA_MANIFEST:
        try:
            return hashlib.md5(_zip_central_directory(path)).hexdigest()
        except (OSError, ValueError, struct.error):
            pass
    return _file_md5(path)


def _source_record(src: Path) -> dict:
    """Path, sizes, modification times and content signatures (``md5``) of the
    bundle files the conversion reads."""
    files = {}
    for name in (ATERA_MANIFEST,) + ZARR_STORES:
        path = src / name
        stat = path.stat()
        files[name] = {"size": int(stat.st_size), "mtime": int(stat.st_mtime), "md5": _content_signature(path)}
    return {"source_dir": str(src.resolve()), "files": files}


def _check_conversion(src: Path, out: Path):
    """Compare the conversion record in ``out`` with the files of bundle ``src``.

    Returns ``(current, reason, notice, record)``. A file matches its record
    when its size and modification time are the recorded ones, or else when
    its size and content signature are; a record without signatures (written
    by an earlier version of the conversion) is accepted on equal file names
    and sizes. ``record`` is an updated record to write when the match needed
    the signatures, otherwise None.
    """
    record_path = out / SOURCE_RECORD
    if not record_path.exists() or not all((out / name).exists() for name in XENIUM_TABLES + (XENIUM_MANIFEST,)):
        return False, None, None, None
    try:
        recorded = json.loads(record_path.read_text())
        recorded_files = recorded.get("files") or {}
    except (OSError, ValueError, AttributeError):
        return False, "the conversion record cannot be read", None, None
    by_content, unsigned = [], []
    for name in (ATERA_MANIFEST,) + ZARR_STORES:
        entry = recorded_files.get(name)
        if not isinstance(entry, dict):
            return False, f"{name} is not in the conversion record", None, None
        try:
            stat = (src / name).stat()
        except OSError:
            return False, f"{name} is missing from the bundle", None, None
        if int(stat.st_size) != entry.get("size"):
            return False, f"the size of {name} differs from the recorded one", None, None
        if int(stat.st_mtime) == entry.get("mtime"):
            continue
        if "md5" not in entry:
            unsigned.append(name)
        elif _content_signature(src / name) != entry["md5"]:
            return False, f"the content signature of {name} differs from the recorded one", None, None
        else:
            by_content.append(name)
    if not by_content and not unsigned:
        return True, None, None, None
    record = dict(recorded)
    record.update(_source_record(src))
    if unsigned:
        notice = (f"Conversion record in {out} has no content signatures; the bundle files have the recorded "
                  f"names and sizes, reusing the tables and recording the signatures")
    else:
        notice = f"Bundle files {', '.join(by_content)} match the conversion in {out} by content; reusing the tables"
    return True, None, notice, record


def _write_record(out: Path, record: dict) -> None:
    """Replace the conversion record; an output directory that cannot be
    written to keeps the previous record."""
    try:
        temporary = out / (SOURCE_RECORD + ".tmp")
        temporary.write_text(json.dumps(record, indent=2))
        temporary.replace(out / SOURCE_RECORD)
    except OSError:
        pass


def xenium_tables_current(src, out) -> bool:
    """Whether ``out`` holds a complete conversion of the current files of bundle ``src``.

    The files match the record by size and modification time, or by size and
    content signature (a moved or copied bundle); in the second case the
    record is updated with the present times and signatures.
    """
    current, _, _, record = _check_conversion(Path(src), Path(out))
    if current and record is not None:
        _write_record(Path(out), record)
    return current


def _open_zip(path: Path):
    try:
        import zarr
    except ImportError as exc:
        raise ImportError("Reading Atera Zarr stores requires the zarr package (version 3 or later)") from exc
    return zarr.open_group(zarr.storage.ZipStore(str(path), mode="r"), mode="r")


def _strings(array) -> np.ndarray:
    """A Zarr string array (NumPy StringDType) as an object array of Python strings."""
    return np.array(array[:].tolist(), dtype=object)


def _dictionary_strings(codes, names):
    """Integer codes into ``names`` as a plain Arrow string column."""
    import pyarrow as pa

    return pa.DictionaryArray.from_arrays(
        pa.array(np.asarray(codes).astype(np.int32)), pa.array(list(names), pa.string())
    ).cast(pa.string())


def _feature_types(src: Path, gene_names: list) -> np.ndarray:
    """Feature type of each gene, checked against the transcript store's gene order."""
    matrix = _open_zip(src / "cell_feature_matrix.zarr.zip")
    var_names = list(_strings(matrix["var"]["feature_name"]))
    if var_names != list(gene_names):
        raise ValueError("Atera bundle: feature order differs between cell_feature_matrix and transcripts stores")
    feature_type = matrix["var"]["feature_type"]
    return _strings(feature_type["categories"])[feature_type["codes"][:]]


def _transcript_schema():
    import pyarrow as pa

    return pa.schema([
        ("transcript_id", pa.uint64()), ("cell_id", pa.string()), ("overlaps_nucleus", pa.uint8()),
        ("feature_name", pa.string()), ("x_location", pa.float32()), ("y_location", pa.float32()),
        ("z_location", pa.float32()), ("qv", pa.float32()), ("codeword_index", pa.int32()),
        ("codeword_category", pa.string()), ("is_gene", pa.bool_()),
    ])


def _tile_table(tile, first_id: int, codeword_gene: np.ndarray, gene_names: list, gene_types: np.ndarray,
                start: int = 0, stop: int | None = None):
    """Rows ``start`` to ``stop`` of one grid tile of the transcript store (the whole tile by
    default) as a Xenium-layout Arrow table, with transcript ids from ``first_id``."""
    import pyarrow as pa

    n_tile = tile["location"].shape[0]
    stop = n_tile if stop is None else min(stop, n_tile)
    n = stop - start
    location = tile["location"][start:stop]
    codeword = tile["codeword_identity"][start:stop].ravel()
    gene = codeword_gene[codeword]
    # Convert each distinct cell id once rather than once per molecule.
    ids, inverse = np.unique(tile["cell_id"][start:stop], axis=0, return_inverse=True)
    columns = [
        pa.array(np.arange(first_id, first_id + n, dtype=np.uint64)),
        _dictionary_strings(inverse.ravel(), xenium_cell_ids(ids)),
        pa.array(tile["overlaps_nucleus"][start:stop].ravel().astype(np.uint8)),
        _dictionary_strings(gene, gene_names),
        pa.array(location[:, 0].astype(np.float32)),
        pa.array(location[:, 1].astype(np.float32)),
        pa.array(location[:, 2].astype(np.float32)),
        pa.array(tile["quality_score"][start:stop].ravel().astype(np.float32)),
        pa.array(codeword.astype(np.int32)),
        _dictionary_strings(gene, gene_types),
        pa.array(gene_types[gene] == "Gene Expression"),
    ]
    return pa.Table.from_arrays(columns, schema=_transcript_schema())


def _write_transcripts(src: Path, out: Path, verbose: bool) -> int:
    """Write transcripts.parquet tile by tile; returns the number of molecules."""
    import pyarrow.parquet as pq

    store = _open_zip(src / "transcripts.zarr.zip")
    attrs = dict(store.attrs)
    gene_names = list(attrs["gene_names"])
    codeword_gene = np.asarray(attrs["codeword_gene_mapping"], dtype=np.int64)
    gene_types = _feature_types(src, gene_names)
    grid = store["grid"]
    writer = pq.ParquetWriter(out / "transcripts.parquet", _transcript_schema(), compression="zstd")
    n_written, start = 0, time.time()
    try:
        for key in dict(grid.attrs)["grid_keys"]:
            if key not in grid or grid[key]["location"].shape[0] == 0:
                continue
            n_tile = 0
            for first in range(0, grid[key]["location"].shape[0], TILE_ROWS_PER_CHUNK):
                table = _tile_table(grid[key], n_written, codeword_gene, gene_names, gene_types,
                                    first, first + TILE_ROWS_PER_CHUNK)
                writer.write_table(table, row_group_size=TILE_ROWS_PER_CHUNK)
                n_written += table.num_rows
                n_tile += table.num_rows
            if verbose:
                print(f"  tile {key}: {n_tile:,} molecules "
                      f"({n_written:,} so far, {time.time() - start:.0f} s)", flush=True)
    finally:
        writer.close()
    return n_written


def _write_cells(src: Path, out: Path) -> int:
    """Write cells.parquet and the cell and nucleus boundary tables; returns the number of cells."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    store = _open_zip(src / "cells.zarr.zip")
    ids = xenium_cell_ids(store["cell_id"][:])
    summary = store["cell_summary"][:]
    names = list(dict(store["cell_summary"].attrs)["column_names"])
    column = {name: summary[:, i] for i, name in enumerate(names)}
    matrix = _open_zip(src / "cell_feature_matrix.zarr.zip")
    counts = dict(zip(_strings(matrix["obs"]["barcode"]), matrix["obs"]["transcript_counts"][:]))
    pq.write_table(pa.table({
        "cell_id": pa.array(ids, pa.string()),
        "x_centroid": column["cell_centroid_x"],
        "y_centroid": column["cell_centroid_y"],
        "transcript_counts": np.array([counts.get(i, 0) for i in ids], dtype=np.int64),
        "cell_area": column["cell_area"],
        "nucleus_area": column["nucleus_area"],
        "nucleus_count": column["nucleus_count"],
    }), out / "cells.parquet", compression="zstd")
    # Polygon set 1 holds cell boundaries and set 0 nucleus boundaries; each
    # row of vertices is a padded run of interleaved x, y coordinates.
    for set_index, name in ((1, "cell_boundaries.parquet"), (0, "nucleus_boundaries.parquet")):
        polygons = store[f"polygon_sets/{set_index}"]
        vertices = polygons["vertices"][:]
        n_vertices = polygons["num_vertices"][:].astype(np.int64).ravel()
        cell_index = polygons["cell_index"][:].astype(np.int64).ravel()
        rows = np.repeat(np.arange(len(n_vertices)), n_vertices)
        k = np.concatenate([np.arange(v) for v in n_vertices]) if len(n_vertices) else np.array([], dtype=np.int64)
        pq.write_table(pa.table({
            "cell_id": pa.array(ids[cell_index[rows]], pa.string()),
            "vertex_x": vertices[rows, 2 * k],
            "vertex_y": vertices[rows, 2 * k + 1],
        }), out / name, compression="zstd")
    return len(ids)


def _write_manifest(src: Path, out: Path) -> None:
    spatial = json.loads((src / ATERA_MANIFEST).read_text())
    manifest = {key: spatial[key] for key in _MANIFEST_FIELDS if key in spatial}
    manifest.update(
        transcripts_parquet_filepath="transcripts.parquet",
        source_format="Atera Zarr (experiment.spatial)",
        source_path=str(src.resolve()),
    )
    (out / XENIUM_MANIFEST).write_text(json.dumps(manifest, indent=4))


def write_xenium_tables(src, out, *, verbose: bool = True) -> dict:
    """Write the Xenium-layout tables and manifest for Atera bundle ``src`` into ``out``.

    Returns the numbers of cells and molecules written. The source record is
    written last, so an interrupted conversion is never taken as complete.
    """
    bundle = atera_bundle_dir(src)
    if bundle is None:
        raise ValueError(f"Not an Atera output directory (no {ATERA_MANIFEST} without {XENIUM_MANIFEST}): {src}")
    missing = [name for name in ZARR_STORES if not (bundle / name).exists()]
    if missing:
        raise FileNotFoundError(f"Atera bundle {bundle} is missing {', '.join(missing)}")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name in (SOURCE_RECORD, XENIUM_MANIFEST):
        (out / name).unlink(missing_ok=True)
    if verbose:
        print(f"Writing Xenium-layout tables for Atera bundle {bundle} into {out}", flush=True)
    record = _source_record(bundle)
    n_cells = _write_cells(bundle, out)
    if verbose:
        print(f"  cells: {n_cells:,}", flush=True)
    n_molecules = _write_transcripts(bundle, out, verbose)
    _write_manifest(bundle, out)
    record.update(n_cells=n_cells, n_molecules=n_molecules)
    (out / SOURCE_RECORD).write_text(json.dumps(record, indent=2))
    return {"n_cells": n_cells, "n_molecules": n_molecules}


def ensure_xenium_tables(src, out, *, force: bool = False, verbose: bool = True) -> Path:
    """Return a Xenium bundle directory for Atera bundle ``src``, converting into ``out`` when needed.

    The tables in ``out`` are reused while each of the bundle's manifest and
    Zarr stores keeps the size and modification time recorded at conversion,
    or, when the times differ (a moved or copied bundle), the size and content
    signature: the MD5 of the manifest and of each Zarr archive's central
    directory, which lists the CRC-32 of every member. Before a conversion
    is repeated, the reason is printed.
    """
    out = Path(out)
    bundle = atera_bundle_dir(src)
    if bundle is None:
        raise ValueError(f"Not an Atera output directory: {src}")
    current, reason, notice, record = (False, None, None, None) if force else _check_conversion(bundle, out)
    if current:
        if record is not None:
            _write_record(out, record)
        if verbose:
            print(notice or f"Reusing Xenium-layout tables for Atera bundle {bundle} in {out}", flush=True)
        return out
    if force and (out / SOURCE_RECORD).exists():
        reason = "force requested"
    if reason:
        print(f"Converting the Atera bundle {bundle} again: {reason}", flush=True)
    write_xenium_tables(bundle, out, verbose=verbose)
    return out


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    force = "--force" in argv
    paths = [arg for arg in argv if arg != "--force"]
    if len(paths) != 2:
        print("Usage: python -m celladmix.atera [--force] <atera_outs_dir> <out_dir>", file=sys.stderr)
        return 2
    ensure_xenium_tables(paths[0], paths[1], force=force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
