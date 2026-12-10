import sys

import dask
import numpy as np
import pandas as pd
import scipy.sparse as sp
import spatialdata as sd
from spatialdata.models import TableModel

## VIASH START
# without viash, from the root of the repository: python src/loaders/spatial/spatialdata_db/script.py <uid> <output>
par = {
  "uid": sys.argv[1] if len(sys.argv) > 1 else "NHyd5DFysygNrkdu0000",  # the smallest Xenium store (3 MB)
  "output": sys.argv[2] if len(sys.argv) > 2 else "raw.spatialdata.zarr",
  "dataset_data_access": "open",  # the catalog cannot say this for a human dataset
}
meta = {
  "resources_dir": "src/utils",
}
sys.path.append("src/loaders/spatial/spatialdata_db")
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import sddb_arguments
import spatialdata_utils
from dataset_metadata import is_label, provenance_keys
from spatial_ground_truth import IMAGES, ITEMS, LABELS, POINTS, SHAPES, TABLE, present_items

TECHNOLOGY = "10x_xenium"
# the table of a store of spatialdata-db, when its catalog does not name one
SOURCE_TABLE = "table"
# spatialdata-db name -> name in the spec; the other elements of a Xenium store are already named as in the spec
RENAME = {"morphology_mip": "image", "morphology_focus": "image"}
ELEMENTS = {*IMAGES, *LABELS, *POINTS, *SHAPES}
GENE_EXPRESSION = "Gene Expression"
CELL_ID = "cell_id"
CELL_TYPE = "cell_type"
# as in the tenx_xenium loader: the cell id of transcripts that are not assigned to a cell, missing values of the
# annotations, and the clusterings that analyses compute, which are not annotations
UNASSIGNED = ["UNASSIGNED", "-1"]
MISSING = ["", "na"]
CLUSTERINGS = ["leiden", "louvain"]


def argument_problems(arguments):
  """What is wrong with the arguments, all at once, before any data is read."""
  problems = dataset_metadata.check_arguments(arguments, ITEMS)
  if arguments.get("dataset_data_access") is None:
    problems.append("the dataset is human, pass --dataset_data_access (open or controlled)")
  # an annotations file needs its column and who made the cell types; the column needs the file
  together = ["input_annotations", "cell_type_column"]
  needed = [*together, *provenance_keys(CELL_TYPE, ITEMS[CELL_TYPE])] if par.get("input_annotations") else together
  if any(par.get(key) is not None for key in together):
    absent = [key for key in needed if par.get(key) is None]
    if absent:
      problems.append(f"the annotations also need {', '.join('--' + key for key in absent)}")
  if par.get("cell_type_column") in CLUSTERINGS:
    problems.append(f"--cell_type_column names {par['cell_type_column']}: computed clusterings are not kept")
  return problems


def read_annotations(path):
  """The annotations by cell id, as text; empty values and NA are missing. As in the tenx_xenium loader."""
  with open(path, "rb") as f:
    compression = "gzip" if f.read(2) == b"\x1f\x8b" else None
  annotations = pd.read_csv(path, dtype=str, keep_default_na=False, compression=compression)
  annotations = annotations.mask(annotations.apply(lambda column: column.str.strip().str.lower().isin(MISSING)))
  cell_id = par.get("cell_id_column") or CELL_ID
  absent = [column for column in [cell_id, par["cell_type_column"]] if column not in annotations]
  if absent:
    raise ValueError(f"The annotations file has no column {absent}; it has {list(annotations.columns)}")
  if annotations[cell_id].isna().any() or annotations[cell_id].duplicated().any():
    raise ValueError(f"The annotations file has rows without a '{cell_id}', or with one that occurs more than once")
  return annotations.set_index(cell_id, drop=False)


def add_annotations(table, annotations):
  """Copy the cell types to `obs`, missing for the cells that have none."""
  unknown = sorted(set(annotations.index) - set(table.obs_names))
  if unknown:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(unknown), 'annotated cell')} not in the data: {unknown[:5]}"
    )
  cell_types = annotations.reindex(table.obs_names).astype(object)[par["cell_type_column"]]
  cell_types = cell_types.mask(cell_types.isin(par.get("cell_type_missing") or []))
  table.obs[CELL_TYPE] = pd.Categorical(cell_types)
  n_labelled = cell_types.dropna().map(is_label).sum()
  print(f">> {n_labelled} of {table.n_obs} cells have a cell type", flush=True)


def keep_known_elements(sdata):
  """Name the elements as in the spec, and drop those the spec does not have."""
  for kind in [sdata.images, sdata.labels, sdata.points, sdata.shapes]:
    for name in list(kind):
      target = RENAME.get(name, name)
      if target not in ELEMENTS or (target != name and target in kind):
        print(f">> Dropping element '{name}'", flush=True)
        del kind[name]
      elif target != name:
        print(f">> Keeping '{name}' as '{target}'", flush=True)
        kind[target] = kind.pop(name)


def make_table(sdata, name, arguments, annotations):
  table = sdata.tables[name]
  keys = table.uns[TableModel.ATTRS_KEY]
  region = keys["region"] if isinstance(keys["region"], str) else keys["region"][0]
  print(f">> spatialdata-db links table '{name}' to '{region}' by '{keys['instance_key']}'", flush=True)

  # only genes: control probes, codewords and blanks are kept in the transcripts
  if "feature_types" in table.var:
    print(f">> Features by type: {table.var['feature_types'].value_counts().to_dict()}", flush=True)
    table = table[:, table.var["feature_types"] == GENE_EXPRESSION].copy()

  # the counts as the only layer, the gene ids as the index
  counts = sp.csr_matrix(table.layers["counts"] if "counts" in table.layers else table.X)
  if not np.array_equal(counts.data, np.round(counts.data)):
    raise ValueError(f"Table '{name}' has non-integer counts")
  for layer in list(table.layers):
    del table.layers[layer]
  table.layers["counts"] = counts.astype(np.int32)
  table.X = None
  feature_id = (table.var["gene_ids"] if "gene_ids" in table.var else table.var_names).astype(str).to_numpy()
  table.var = pd.DataFrame({"feature_id": feature_id, "feature_name": table.var_names.astype(str)}, index=feature_id)

  # the centre of each cell in global, from the element that the table annotates
  centroids = sd.get_centroids(sdata[region], coordinate_system="global").compute()
  instances = table.obs[keys["instance_key"]].astype(centroids.index.dtype)
  table.obsm["spatial"] = centroids.loc[instances, ["x", "y"]].to_numpy(dtype=float)

  spatialdata_utils.add_obs_constants(table, arguments)
  if annotations is not None:
    add_annotations(table, annotations)
  return table


def make_transcripts(points, table):
  """The cell ids of the transcripts as strings that join on the table's obs names, missing for transcripts that are
  not assigned to a cell. As in the tenx_xenium loader."""
  types = {
    "x": "float64", "y": "float64", "z": "float64", "qv": "float64",
    "overlaps_nucleus": "bool", "transcript_id": "int64", CELL_ID: "string",
  }
  max_id = points["transcript_id"].max() if "transcript_id" in points.columns else None
  max_id, counts = dask.compute(max_id, points[CELL_ID].astype("string").value_counts(dropna=False))
  if max_id is not None and max_id > np.iinfo(np.int64).max:
    raise ValueError("transcript_id does not fit in a long")
  df = points.astype({key: value for key, value in types.items() if key in points.columns})

  markers = [value for value in UNASSIGNED if value in counts.index]
  unknown = counts.index.dropna().difference(table.obs_names).difference(markers)
  if len(unknown) > 0:
    raise ValueError(
      f"Transcripts are assigned to {spatialdata_utils.count(len(unknown), 'cell')} not in the table: "
      f"{list(unknown[:5])}"
    )
  print(f">> {counts[markers].sum()} transcripts with cell_id {markers} are not assigned to a cell", flush=True)
  df[CELL_ID] = df[CELL_ID].mask(df[CELL_ID].isin(markers))
  first = [axis for axis in ["x", "y", "z"] if axis in df.columns] + ["feature_name", CELL_ID]
  return spatialdata_utils.replace_points(points, df[[*first, *sorted(set(df.columns) - set(first))]])


import sddb

cat = sddb.Catalog()
ds = cat.dataset(par["uid"])
print(f">> spatialdata-db dataset {ds.uid}: {ds.title} ({ds.technology}, {ds.size_bytes / 1e6:.0f} MB)", flush=True)
if ds.technology != TECHNOLOGY:
  raise ValueError(f"Dataset {ds.uid} is '{ds.technology}', this loader only knows '{TECHNOLOGY}'")

catalog = sddb_arguments.from_catalog(cat, ds)
arguments = catalog | sddb_arguments.not_known(catalog) | sddb_arguments.passed(par)
# before the download, so that a mistake in the arguments fails first
spatialdata_utils.raise_problems(argument_problems(arguments), "The arguments are not valid:")

annotations = None
if par.get("input_annotations") is not None:
  print(f">> Reading the annotations in '{par['input_annotations']}'", flush=True)
  annotations = read_annotations(par["input_annotations"])

if par.get("input") is not None:
  print(f">> Reading the store in '{par['input']}'", flush=True)
  sdata = sd.read_zarr(par["input"])
else:
  print(">> Downloading the store, which needs a LaminHub login", flush=True)
  sdata = ds.to_sdata()
print(sdata, flush=True)

keep_known_elements(sdata)
# every element in global only; fails when an element has several coordinate systems
spatialdata_utils.to_global(sdata)

print(">> Making the table", flush=True)
source_table = ds.default_table if isinstance(ds.default_table, str) else SOURCE_TABLE
table = make_table(sdata, source_table, arguments, annotations)
for name in list(sdata.tables):
  del sdata.tables[name]
sdata.tables[TABLE] = table

if "transcripts" in sdata.points and CELL_ID in sdata.points["transcripts"].columns:
  print(">> Making the transcripts", flush=True)
  sdata.points["transcripts"] = make_transcripts(sdata.points["transcripts"], table)

# who made the items that the dataset has, unless that was passed; the physical scale of global is left out, as the
# catalog only has it for some datasets
sdata.attrs = {}
present = present_items(spatialdata_utils.inventory(sdata))
spatialdata_utils.set_dataset_attrs(sdata, sddb_arguments.not_audited(present, ITEMS, ds) | arguments)

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, par["output"])

# after writing, so that a store that is refused can be looked at
spatialdata_utils.check_store(sd.read_zarr(par["output"]), f"'{par['output']}' is not a valid dataset:")
print(f">> Done: ground truth level '{sdata.attrs['ground_truth_level']}'", flush=True)
