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
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import IMAGES, LABELS, POINTS, SHAPES, TABLE, is_label, present_items, source_attrs

TECHNOLOGY = "10x_xenium"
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
# the arguments that the catalog of spatialdata-db fills in, unless they are passed
METADATA = [
  "dataset_id", "dataset_name", "dataset_url", "dataset_reference", "dataset_summary", "dataset_description",
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
]
REQUIRED = [
  "dataset_id", "dataset_name", "dataset_summary", "dataset_description",
  "organism_ontology_term_id", "assay_ontology_term_id", "tissue_ontology_term_id",
]


def check_arguments():
  if par.get("input_annotations") is None:
    return
  absent = [key for key in ["cell_type_column", "cell_type_source_description"] if not par.get(key)]
  if absent:
    raise ValueError(f"--input_annotations also needs {', '.join('--' + key for key in absent)}")
  computed = [column for column in label_columns() if column in CLUSTERINGS]
  if computed:
    raise ValueError(f"--cell_type_column or --obs_columns names {', '.join(computed)}: computed clusterings are not kept")


def label_columns():
  return [par["cell_type_column"], *(par.get("obs_columns") or [])]


def from_catalog(cat, ds):
  """The metadata arguments of a dataset, as far as the catalog of spatialdata-db knows them."""
  from sddb.citations import citations_text

  efo = {tech["id"]: tech.get("efo_id") for tech in cat.technologies()["technologies"]}
  # the catalog cites a study, with a published entry when it has one
  reference = citations_text(cat.query(validation=None, study_id=ds.study_id))[0].strip() if ds.study_id else None
  values = {
    "dataset_id": f"spatialdata_db/{ds.uid}",
    "dataset_name": ds.title,
    "dataset_url": ds.dataset_url,
    "dataset_reference": [reference] if reference else None,
    # the catalog has a title, but no summary or description
    "dataset_summary": ds.title,
    "dataset_description": f"{ds.title} (study {ds.study_id}), spatialdata-db dataset {ds.uid}.",
    "organism": ds.organism,
    "organism_ontology_term_id": ds.organism_id,
    "assay": ds.assay,
    "assay_ontology_term_id": efo.get(ds.technology),
    "tissue": ds.tissue,
    "tissue_ontology_term_id": ds.tissue_id,
  }
  # a value the catalog does not have is NA
  return {key: value for key, value in values.items() if isinstance(value, (str, list))}


def make_metadata(catalog):
  """The metadata arguments: those that were passed, the others from the catalog."""
  metadata = {key: par.get(key) if par.get(key) is not None else catalog.get(key) for key in METADATA}
  absent = [key for key in REQUIRED if metadata[key] is None]
  if absent:
    raise ValueError(
      f"The catalog of spatialdata-db has no {', '.join(absent)} for dataset {par['uid']}, "
      f"pass {', '.join('--' + key for key in absent)}"
    )
  return metadata


def read_annotations(path):
  """The annotations by cell id, as text; empty values and NA are missing. As in the tenx_xenium loader."""
  with open(path, "rb") as f:
    compression = "gzip" if f.read(2) == b"\x1f\x8b" else None
  annotations = pd.read_csv(path, dtype=str, keep_default_na=False, compression=compression)
  annotations = annotations.mask(annotations.apply(lambda column: column.str.strip().str.lower().isin(MISSING)))
  cell_id = par.get("cell_id_column") or CELL_ID
  absent = [column for column in [cell_id, *label_columns()] if column not in annotations]
  if absent:
    raise ValueError(f"The annotations file has no column {absent}; it has {list(annotations.columns)}")
  if annotations[cell_id].isna().any() or annotations[cell_id].duplicated().any():
    raise ValueError(f"The annotations file has rows without a '{cell_id}', or with one that occurs more than once")
  return annotations.set_index(cell_id, drop=False)


def add_annotations(table, annotations):
  """Copy the annotations to `obs`, missing for the cells that have none."""
  unknown = sorted(set(annotations.index) - set(table.obs_names))
  if unknown:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(unknown), 'annotated cell')} not in the data: {unknown[:5]}"
    )
  obs_columns = par.get("obs_columns") or []
  replaced = [column for column in obs_columns if column == CELL_TYPE or column in table.obs]
  if replaced:
    raise ValueError(f"--obs_columns {replaced} would replace columns the loader writes")

  joined = annotations.reindex(table.obs_names).astype(object)
  cell_types = joined[par["cell_type_column"]]
  cell_types = cell_types.mask(cell_types.isin(par.get("cell_type_missing") or []))
  table.obs[CELL_TYPE] = pd.Categorical(cell_types)
  for column in obs_columns:
    table.obs[column] = pd.Categorical(joined[column])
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


def make_table(sdata, name, metadata, annotations):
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

  spatialdata_utils.add_obs_constants(table, metadata)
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


def make_sources(sdata, ds):
  """The source of each item of `sdata`, and the description of that source: the cell types are from people, the
  rest from the vendor, described by the arguments or by the same sentence for all items."""
  sentence = f"As stored in spatialdata-db dataset {ds.uid} ({ds.card_url})"
  if isinstance(ds.onboard_version, str):
    sentence += f", from the output of Xenium Onboard Analysis {ds.onboard_version}"
  sentence += f". Its catalog records the segmentation source '{ds.segmentation_source}'."
  sources = {}
  for item in present_items(spatialdata_utils.inventory(sdata)):
    description = par.get(source_attrs(item)[1])
    sources[item] = ("vendor", sentence if description is None else description)
  if CELL_TYPE in sources:
    sources[CELL_TYPE] = ("author", par["cell_type_source_description"])
  return sources


check_arguments()

# first, so that a mistake in the annotations file fails before the download
annotations = None
if par.get("input_annotations") is not None:
  print(f">> Reading the annotations in '{par['input_annotations']}'", flush=True)
  annotations = read_annotations(par["input_annotations"])

import sddb

cat = sddb.Catalog()
ds = cat.dataset(par["uid"])
print(f">> spatialdata-db dataset {ds.uid}: {ds.title} ({ds.technology}, {ds.size_bytes / 1e6:.0f} MB)", flush=True)
if ds.technology != TECHNOLOGY:
  raise ValueError(f"Dataset {ds.uid} is '{ds.technology}', this loader only knows '{TECHNOLOGY}'")
# a loader says where a segmentation comes from, and this one says 'vendor'
if ds.segmentation_source != "vendor":
  raise ValueError(f"Dataset {ds.uid} has segmentation source '{ds.segmentation_source}', this loader only takes 'vendor'")
metadata = make_metadata(from_catalog(cat, ds))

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
table = make_table(sdata, ds.default_table or TABLE, metadata, annotations)
for name in list(sdata.tables):
  del sdata.tables[name]
sdata.tables[TABLE] = table

if "transcripts" in sdata.points and CELL_ID in sdata.points["transcripts"].columns:
  print(">> Making the transcripts", flush=True)
  sdata.points["transcripts"] = make_transcripts(sdata.points["transcripts"], table)

# the physical scale of global is left out: the catalog only has it for some datasets
sdata.attrs = spatialdata_utils.dataset_attrs(metadata, make_sources(sdata, ds))

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, par["output"])

# after writing, so that a store that is refused can be looked at
spatialdata_utils.check_store(sd.read_zarr(par["output"]), f"'{par['output']}' is not a valid dataset:")
print(">> Done", flush=True)
