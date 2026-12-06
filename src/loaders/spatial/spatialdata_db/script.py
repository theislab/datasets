"""PoC: one spatialdata-db dataset -> OpenProblems "Raw spatial dataset" (raw.spatialdata.zarr).

Scope: Xenium-like stores, whose element names already match the OpenProblems format
(src/api/file_spatial_raw.yaml in openproblems-bio/datasets). Everything else is reported, not solved.

Not a Viash component yet (no config.vsh.yaml). Run from the root of the repository, see README.md:
  python src/loaders/spatial/spatialdata_db/script.py <uid> <output.zarr>
"""

import sys

import sddb
import spatialdata as sd
from spatialdata.models import TableModel

## VIASH START
par = {
  "uid": sys.argv[1] if len(sys.argv) > 1 else "NHyd5DFysygNrkdu0000",  # smallest Xenium store (3 MB)
  "output": sys.argv[2] if len(sys.argv) > 2 else "raw.spatialdata.zarr",
  "cell_type_column": None,  # obs column with the authors' cell types, if the table has one
}
meta = {"resources_dir": sys.argv[3] if len(sys.argv) > 3 else "src/utils"}
## VIASH END

# the helpers of openproblems-bio/datasets: format constants, ground-truth check, writer
sys.path.append(meta["resources_dir"])
import spatialdata_utils as op
from spatial_ground_truth import IMAGES, LABELS, POINTS, SHAPES, TABLE, check, present_items

OP_ELEMENTS = {*IMAGES, *LABELS, *POINTS, *SHAPES}
# spatialdata-db name -> OpenProblems name; the other Xenium elements are already named the same
RENAME = {"morphology_mip": "image", "morphology_focus": "image"}
# spatialdata-db `segmentation_source` -> OpenProblems source. "spatialdata-db" (Cellpose) has no counterpart.
SEGMENTATION_SOURCE = {"depositor": "author", "vendor": "vendor"}


def metadata(cat, ds):
  """The loader arguments of OpenProblems (dataset_* and ontology terms), filled from the catalog row."""
  efo = {tech["id"]: tech.get("efo_id") for tech in cat.technologies()["technologies"]}
  par = {
    "dataset_id": f"spatialdata_db/{ds.uid}",
    "dataset_name": ds.title,
    "dataset_url": ds.dataset_url,
    "dataset_reference": [ds.doi] if ds.doi else None,  # TODO OpenProblems wants bibtex, this is a DOI
    "dataset_summary": ds.title,  # TODO the catalog has no summary or description
    "dataset_description": f"{ds.title} ({ds.study_id}), from spatialdata-db dataset {ds.uid}.",
    "organism": ds.organism,
    "organism_ontology_term_id": ds.organism_id,
    "assay": ds.assay,
    "assay_ontology_term_id": efo.get(ds.technology),
    "tissue": ds.tissue,
    "tissue_ontology_term_id": ds.tissue_id,
  }
  # OpenProblems requires these three; the catalog lacks one of them for about 7% of the datasets
  missing = [key for key in ("organism_ontology_term_id", "assay_ontology_term_id", "tissue_ontology_term_id") if not isinstance(par[key], str)]
  if missing:
    raise ValueError(f"The spatialdata-db catalog has no {', '.join(missing)} for dataset {ds.uid} ({ds.organism}, {ds.tissue}, {ds.technology})")
  return par


def convert(sdata, par, table_name="table", segmentation_source=None, cell_type_column=None):
  """Reshape `sdata` in place into the OpenProblems raw spatial format. Returns the problems `check` finds."""
  # 1. elements: rename, and drop what the format does not know
  for kind in [sdata.images, sdata.labels, sdata.points, sdata.shapes]:
    for name in list(kind):
      target = RENAME.get(name, name)
      if target not in OP_ELEMENTS or (target != name and target in kind):
        print(f">> Dropping element '{name}'")
        del kind[name]
      elif target != name:
        kind[target] = kind.pop(name)
  op.to_global(sdata)  # fails when an element has several coordinate systems (Visium stores do)

  # 2. table: one table named `table`, raw counts in a layer, the metadata OpenProblems requires
  table = sdata.tables[table_name]
  for name in list(sdata.tables):
    del sdata.tables[name]
  if "counts" not in table.layers:
    table.layers["counts"] = table.X  # TODO assumes X holds the raw counts
  if "feature_name" not in table.var:
    table.var["feature_name"] = table.var_names
  op.add_obs_constants(table, par)
  if cell_type_column:
    table.obs["cell_type"] = table.obs[cell_type_column].astype("category")

  # obsm['spatial'] in `global`: the centroids of the element (shapes or labels) that the table annotates
  keys = table.uns[TableModel.ATTRS_KEY]
  region = keys["region"] if isinstance(keys["region"], str) else keys["region"][0]
  centroids = sd.get_centroids(sdata[region], coordinate_system="global").compute()
  instances = table.obs[keys["instance_key"]].astype(centroids.index.dtype)
  table.obsm["spatial"] = centroids.loc[instances, ["x", "y"]].to_numpy()
  sdata.tables[TABLE] = table

  # 3. attrs: the dataset metadata, and for every item the dataset has, where it comes from
  segmentation = SEGMENTATION_SOURCE.get(segmentation_source)
  note = f"As stored in spatialdata-db; its catalog says segmentation_source='{segmentation_source}'."  # TODO curate
  source = {
    "nucleus_segmentation": segmentation,
    "cell_segmentation": segmentation,
    "transcript_assignment": segmentation,
    "cell_type": "author",
    "spatial_domain": "author",
  }
  items = present_items(op.inventory(sdata))
  # TODO "vendor" for the image, transcripts, positions and counts is an assumption, the catalog does not say
  sdata.attrs = op.dataset_attrs(par, {item: (source.get(item, "vendor"), note) for item in items})

  return check(op.inventory(sdata))


if __name__ == "__main__":
  cat = sddb.Catalog()
  ds = cat.dataset(par["uid"])
  print(f">> Fetching {ds.uid} ({ds.technology}, {ds.size_bytes / 1e6:.0f} MB)", flush=True)
  sdata = ds.to_sdata()

  problems = convert(
    sdata,
    metadata(cat, ds),
    table_name=ds.default_table or "table",
    segmentation_source=ds.segmentation_source,
    cell_type_column=par["cell_type_column"],
  )
  op.write(sdata, par["output"])
  print(f">> Wrote {par['output']}")
  print(sdata)
  # are there author annotations (cell types, domains) to use as ground truth?
  print(">> obs columns:", list(sdata.tables[TABLE].obs.columns))

  # the PoC reports instead of failing; the real loader calls op.check_store, which raises
  print(f">> {len(problems)} problems for OpenProblems:")
  for problem in problems:
    print(f"   - {problem}")
