import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/spatialdata_db/spatialdata_db",
  "config": "target/executable/loaders/spatial/spatialdata_db/.config.vsh.yaml",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])
# a real Xenium dataset, for its metadata in the catalog: reading the catalog needs no login, downloading a store does.
# It is human, so the access to its data has to be passed.
UID = "NHyd5DFysygNrkdu0000"
CONTROLS = 8
CELL_TYPES = [
  "--cell_type_source", "author", "--cell_type_method", "manual",
  "--cell_type_source_description", "Made up for this test.",
]


def sddb_like_store(path):
  """A synthetic store as spatialdata-db has a Xenium dataset: a table called `table`, the element names of the
  reader, counts in X, no dataset metadata."""
  sdata = spatialdata_test_data.imaging()
  sdata.attrs = {}
  sdata.images["morphology_focus"] = sdata.images.pop("image")
  sdata.shapes["not_in_the_spec"] = sdata.shapes["cell_boundaries"]

  table = sdata.tables.pop("table_rna")
  table.X = table.layers.pop("counts").astype(np.float32)
  types = ["Gene Expression"] * (table.n_vars - CONTROLS) + ["Negative Control Probe"] * CONTROLS
  table.var = pd.DataFrame({"gene_ids": table.var_names, "feature_types": types}, index=table.var["feature_name"].to_numpy())
  table.obs = table.obs[["region", "instance_id"]].assign(cell_id=table.obs_names)
  sdata.tables["table"] = table

  points = sdata.points["transcripts"]
  df = points.compute()
  df["cell_id"] = df["cell_id"].fillna("UNASSIGNED")
  sdata.points["transcripts"] = spatialdata_utils.replace_points(points, df)
  sdata.write(path)
  return table.obs_names, table.n_vars


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def read_valid(output):
  """The output, after the checks that every dataset has to pass."""
  with open(meta["config"]) as f:
    config = yaml.safe_load(f)
  arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
  check_format({**arg, "clean_name": "output", "value": str(output)})
  sdata = sd.read_zarr(output)
  spatialdata_utils.check_store(sdata, "The output is not a valid dataset:")
  return sdata


store = temp_dir / "sddb.zarr"
cell_ids, n_vars = sddb_like_store(store)
annotations = temp_dir / "annotations.csv"
# all but five cells have a row, and every third row has no cell type
cell_types = np.resize(["T cell", "B cell", "NA"], len(cell_ids) - 5)
pd.DataFrame({"cell_id": cell_ids[:-5], "final_CT": cell_types}).to_csv(annotations, index=False)

print(">> With annotations and their source: cell types are ground truth", flush=True)
output = temp_dir / "raw.spatialdata.zarr"
result = run(
  "--uid", UID, "--input", store, "--output", output, "--dataset_data_access", "open",
  "--input_annotations", annotations, "--cell_type_column", "final_CT", *CELL_TYPES,
  "--dataset_summary", "A summary that was passed.",
)
assert result.returncode == 0, result.stdout + result.stderr
sdata = read_valid(output)

names = {name for kind in spatialdata_test_data.element_names(sdata).values() for name in kind}
assert names == {"image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries", "table_rna"}, names
table = sdata.tables["table_rna"]
assert table.n_vars == n_vars - CONTROLS and list(table.layers) == ["counts"] and table.layers["counts"].dtype == np.int32
assert table.obs["cell_type"].notna().sum() == (cell_types != "NA").sum(), table.obs["cell_type"].value_counts(dropna=False)
attrs = sdata.attrs
assert attrs["default_table"] == "table_rna" and attrs["observation_unit"] == "cell", attrs
assert attrs["cell_type_source"] == "author" and attrs["ground_truth_level"] == "moderate", attrs
# what nobody audited is from a third party, by an unknown method
assert attrs["cell_segmentation_source"] == "third_party" and attrs["cell_segmentation_method"] == "unknown", attrs
assert attrs["counts_source"] == "third_party" and "placeholder" in attrs["counts_source_description"], attrs
assert attrs["dataset_license"] == "NOASSERTION" and attrs["dataset_data_access"] == "open", attrs
# from the catalog, and passed
assert attrs["dataset_id"] == f"spatialdata_db/{UID}" and attrs["dataset_summary"] == "A summary that was passed."
assert table.obs["organism_ontology_term_id"].unique().tolist() == ["NCBITaxon:9606"]
cell_id = sdata.points["transcripts"]["cell_id"].compute()
assert cell_id.isna().any() and set(cell_id.dropna()) <= set(table.obs_names)

print(">> Without annotations: a valid dataset without ground truth", flush=True)
plain = temp_dir / "plain.spatialdata.zarr"
result = run("--uid", UID, "--input", store, "--output", plain, "--dataset_data_access", "open")
assert result.returncode == 0, result.stdout + result.stderr
attrs = read_valid(plain).attrs
assert attrs["ground_truth_level"] == "none" and "cell_type_source" not in attrs, attrs

print(">> A source that is passed replaces the placeholder", flush=True)
audited = temp_dir / "audited.spatialdata.zarr"
result = run(
  "--uid", UID, "--input", store, "--output", audited, "--dataset_data_access", "open",
  "--cell_segmentation_source", "author", "--cell_segmentation_method", "both",
  "--cell_segmentation_source_description", "Made up for this test.",
)
assert result.returncode == 0, result.stdout + result.stderr
attrs = read_valid(audited).attrs
assert attrs["cell_segmentation_source"] == "author" and attrs["ground_truth_level"] == "moderate", attrs
assert attrs["nucleus_segmentation_source"] == "third_party", attrs

print(">> Arguments that are refused before anything is read", flush=True)
refused = temp_dir / "refused.spatialdata.zarr"
for args, message in [
  # a human dataset needs its data access
  ([], "--dataset_data_access"),
  # an annotations file needs who made the cell types
  (["--dataset_data_access", "open", "--input_annotations", annotations, "--cell_type_column", "final_CT"], "--cell_type_source"),
  (["--dataset_data_access", "open", "--cell_type_column", "final_CT"], "--input_annotations"),
]:
  result = run("--uid", UID, "--input", store, "--output", refused, *args)
  assert result.returncode != 0 and message in result.stderr, result.stdout + result.stderr
  assert not refused.exists()

print(">> All tests passed", flush=True)
