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
# a real Xenium dataset, for its metadata in the catalog: reading the catalog needs no login, downloading a store does
UID = "NHyd5DFysygNrkdu0000"
CONTROLS = 8


def sddb_like_store(path):
  """A synthetic store as spatialdata-db has a Xenium dataset: names of the reader, counts in X, no ground truth."""
  sdata = spatialdata_test_data.imaging()
  sdata.attrs = {}
  sdata.images["morphology_focus"] = sdata.images.pop("image")
  sdata.shapes["not_in_the_spec"] = sdata.shapes["cell_boundaries"]

  table = sdata.tables["table"]
  table.X = table.layers.pop("counts").astype(np.float32)
  types = ["Gene Expression"] * (table.n_vars - CONTROLS) + ["Negative Control Probe"] * CONTROLS
  table.var = pd.DataFrame({"gene_ids": table.var_names, "feature_types": types}, index=table.var["feature_name"].to_numpy())
  table.obs = table.obs[["region", "instance_id"]].assign(cell_id=table.obs_names)

  points = sdata.points["transcripts"]
  df = points.compute()
  df["cell_id"] = df["cell_id"].fillna("UNASSIGNED")
  sdata.points["transcripts"] = spatialdata_utils.replace_points(points, df)
  sdata.write(path)
  return table.obs_names


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


store = temp_dir / "sddb.zarr"
cell_ids = sddb_like_store(store)
annotations = temp_dir / "annotations.csv"
# all but five cells have a row, and every third row has no cell type
cell_types = np.resize(["T cell", "B cell", "NA"], len(cell_ids) - 5)
pd.DataFrame({"cell_id": cell_ids[:-5], "final_CT": cell_types}).to_csv(annotations, index=False)

print(">> With annotations: a valid dataset", flush=True)
output = temp_dir / "raw.spatialdata.zarr"
result = run(
  "--uid", UID, "--input", store, "--output", output, "--input_annotations", annotations,
  "--cell_type_column", "final_CT", "--cell_type_source_description", "Made up for this test.",
  "--dataset_summary", "A summary that was passed.",
)
assert result.returncode == 0, result.stdout + result.stderr

with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})
sdata = sd.read_zarr(output)
spatialdata_utils.check_store(sdata, "The output is not a valid dataset:")

names = {name for kind in spatialdata_test_data.element_names(sdata).values() for name in kind}
assert names == {"image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries", "table"}, names
table = sdata.tables["table"]
assert table.n_vars == 248 - CONTROLS and list(table.layers) == ["counts"] and table.layers["counts"].dtype == np.int32
assert table.obs["cell_type"].notna().sum() == (cell_types != "NA").sum(), table.obs["cell_type"].value_counts(dropna=False)
assert sdata.attrs["cell_type_source"] == "author" and sdata.attrs["cell_segmentation_source"] == "vendor"
# from the catalog, and passed
assert sdata.attrs["dataset_id"] == f"spatialdata_db/{UID}" and sdata.attrs["dataset_summary"] == "A summary that was passed."
assert table.obs["organism_ontology_term_id"].unique().tolist() == ["NCBITaxon:9606"]
cell_id = sdata.points["transcripts"]["cell_id"].compute()
assert cell_id.isna().any() and set(cell_id.dropna()) <= set(table.obs_names)

print(">> Without annotations: written, then refused", flush=True)
refused = temp_dir / "refused.spatialdata.zarr"
result = run("--uid", UID, "--input", store, "--output", refused)
assert result.returncode != 0 and "no ground truth" in result.stderr, result.stdout + result.stderr
assert refused.exists()

print(">> All tests passed", flush=True)
