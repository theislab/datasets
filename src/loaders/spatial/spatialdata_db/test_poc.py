"""Offline test of `convert` on a synthetic store laid out like a spatialdata-db Xenium store.

Run from the root of the repository:  python src/loaders/spatial/spatialdata_db/test_poc.py
"""

import sys
import tempfile

import spatialdata as sd

UTILS = sys.argv[1] if len(sys.argv) > 1 else "src/utils"
sys.argv = [sys.argv[0], "unused", "unused", UTILS]
sys.path.append(__file__.rsplit("/", 1)[0])
import script  # noqa: E402
import spatialdata_test_data  # noqa: E402  (OpenProblems' synthetic stores)
import spatialdata_utils as op  # noqa: E402

PAR = {**spatialdata_test_data.PAR, "assay": "10x Xenium", "assay_ontology_term_id": "EFO:0022615"}


def sddb_like():
  """OpenProblems' synthetic Xenium store, undone to what spatialdata-db stores look like."""
  sdata = spatialdata_test_data.imaging()
  sdata.images["morphology_mip"] = sdata.images.pop("image")
  sdata.shapes["extra_for_vitessce"] = sdata.shapes["cell_boundaries"].copy()
  table = sdata.tables["table"]
  table.X = table.layers.pop("counts")
  del table.obsm["spatial"], table.obs["organism"], table.obs["assay_ontology_term_id"]
  table.obs["author_label"] = table.obs.pop("cell_type")
  del table.obs["cell_type_ontology_term_id"]
  sdata.attrs = {}
  return sdata


# vendor segmentation, no annotations: converts, but OpenProblems refuses it for lack of ground truth
sdata = sddb_like()
problems = script.convert(sdata, PAR, segmentation_source="vendor")
assert len(problems) == 1 and "no ground truth" in problems[0], problems
print("vendor only        ->", problems[0][:60], "...")

# with the authors' cell types it passes, also after a round trip to disk
sdata = sddb_like()
problems = script.convert(sdata, PAR, segmentation_source="vendor", cell_type_column="author_label")
assert problems == [], problems
with tempfile.TemporaryDirectory() as tmp:
  op.write(sdata, f"{tmp}/raw.spatialdata.zarr")
  back = sd.read_zarr(f"{tmp}/raw.spatialdata.zarr")
  op.check_store(back, "round trip:")
  table = back.tables["table"]
  assert set(back.images) == {"image"} and "extra_for_vitessce" not in back.shapes
  assert "counts" in table.layers and table.obsm["spatial"].shape == (table.n_obs, 2)
  # the centroids we computed are the ones OpenProblems' own synthetic store has
  expected = spatialdata_test_data.imaging().tables["table"].obsm["spatial"]
  assert abs(table.obsm["spatial"] - expected).max() < 1, abs(table.obsm["spatial"] - expected).max()
print("with author labels -> passes OpenProblems' check_store, obsm['spatial'] matches")
