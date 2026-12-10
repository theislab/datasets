import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format

## VIASH START
meta = {
    "executable": "target/executable/loaders/spatial/mibi/mibi",
    "config": "target/executable/loaders/spatial/mibi/.config.vsh.yaml",
    "resources_dir": "src/utils",
    "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# the MIBI pancreas dataset, for its metadata in the catalog: reading the catalog needs no login.
# It is human, so the access to its data has to be passed.
UID = "YeTYlDozrUtWkCmu0000"
PREFIX = "2022-09-12T10-33-35_BMS_Pt3_S2_R1_tile5x5"


def mibi_like_store(path):
    """A synthetic store as spatialdata-db has a MIBI dataset: element names that start with the name of the
    scan, a second set of outlines, a table called `table` with intensities in `csc_counts`."""
    sdata = spatialdata_test_data.imaging()
    sdata.attrs = {}
    sdata.images[PREFIX + "_image"] = sdata.images.pop("image")
    sdata.labels[PREFIX + "_whole_cell_labels"] = sdata.labels.pop("cell_labels")
    sdata.labels[PREFIX + "_nuclear_labels"] = sdata.labels.pop("nucleus_labels")
    sdata.shapes["cell_boundaries_for_vitessce"] = sdata.shapes["cell_boundaries"]
    del sdata.points["transcripts"]

    table = sdata.tables.pop("table_rna")
    table.layers["csc_counts"] = (table.layers.pop("counts") * 0.37).astype(np.float32)
    table.X = None
    table.var = table.var[[]].assign(marker_name=[f"Marker{i}" for i in range(table.n_vars)])
    table.obs = table.obs[["region", "instance_id"]].assign(cell_id=table.obs_names)
    sdata.tables["table"] = table
    sdata.write(path)
    return table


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


def check_converted(original_table, converted):
    """What the loader promises, whatever the dataset."""
    converted_table = converted.tables["table_prot"]

    # Test spatial elements
    assert "image" in converted.images
    assert "cell_labels" in converted.labels
    assert "cell_boundaries" in converted.shapes
    assert list(converted.tables) == ["table_prot"]

    # Test protein intensity layer
    assert list(converted_table.layers) == ["counts"]
    assert converted_table.layers["counts"].dtype == np.float64

    # Test preservation of measurements
    np.testing.assert_array_equal(
        original_table.layers["csc_counts"].toarray(),
        converted_table.layers["counts"].toarray().astype(original_table.layers["csc_counts"].dtype)
    )

    # Test cell and marker order
    assert original_table.obs_names.equals(converted_table.obs_names)
    assert original_table.var_names.equals(converted_table.var_names)

    # Test spatial coordinates
    assert converted_table.obsm["spatial"].shape == (converted_table.n_obs, 2)

    # Test the dataset metadata
    attrs = converted.attrs
    assert attrs["default_table"] == "table_prot" and attrs["observation_unit"] == "cell", attrs
    assert attrs["dataset_id"] == f"spatialdata_db/{UID}", attrs
    assert attrs["dataset_gene_annotation"] == "not_applicable", attrs
    assert converted_table.obs["assay_ontology_term_id"].unique().tolist() == ["EFO:0023000"]


print(">> A synthetic store: a valid dataset without ground truth", flush=True)
store = temp_dir / "mibi.zarr"
original_table = mibi_like_store(store)
output = temp_dir / "raw.spatialdata.zarr"
result = run("--uid", UID, "--input", store, "--output", output, "--dataset_data_access", "open")
assert result.returncode == 0, result.stdout + result.stderr
converted = read_valid(output)
check_converted(original_table, converted)
names = {name for kind in spatialdata_test_data.element_names(converted).values() for name in kind}
assert names == {"image", "cell_labels", "nucleus_labels", "cell_boundaries", "table_prot"}, names
attrs = converted.attrs
# what nobody audited is from a third party, by an unknown method
assert attrs["cell_segmentation_source"] == "third_party" and attrs["cell_segmentation_method"] == "unknown", attrs
assert attrs["counts_source"] == "third_party" and attrs["ground_truth_level"] == "none", attrs

print(">> The segmentation of an audit: ground truth", flush=True)
audited = temp_dir / "audited.spatialdata.zarr"
result = run(
    "--uid", UID, "--input", store, "--output", audited, "--dataset_data_access", "open",
    "--cell_segmentation_source", "author", "--cell_segmentation_method", "both",
    "--cell_segmentation_source_description", "Made up for this test.",
)
assert result.returncode == 0, result.stdout + result.stderr
assert read_valid(audited).attrs["ground_truth_level"] == "moderate"

print(">> A human dataset needs its data access", flush=True)
refused = temp_dir / "refused.spatialdata.zarr"
result = run("--uid", UID, "--input", store, "--output", refused)
assert result.returncode != 0 and "--dataset_data_access" in result.stderr, result.stdout + result.stderr
assert not refused.exists()

# the real dataset, when it is on disk: export MIBI_INPUT=/path/to/original.zarr
if os.environ.get("MIBI_INPUT"):
    print(">> The MIBI pancreas dataset", flush=True)
    input_path = Path(os.environ["MIBI_INPUT"]).resolve()
    real = temp_dir / "real.spatialdata.zarr"
    result = run("--uid", UID, "--input", input_path, "--output", real, "--dataset_data_access", "open")
    assert result.returncode == 0, result.stdout + result.stderr
    converted = read_valid(real)
    check_converted(sd.read_zarr(input_path).tables["table"], converted)
    assert converted.tables["table_prot"].shape == (29712, 27)

print("All automated MIBI tests passed.")
