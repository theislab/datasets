import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import spatialdata as sd

## VIASH START
meta = {}
## VIASH END

input_path = Path(os.environ["MIBI_INPUT"]).resolve()

with tempfile.TemporaryDirectory() as tmpdir:

    output_path = Path(tmpdir) / "test_mibi.zarr"

    # Run the loader
    subprocess.run(
        [
            meta["executable"],
            "--input", str(input_path),
            "--output", str(output_path)
        ],
        check=True
    )

    # Read the original and converted datasets
    original = sd.read_zarr(input_path)
    converted = sd.read_zarr(output_path)

    original_table = original.tables["table"]
    converted_table = converted.tables["table"]

    # Test spatial elements
    assert "image" in converted.images
    assert "cell_labels" in converted.labels
    assert "cell_boundaries" in converted.shapes
    assert "table" in converted.tables

    # Test dimensions
    assert converted_table.shape == (29712, 27)

    # Test protein intensity layer
    assert "intensities" in converted_table.layers
    assert "counts" not in converted_table.layers

    # Test preservation of measurements
    np.testing.assert_array_equal(
        original_table.layers["csc_counts"].toarray(),
        converted_table.layers["intensities"].toarray()
    )

    # Test cell and marker order
    assert original_table.obs_names.equals(
        converted_table.obs_names
    )

    assert original_table.var_names.equals(
        converted_table.var_names
    )

    # Test spatial coordinates
    assert converted_table.obsm["spatial"].shape == (29712, 2)

    # Test provenance
    assert "mibi_loader_provenance" in converted.attrs

    print("All automated MIBI tests passed.")