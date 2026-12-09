
import sys
import argparse
from pathlib import Path

import spatialdata as sd
from scipy import sparse

# Import our independent validation functions
## VIASH START

par = None

meta = {
    "resources_dir": str(
        Path(__file__).resolve().parents[3] / "utils"
    )
}

## VIASH END

sys.path.insert(0, meta["resources_dir"])

import mibi_utils
import spatialdata_utils as op


# 1. Standardize spatial element names
def standardize_elements(sdata):

    prefix = "2022-09-12T10-33-35_BMS_Pt3_S2_R1_tile5x5"

    image_name = prefix + "_image"
    label_name = prefix + "_whole_cell_labels"

    sdata.images["image"] = sdata.images.pop(image_name)

    sdata.labels["cell_labels"] = sdata.labels.pop(label_name)

    if "cell_boundaries_for_vitessce" in sdata.shapes:
        del sdata.shapes["cell_boundaries_for_vitessce"]

    op.to_global(sdata)

    print("Spatial elements standardized.")


# 2. Prepare protein intensity measurements
def prepare_table(sdata):

    table = sdata.tables["table"]

    matrix = sparse.csr_matrix(
        table.layers["csc_counts"],
        copy=True
    )

    for name in list(table.layers.keys()):
        if name is not None:
            del table.layers[name]

    table.X = None

    table.layers["intensities"] = matrix

    table.var["feature_name"] = table.var["marker_name"]
    table.var["feature_id"] = table.var_names.astype(str)

    print("Protein intensity table prepared.")

    return table


# 3. Add biological metadata
def add_metadata(table):

    metadata = {
        "organism": "human",
        "organism_ontology_term_id": "NCBITaxon:9606",
        "assay": "MIBI-TOF",
        "assay_ontology_term_id": "EFO:0023000",
        "tissue": "pancreas",
        "tissue_ontology_term_id": "UBERON:0001264"
    }

    op.add_obs_constants(table, metadata)

    print("Biological metadata added.")


# 4. Calculate spatial coordinates
def add_coordinates(sdata, table):

    centroids = sd.get_centroids(
        sdata.shapes["cell_boundaries"],
        coordinate_system="global"
    ).compute()

    cell_ids = table.obs["cell_id"].astype(
        centroids.index.dtype
    )

    table.obsm["spatial"] = centroids.loc[
        cell_ids, ["x", "y"]
    ].to_numpy(dtype=float)

    print("Spatial coordinates added.")


# 5. Run our validation functions
def validate_dataset(sdata):

    table = sdata.tables["table"]

    mibi_utils.validate_intensities(table)

    mibi_utils.validate_spatial_elements(sdata)

    mibi_utils.validate_coordinates(table)

    mibi_utils.validate_cell_alignment(sdata)

    print("All MIBI-specific validation checks passed.")


# 6. Combine all conversion steps
def convert(sdata):

    standardize_elements(sdata)

    table = prepare_table(sdata)

    add_metadata(table)

    add_coordinates(sdata, table)

    mibi_utils.add_mibi_provenance(sdata)

    validate_dataset(sdata)

    return sdata


# 7. Execute the loader
if __name__ == "__main__":

    if par is None:
        parser = argparse.ArgumentParser()

        parser.add_argument("--input", required=True)
        parser.add_argument("--output", required=True)

        par = vars(parser.parse_args())

    if Path(par["output"]).exists():
        raise FileExistsError("Output already exists.")

    print("Loading original MIBI dataset...")

    sdata = sd.read_zarr(par["input"])

    sdata = convert(sdata)

    op.write(sdata, par["output"])

    print("Converted dataset saved to:", par["output"])