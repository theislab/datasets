import sys
from pathlib import Path

import numpy as np
import spatialdata as sd
from scipy import sparse

## VIASH START
# without viash, from the root of the repository:
#   python src/loaders/spatial/mibi/script.py <uid> <output> [<store on disk>]

par = {
    "uid": sys.argv[1] if len(sys.argv) > 1 else "YeTYlDozrUtWkCmu0000",
    "output": sys.argv[2] if len(sys.argv) > 2 else "raw.spatialdata.zarr",
    "input": sys.argv[3] if len(sys.argv) > 3 else None,
    # the catalog cannot say this for a human dataset
    "dataset_data_access": "open",
}

meta = {
    "resources_dir": str(Path(__file__).resolve().parents[3] / "utils")
}

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "spatialdata_db"))

## VIASH END

sys.path.insert(0, meta["resources_dir"])

import dataset_metadata
import mibi_utils
import sddb_arguments
import spatialdata_utils as op
from dataset_metadata import NOT_APPLICABLE
from mibi_utils import LAYER, TABLE
from spatial_ground_truth import ITEMS, present_items

TECHNOLOGY = "ionpath_mibiscope"

# the table of a store of spatialdata-db, when its catalog does not name one
SOURCE_TABLE = "table"

# end of the name of an element in spatialdata-db -> its name in the spec
IMAGES = {"_image": "image"}
LABELS = {"_whole_cell_labels": "cell_labels", "_nuclear_labels": "nucleus_labels"}
SHAPES = {"cell_boundaries": "cell_boundaries"}


# 1. Standardize spatial element names
def standardize_elements(sdata):

    for elements, names in [(sdata.images, IMAGES), (sdata.labels, LABELS), (sdata.shapes, SHAPES)]:

        for name in list(elements):

            targets = [target for end, target in names.items() if name.endswith(end)]

            if not targets:
                print(f"Dropping element '{name}'.")
                del elements[name]

            elif targets[0] != name:
                if targets[0] in elements:
                    raise ValueError(f"Several elements would be '{targets[0]}', such as '{name}'.")
                elements[targets[0]] = elements.pop(name)

    op.to_global(sdata)

    print("Spatial elements standardized.")


# 2. Prepare protein intensity measurements
def prepare_table(sdata, name):

    table = sdata.tables[name]

    # the intensities as spatialdata-db stores them, unchanged
    matrix = sparse.csr_matrix(
        table.layers["csc_counts"] if "csc_counts" in table.layers else table.X,
        dtype=np.float64
    )

    for layer in list(table.layers.keys()):
        del table.layers[layer]

    table.X = None

    table.layers[LAYER] = matrix

    if "marker_name" in table.var:
        table.var["feature_name"] = table.var["marker_name"].astype(str)
    else:
        table.var["feature_name"] = table.var_names.astype(str)

    table.var["feature_id"] = table.var_names.astype(str)

    print("Protein intensity table prepared.")

    return table


# 3. Add biological metadata
def add_metadata(table, arguments):

    op.add_obs_constants(table, arguments)

    print("Biological metadata added.")


# 4. Calculate spatial coordinates
def add_coordinates(sdata, table):

    boundaries = sdata.shapes["cell_boundaries"]

    centroids = sd.get_centroids(
        boundaries,
        coordinate_system="global"
    ).compute()

    table.obs["cell_id"] = table.obs["cell_id"].astype(
        boundaries.index.dtype
    )

    table.obsm["spatial"] = centroids.loc[
        table.obs["cell_id"], ["x", "y"]
    ].to_numpy(dtype=float)

    print("Spatial coordinates added.")

    # the table annotates the outlines, by the cell id, whatever element it annotated in spatialdata-db
    table.uns.pop("spatialdata_attrs", None)

    return op.annotate(table, "cell_boundaries", instance_key="cell_id")


# 5. Run our validation functions
def validate_dataset(sdata):

    table = sdata.tables[TABLE]

    mibi_utils.validate_intensities(table)

    mibi_utils.validate_spatial_elements(sdata)

    mibi_utils.validate_coordinates(table)

    mibi_utils.validate_cell_alignment(sdata)

    print("All MIBI-specific validation checks passed.")


# 6. Combine all conversion steps
def convert(sdata, name, arguments, ds):

    standardize_elements(sdata)

    table = prepare_table(sdata, name)

    add_metadata(table, arguments)

    table = add_coordinates(sdata, table)

    for other in list(sdata.tables):
        del sdata.tables[other]

    sdata.tables[TABLE] = table

    validate_dataset(sdata)

    # who made the items that the dataset has, unless that was passed
    sdata.attrs = {}
    present = present_items(op.inventory(sdata))
    op.set_dataset_attrs(sdata, sddb_arguments.not_audited(present, ITEMS, ds) | arguments)

    return sdata


# 7. Execute the loader
if __name__ == "__main__":

    import sddb

    cat = sddb.Catalog()
    ds = cat.dataset(par["uid"])

    print(f"spatialdata-db dataset {ds.uid}: {ds.title} ({ds.technology})")

    if ds.technology != TECHNOLOGY:
        raise ValueError(f"Dataset {ds.uid} is '{ds.technology}', this loader only knows '{TECHNOLOGY}'.")

    # the metadata: from the catalog, not known, or passed. The features are proteins, not genes.
    catalog = sddb_arguments.from_catalog(cat, ds)
    arguments = (
        catalog
        | sddb_arguments.not_known(catalog, gene_annotation=NOT_APPLICABLE)
        | sddb_arguments.passed(par)
    )

    problems = dataset_metadata.check_arguments(arguments, ITEMS)
    if arguments.get("dataset_data_access") is None:
        problems.append("the dataset is human, pass --dataset_data_access (open or controlled)")
    op.raise_problems(problems, "The arguments are not valid:")

    if par.get("input") is not None:
        print("Loading the MIBI dataset in", par["input"])
        sdata = sd.read_zarr(par["input"])
    else:
        print("Downloading the MIBI dataset, which needs a LaminHub login...")
        sdata = ds.to_sdata()

    name = ds.default_table if isinstance(ds.default_table, str) else SOURCE_TABLE
    sdata = convert(sdata, name, arguments, ds)

    op.write(sdata, par["output"])

    # after writing, so that a store that is refused can be looked at
    op.check_store(sd.read_zarr(par["output"]), f"'{par['output']}' is not a valid dataset:")

    print("Converted dataset saved to:", par["output"])
