import numpy as np
from scipy import sparse

# the names of the format with one table per modality (`file_spatial_raw.yaml`)
TABLE = "table_prot"
LAYER = "counts"


def validate_intensities(table):
    if LAYER not in table.layers:
        raise ValueError("Protein intensity layer is missing.")

    matrix = table.layers[LAYER]

    if not np.issubdtype(matrix.dtype, np.floating):
        raise ValueError("Intensities must be floating-point values.")

    if matrix.shape != table.shape:
        raise ValueError("Matrix dimensions do not match the table.")

    values = matrix.data if sparse.issparse(matrix) else matrix

    if not np.isfinite(values).all():
        raise ValueError("Matrix contains NaN or infinite values.")

    if (values < 0).any():
        raise ValueError("Matrix contains negative intensities.")

    print("Protein intensity validation successful.")
    print("Number of cells:", table.n_obs)
    print("Number of markers:", table.n_vars)
    print("Data type:", matrix.dtype)


def validate_spatial_elements(sdata):
    if "image" not in sdata.images:
        raise ValueError("Image is missing.")

    if "cell_labels" not in sdata.labels:
        raise ValueError("Cell segmentation labels are missing.")

    if "cell_boundaries" not in sdata.shapes:
        raise ValueError("Cell boundaries are missing.")

    if TABLE not in sdata.tables:
        raise ValueError("Cell table is missing.")

    print("Spatial element validation successful.")
    print("Images:", list(sdata.images.keys()))
    print("Labels:", list(sdata.labels.keys()))
    print("Shapes:", list(sdata.shapes.keys()))
    print("Tables:", list(sdata.tables.keys()))


def validate_coordinates(table):
    if "spatial" not in table.obsm:
        raise ValueError("Spatial coordinates are missing.")

    coordinates = table.obsm["spatial"]

    if coordinates.shape != (table.n_obs, 2):
        raise ValueError("Incorrect spatial coordinate dimensions.")

    if not np.isfinite(coordinates).all():
        raise ValueError("Invalid spatial coordinate values.")

    print("Spatial coordinate validation successful.")
    print("Coordinate dimensions:", coordinates.shape)


def validate_cell_alignment(sdata):
    table = sdata.tables[TABLE]
    boundaries = sdata.shapes["cell_boundaries"]

    table_ids = table.obs["cell_id"]
    shape_ids = boundaries.index

    if not table_ids.is_unique:
        raise ValueError("Duplicate cell IDs in the table.")

    if not shape_ids.is_unique:
        raise ValueError("Duplicate cell IDs in the shapes.")

    if set(table_ids) != set(shape_ids):
        raise ValueError("Table and cell boundary IDs do not match.")

    print("Cell alignment validation successful.")
    print("Number of matched cells:", len(table_ids))
