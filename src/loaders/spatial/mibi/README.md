
# MIBI Spatial Proteomics Dataset Loader

Developed during BioHackathon Germany 2026,
OpenProblems.Bio x SpaceHack 5.0, Task 01.

## Dataset

- Technology: MIBI-TOF
- Organism: Human
- Tissue: Pancreas (SpatialData-DB curated metadata)
- Dataset UID: YeTYlDozrUtWkCmu0000
- Number of cells: 29,712
- Number of protein markers: 27
- Measurement type: Protein intensities
- Data type: float32
- License: CC BY 4.0

Dataset source:
https://www.spatialdata-db.com/datasets/mibi-tof-pancreas-yetyldozrutwkcmu0000/

Original deposition:
https://zenodo.org/records/15109931

## Implementation

Based on the SpatialData-DB proof of concept,
with a separate implementation for MIBI.

The loader writes the format with one table per modality
(`src/api/file_spatial_raw.yaml`):

- Standardizes spatial element names: the elements of a store in
  SpatialData-DB start with the name of the scan.
- Preserves protein measurements in `table_prot`, layer `counts`,
  as float64. They are intensities and are stored unchanged.
- Takes the metadata and ontology identifiers from the catalog of
  SpatialData-DB, unless they are passed as arguments.
- Calculates spatial coordinates.
- Validates correspondence between cells and boundaries.
- Records who made the segmentation and the values in the fields
  of the format (`*_source`, `*_method`, `*_source_description`).
  Without an audit these are placeholders: `third_party`, `unknown`.
- Writes a converted SpatialData Zarr dataset and checks it.

## Validation

- Protein intensity data type and dimensions.
- Missing, infinite and negative intensity values.
- Required spatial elements.
- Spatial coordinate dimensions and finite values.
- Cell identifiers and boundary alignment.
- Preservation of original measurement values.
- Preservation of cell and marker order.
- The checks of Open Problems for every spatial dataset (`check_store`).

## Running the loader

From the repository root:

    viash run src/loaders/spatial/mibi/config.vsh.yaml -- \
      --uid YeTYlDozrUtWkCmu0000 \
      --input /path/to/original.zarr \
      --dataset_data_access open \
      --output /path/to/converted.zarr

Without `--input` the loader downloads the store, which needs a
LaminHub login.

## Testing

    viash test src/loaders/spatial/mibi/config.vsh.yaml

The test builds a small synthetic store with the layout of a MIBI
store. To also test the original dataset:

    export MIBI_INPUT="/path/to/original.zarr"

## State on 11 December

The original dataset (`YeTYlDozrUtWkCmu0000`, 29,712 cells, 27 markers)
was loaded on 10 December. The output passes the format check of
Open Problems and `check_store`.

## Current limitations

- `validate_dataset` of Open Problems is not run on the output yet.
- The sources of the segmentation and the values are placeholders
  until the dataset is audited.
- Cell type and spatial domain annotations are unavailable.
- Physical pixel size is unknown.
- The license in the catalog (CC BY 4.0) is not written: it has to
  be confirmed by an audit and passed as `--dataset_license`.
