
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

The loader:

- Standardizes spatial element names.
- Preserves protein measurements in layers["intensities"].
- Adds biological metadata and ontology identifiers.
- Calculates spatial coordinates.
- Validates correspondence between cells and boundaries.
- Records data provenance.
- Writes a converted SpatialData Zarr dataset.

## Validation

- Protein intensity data type and dimensions.
- Missing, infinite and negative intensity values.
- Required spatial elements.
- Spatial coordinate dimensions and finite values.
- Cell identifiers and boundary alignment.
- Preservation of original measurement values.
- Preservation of cell and marker order.

## Running the loader

From the repository root:

    viash run src/loaders/spatial/mibi/config.vsh.yaml -- \
      --input /path/to/original.zarr \
      --output /path/to/converted.zarr

## Testing

    export MIBI_INPUT="/path/to/original.zarr"
    viash test src/loaders/spatial/mibi/config.vsh.yaml

The automated test passed using the original MIBI dataset.

## Current limitations

- The loader is currently specific to the selected MIBI dataset.
- Cell type and spatial domain annotations are unavailable.
- Physical pixel size is unknown.
- The tissue annotation is derived from curated metadata.
- Testing currently requires a locally available dataset.
- Official OpenProblems schema support for protein intensities
  remains to be integrated.
- The existing shared OpenProblems utilities are unchanged.
