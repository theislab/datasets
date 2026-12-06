# spatialdata-db loader (proof of concept)

Hackathon work in progress (BioHackathon 2026, Task 01). Loads one dataset of [SpatialData-DB](https://spatialdata-db-web.pages.dev/)
through its [client](https://github.com/theislab/spatialdata-db-client) and writes it as an OpenProblems raw spatial dataset
(`src/api/file_spatial_raw.yaml`).

This is not a Viash component yet: there is no `config.vsh.yaml`. Remove or shorten this file before the pull request.

## Setup

Tested on macOS with Python 3.12, on 2026-12-06. Any Python 3.12 environment works:

```bash
pip install "spatialdata-db @ git+https://github.com/theislab/spatialdata-db-client" lamindb
lamin login
```

With pixi, create the environment in a folder outside this repository (`pixi init` edits `.gitignore` and `.gitattributes`):

```bash
mkdir ../sddb-env && cd ../sddb-env
pixi init . && pixi add python=3.12 pip
pixi run pip install "spatialdata-db @ git+https://github.com/theislab/spatialdata-db-client" lamindb
pixi run lamin login
pixi shell   # then cd back into this repository
```

Downloads need a LaminHub login. Any account works, anonymous downloads are refused.

## Run

From the root of this repository:

```bash
# offline test on a synthetic store, no download
python src/loaders/spatial/spatialdata_db/test_poc.py

# one dataset: <uid> <output>
python src/loaders/spatial/spatialdata_db/script.py NHyd5DFysygNrkdu0000 raw.spatialdata.zarr
```

The script prints the converted store, the `obs` columns of its table, and what OpenProblems' check objects to.
It reports those problems and does not fail on them.

## What we know

| Dataset | Result |
|---|---|
| `NHyd5DFysygNrkdu0000` (Xenium, 3 MB: transcripts, cell circles, table) | Converts. No ground truth. |
| `yK9Rl1ep5qT08cW90000` (Xenium, 3 MB: plus labels and boundaries) | Converts. No ground truth: both segmentations are `vendor`. |
| `2Qjw7VN7G9AlDHXv0000` (Xenium, axolotl) | Stops: the catalog has no organism ontology term. |

- OpenProblems needs cell types, a segmentation or spatial domains from the authors. None of the stores tried so far has that.
- Of the 16,564 datasets in the catalog (2026-11-26), 15,327 have all three ontology terms OpenProblems requires.

## Open

- Only Xenium stores, whose element names already match the format. Other technologies need a mapping.
- Assumptions marked `TODO` in `script.py`: `X` holds raw counts, image and counts are `vendor`, the source descriptions are placeholders, the reference is a DOI and not bibtex.
- `segmentation_source = spatialdata-db` in the catalog has no counterpart in OpenProblems (`author` or `vendor`).
- The format check against `file_spatial_raw.yaml` (`validate_dataset`) has not been run, only the ground-truth check.
- CI has no LaminHub login, so the component test needs a small test resource.
