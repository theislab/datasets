# spatialdata-db loader

Hackathon work in progress (BioHackathon 2026, Task 01). Remove this file before the pull request.

Loads one 10x Xenium dataset of [SpatialData-DB](https://www.spatialdata-db.com) through its
[client](https://github.com/theislab/spatialdata-db-client) and writes it as an OpenProblems raw spatial dataset in
the format with one table per modality (`table_rna`). What it does and its arguments: `config.vsh.yaml`.

## Where the metadata comes from

| | Source |
|---|---|
| Name, url, DOI, repository ids, organism, assay, tissue | The catalog of SpatialData-DB, unless passed |
| Licence, cell filtering, gene annotation | "Not known" (`NOASSERTION`, `not_reported`), unless passed |
| Data access | `not_applicable` for other organisms. For human data it has to be passed |
| Who made each item, and how | `third_party` and `unknown`, with a description that says it is a placeholder, unless passed |

The catalog is where to look, not evidence. The values of an audit (`audits/<uid>.yaml` in
`task_spatial_data_loaders`) are passed as arguments and replace all of these. Without them the dataset is valid
and has no ground truth.

## Run without Viash

Python 3.12, from the root of this repository. With pixi, create the environment in a folder outside the repository.

```bash
pip install "spatialdata-db @ git+https://github.com/theislab/spatialdata-db-client" lamindb
lamin login      # any LaminHub account, downloads without a login are refused
python src/loaders/spatial/spatialdata_db/script.py NHyd5DFysygNrkdu0000 raw.spatialdata.zarr
```

The other arguments need Viash, or an edit of `par` at the top of `script.py`.

## Run and test with Viash

With Docker:

```bash
viash test src/loaders/spatial/spatialdata_db/config.vsh.yaml
```

Without Docker, in the environment above plus `pip install git+https://github.com/openproblems-bio/core#subdirectory=packages/python/openproblems`:

```bash
viash test src/loaders/spatial/spatialdata_db/config.vsh.yaml -c '.engines += {type: "native"}' --engine native
```

## State on 10 December

| Check | Result |
|---|---|
| `viash test`, native engine, synthetic store | Passes |
| Two real datasets (`NHyd5DFysygNrkdu0000`, `yK9Rl1ep5qT08cW90000`): format check of OpenProblems and `check_store` | Pass. The input was the output of the loader of 8 December, not a fresh download |
| A fresh download from SpatialData-DB | Not run |
| Docker image (OpenProblems pins `spatialdata` 0.8.0, we ran 0.9.0) | Not built yet |
| A dataset with the sources of an audit | Not done yet |

Open: `micrometers_per_unit` is not set, the summary and description default to the title, the organism is the
label of the catalog (`human`, not `Homo sapiens`), and the DOI of the catalog can be that of a data record.
