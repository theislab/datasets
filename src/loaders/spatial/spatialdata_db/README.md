# spatialdata-db loader

Hackathon work in progress (BioHackathon 2026, Task 01). Remove this file before the pull request.

Loads one 10x Xenium dataset of [SpatialData-DB](https://www.spatialdata-db.com) through its
[client](https://github.com/theislab/spatialdata-db-client) and writes it as an OpenProblems raw spatial dataset.
What it does and its arguments: `config.vsh.yaml`.

## Run without Viash

Python 3.12, from the root of this repository. With pixi, create the environment in a folder outside the repository.

```bash
pip install "spatialdata-db @ git+https://github.com/theislab/spatialdata-db-client" lamindb
lamin login      # any LaminHub account, downloads without a login are refused
python src/loaders/spatial/spatialdata_db/script.py NHyd5DFysygNrkdu0000 raw.spatialdata.zarr
```

This writes the store and then fails with "no ground truth". That is correct: this dataset has no cell types from
its authors. The other arguments (an annotations file, metadata) need Viash, or an edit of `par` at the top of
`script.py`.

## Run and test with Viash

With Docker:

```bash
viash test src/loaders/spatial/spatialdata_db/config.vsh.yaml
```

Without Docker, in the environment above plus `pip install git+https://github.com/openproblems-bio/core#subdirectory=packages/python/openproblems`:

```bash
viash test src/loaders/spatial/spatialdata_db/config.vsh.yaml -c '.engines += {type: "native"}' --engine native
```

## State on 8 December

| Check | Result |
|---|---|
| `viash test`, native engine, synthetic store | Passes |
| Format check of OpenProblems on two real stores (`NHyd5DFysygNrkdu0000`, `yK9Rl1ep5qT08cW90000`) | Passes |
| Ground truth check on the same stores | Refused, as expected. Passes with a made-up annotations file, which only tests the mechanics. |
| Docker image (OpenProblems pins `spatialdata` 0.8.0, we ran 0.9.0) | Not built yet |
| A real dataset with the authors' cell types from a paper | Not done yet |

Open: `micrometers_per_unit` is not set, the summary and description default to the title, and the reference is the
catalog's citation of the study, which is not always the paper.
