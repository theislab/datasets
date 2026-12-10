# Spatial spec: one table per modality

Notes on the change to `file_spatial_raw.yaml` and `file_spatial_dataset.yaml` on this branch.
From the BioHack spatial data loaders track. Agreed with Robrecht on 10 Dec 2026 (see Decisions). The spec files, the
table check and the shared code are done. The tests of the components are not run.

## What changed

| | Before | After |
|---|---|---|
| Tables | one `table`, required | `table_rna` and `table_prot`, both optional, at least one |
| Protein layer | not possible (integer `counts` only) | `counts` typed double |
| New attrs | | `default_table`, `observation_unit` (`cell` / `spot`) |
| Observation metadata | `obs` of `table` | `obs` of every table |
| Checks outside the format | | `table_problems`: at least one table, `default_table` names one the dataset has |

The shared code follows: `TABLE` is `table_rna`, `TABLES` names both tables, and `src/utils` reads the default table
(`dataset_metadata.default_table`). `set_dataset_attrs` writes `default_table` and `observation_unit`, `check_store`
runs `table_problems`, and `validate_dataset` checks for whole numbers in `table_rna` only. So the loaders, which use
`TABLE`, write `table_rna` without a change of their own. `pytest src/utils` passes apart from two test files that
need `mudata`, which were not run, and the synthetic test datasets pass the format check and `check_store`.

Not run: the tests of the components (`viash test`), in which the table was renamed by search and replace. The test
datasets in `resources_test` are still stored with `table`, so every test that reads one fails until they are
regenerated.

## Why

The spec has to cover the technologies of spatialdata-db (catalog release 2026-11-26:
23 technologies, 16,564 stores). About a third of the stores are protein only (CODEX, IMC,
MIBI) and hold intensities, not counts. Some RNA stores carry a second protein table
(Visium, Xenium, spatial CITE-seq).

## Decisions

Agreed with Robrecht on 10 Dec 2026:

- One spatial spec with one table per modality, each optional. Not a spec per technology or per technology group.
- `table` is renamed to `table_rna`.
- Protein values need not be integer, even though a small share of the stores has integers.
- The observation metadata is in the `obs` of every table. This may be less useful for the tasks.
- "At least one table" and "`default_table` names a table of the dataset" are checked by a script, not by the format.
- Protein tables hold the raw data. Preprocessing follows once standards are established.

Ours, not discussed:

- Table names follow `file_multimodal_raw.yaml`: `rna`, `prot`.
- One protein layer, typed double.
- `observation_unit` is `cell` or `spot`, as `spatial_ground_truth.flags` gives it.
- The dataset metadata (`dataset_organism` and the like) summarises the default table.
- No partial loading: a store with a deferred modality is skipped entirely.
- Stereo-seq is loaded with its default table (cells) only.

## Coverage

| | Technologies | Stores |
|---|---|---|
| In scope | 14 | 14,914 (90%) |
| Deferred | 9 | 1,650 |

Counts are per technology. Whether each store in scope converts cleanly is untested.

## Limitations

| Deferred | Technologies | Stores |
|---|---|---|
| Metabolites | MALDI-MSI, DESI-MSI | 1,297 |
| Several resolutions of one measurement | Visium HD | 234 |
| Chromatin accessibility | spatial-ATAC-seq, spatial-ATAC-RNA-seq, epigenomic MERFISH | 89 |
| Histone marks | spatial CUT&Tag, spatial CUT&Tag+RNA, Spatial-Mux-seq | 30 |

For stores in scope:

- Protein counts from sequenced tags (spatial CITE-seq) are not checked for being integer.
- The bin table of Stereo-seq stores (`square_025um`) is dropped.
- Auxiliary tables of the source (such as `unassigned_per_fov`, `table_viz`) are dropped.
- A table that is not `table_rna` or `table_prot` is not reported.

## One spec, or split into rna / prot / both

One spec, as agreed.

| | Pros | Cons |
|---|---|---|
| One spec | One loader API and one downstream type. The ~80 dataset attrs exist once. A new modality combination needs no new file. | Both tables are optional, so "at least one" needs a check outside the format (`table_problems`). |
| Split (rna / prot / both) | `required: true` on the table, checked by the spec itself. | Three raw and three dataset files with the same attrs. A loader API file per spec, or the specific spec is never checked. A fourth modality doubles the combinations. |

## Next

1. Run `viash ns test` and fix what the renamed tests still expect.
2. Regenerate the spatial test datasets in `resources_test`, which needs the maintainers.
3. Confirm the names of the fields with Robrecht: `table_rna`, `table_prot`, `default_table`, `observation_unit`.
4. `crop_spatial`, `extract_table` and `replace_table` work on `table_rna`. A dataset with only `table_prot` needs
   the protein branch of `process_spatial`.
