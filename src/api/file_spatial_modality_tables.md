# Spatial spec: one table per modality

Notes on the change to `file_spatial_raw.yaml` and `file_spatial_dataset.yaml` on this branch.
Draft from the BioHack spatial data loaders track, 9 Dec 2026. Not agreed with the maintainers yet.

## What changed

| | Before | After |
|---|---|---|
| Tables | one `table`, required | `table_rna` and `table_prot`, both optional, at least one |
| Protein layer | not possible (integer `counts` only) | `counts` typed double |
| New attrs | | `default_table`, `observation_unit` (`cells` / `spots`) |
| Observation metadata | `obs` of `table` | `obs` of the default table |

Only the two spec files are changed. The rest of the repository still expects `table`
(`TABLE` in `src/utils/spatial_ground_truth.py`, `extract_table`, `replace_table`,
`validate_dataset`, the spatial loaders, `test_spatial_specs.py`), so the tests fail on this
branch until those follow.

## Why

The spec has to cover the technologies of spatialdata-db (catalog release 2026-11-26:
23 technologies, 16,564 stores). About a third of the stores are protein only (CODEX, IMC,
MIBI) and hold intensities, not counts. Some RNA stores carry a second protein table
(Visium, Xenium, spatial CITE-seq).

## Decisions

- One spatial spec with one table per modality. Not a spec per technology or per technology group.
- Table names follow `file_multimodal_raw.yaml`: `rna`, `prot`.
- One protein layer, typed double.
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
- "At least one table" and "`default_table` names an existing table" are stated in comments, not checked.

## One spec, or split into rna / prot / both

Staying with one spec for now.

| | Pros | Cons |
|---|---|---|
| One spec | One loader API and one downstream type. The ~80 dataset attrs exist once. A new modality combination needs no new file. | Both tables are optional, so "at least one" needs a check in `validate_dataset`. |
| Split (rna / prot / both) | `required: true` on the table, checked by the spec itself. | Three raw and three dataset files with the same attrs. A loader API file per spec, or the specific spec is never checked. A fourth modality doubles the combinations. |

## Open, to decide with the maintainers

1. Rename `table` to `table_rna` (as on this branch), or keep `table` and only add `table_prot`.
2. Normalisation of protein intensities: `prot_clr` is built for ADT counts.
3. `obs` required on the default table only: the yaml lists `obs` on both tables, so this needs
   a validator rule or a different expression in the yaml.

## Next

Rename in the code, validator, spec tests. The protein branch of `process_spatial` follows later.
