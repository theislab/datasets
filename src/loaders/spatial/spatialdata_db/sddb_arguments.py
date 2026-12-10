"""The arguments of a loader for a dataset of spatialdata-db that were not passed: from its catalog where the catalog
has them, and otherwise the value that says that nobody has looked it up.

The catalog is where to look, not evidence. An audit of the dataset replaces these values by passing the arguments.
"""

from dataset_metadata import HUMAN, NO_LICENSE, NOT_APPLICABLE, NOT_REPORTED, SOURCE_ID_PREFIXES, provenance_keys


def from_catalog(cat, ds):
  """The metadata arguments of the dataset `ds`, as far as the catalog `cat` knows them."""
  efo = {tech["id"]: tech.get("efo_id") for tech in cat.technologies()["technologies"]}
  ids = [value for value in dict.fromkeys([ds.study_id, ds.canonical_key]) if isinstance(value, str)]
  values = {
    "dataset_id": f"spatialdata_db/{ds.uid}",
    "dataset_name": ds.title,
    "dataset_url": ds.dataset_url,
    "dataset_reference": [ds.doi] if isinstance(ds.doi, str) else None,
    # the catalog has a title, but no summary or description
    "dataset_summary": ds.title,
    "dataset_description": f"{ds.title} (study {ds.study_id}), spatialdata-db dataset {ds.uid}.",
    "dataset_source_id": [value for value in ids if value.split(":")[0] in SOURCE_ID_PREFIXES],
    "organism": ds.organism,
    "organism_ontology_term_id": ds.organism_id,
    "assay": ds.assay,
    "assay_ontology_term_id": efo.get(ds.technology),
    "tissue": ds.tissue,
    "tissue_ontology_term_id": ds.tissue_id,
  }
  # a value the catalog does not have is NA
  return {key: value for key, value in values.items() if isinstance(value, str) or (isinstance(value, list) and value)}


def not_known(catalog, gene_annotation=NOT_REPORTED):
  """The arguments that nobody has looked up, as the value that says so, for a dataset of an imaging assay with the
  arguments `catalog`. `gene_annotation` is `not_applicable` when the features are not genes."""
  values = {
    "dataset_license": NO_LICENSE,
    # nothing is aligned in an imaging assay
    "dataset_genome_reference": NOT_APPLICABLE,
    "dataset_gene_annotation": gene_annotation,
    "dataset_cell_filtering": NOT_REPORTED,
  }
  # only human data has an access level, and the catalog does not have it: it has to be passed
  if catalog.get("organism_ontology_term_id") not in [None, HUMAN]:
    values["dataset_data_access"] = NOT_APPLICABLE
  return values


def not_audited(names, items, ds):
  """The sources of the items `names` (of `items`) of the dataset `ds` when nobody has audited them: spatialdata-db
  re-hosts them, so the source is `third_party`, and how an annotation was made is `unknown`."""
  description = (
    f"As stored in spatialdata-db dataset {ds.uid} ({ds.card_url}). Who made it has not been audited: this is a "
    f"placeholder. The catalog of spatialdata-db records the segmentation source '{ds.segmentation_source}'."
  )
  values = {}
  for name in names:
    source, *method, description_key = provenance_keys(name, items[name])
    values |= {source: "third_party", description_key: description} | dict.fromkeys(method, "unknown")
  return values


def passed(par):
  """The arguments of `par` that were passed."""
  return {key: value for key, value in par.items() if value is not None and value != []}
