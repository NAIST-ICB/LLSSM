# Model and parameter versions

Models and parameters have independent `MAJOR.MINOR.PATCH` versions.
`metadata_revision` tracks descriptive edits; `schema_version` identifies
the metadata format.

A parameter's `model_reference` identifies its fitting model.
The simulation loader checks model identity, version and array hashes.
Later compatible patches require matching reconstruction arrays, or an
explicit entry in `mean_corrected_models` for the exact corrected model.
Parameters without a reference retain the component-count checks.
