# ASSMD comparison

The `assmd` package computes Absolute Statistical Shape Model Distance (ASSMD)
between two existing statistical shape models. It provides a file-based CLI
and the Python functions `assmd.pipeline.compute_assmd` and
`assmd.pipeline.run_from_config`.

## Requirements

Run commands from the repository root in a Python environment with the dependencies installed:

```cmd
pip install -r requirements-assmd.txt
python -m assmd.pipeline --help
```

Dependencies include NumPy, trimesh, rtree, VTK, and openpyxl.

## Inputs and execution

Use the distributed NPZ models directly:

```cmd
python -m assmd.pipeline --ssm-a-npz ssm/models/hoa_auto_fwll_ssm_n560.npz --ssm-b-npz ssm/models/non_hoa_reference_ssm_n121.npz --n-components 20 --ssm-a-max-modes 20 --exclude-structure-ids 60 61 62 63 64 65 66 67 68 69 70 71 72 73 74 75 76 77 78 79 80 81 82 83 84 85 86 --output-dir output/assmd_npz --command-out --command-out-path out-folder
```

This PC20 example excludes landmark labels 60–86 and records the command in
`output/assmd_npz/execute_command.txt`. Use a new output directory for each comparison.
The NPZ schema contains `v_template` `(V, 3)`, `shapedirs` `(V, 3, K)`,
`faces` `(F, 3)`, `explained_variance` `(K,)`, and
`point_data__vertex_labels` `(V,)`. PCA directions are raw basis vectors;
the loader applies the square root of the variance once during shape generation.
Each side independently accepts NPZ or legacy inputs. Do not combine NPZ and
legacy path options for the same side. Optional structure-name JSON overrides
are accepted with either format.

### Shared mean shape

To hold the mean shape fixed to model A (HOA in the example above), add
`--common-ssm-mean-path same_ssm_a` and use a separate output directory such as
`output/assmd_npz_a`. `same_ssm_b` uses model B's mean instead. An explicit NPZ
or VTK path is also accepted; its vertex count and vertex ordering must match
both models. Only mean coordinates are replaced; PCA directions, eigenvalues,
topology and structure labels remain those of each model.

This is a separate comparison from the default, which retains each model's
own mean. The selected mean path is saved in JSON diagnostics. The Python API
accepts `run_from_config(..., common_mean_path="path/to/model_a.npz")`.

### Legacy VTK/TXT inputs

For each model, the directory shortcut expects:

- `ssm.vtk`: mean mesh with per-vertex structure labels.
- `ssm_pc.txt`: PCA component matrix.
- `ssm_explained_variance.txt`: PCA eigenvalues.

Component and eigenvalue files may also be supplied as `.npy` files using
explicit path arguments. The component matrix may have shape `(K, V*3)` or
`(V*3, K)`; the loader identifies the vertex-coordinate axis automatically.
Eigenvalues have shape `(K,)`, must follow the same component order, and are
variances rather than standard deviations. Supply them in descending order.
Trailing modes with non-positive eigenvalues are removed during loading.

The mean mesh must use triangular VTK Legacy PolyData. Recognized per-vertex
label array names are `label`, `structure_ids`, `structure_id`, `Label`, and
`StructureId`. Optional `--ssm-a-structure-json` and `--ssm-b-structure-json`
arguments supply structure-name metadata.

Use corresponding structure IDs and compatible coordinate units in the two models.

```cmd
python -m assmd.pipeline --ssm-a-dir path/to/ssm_a --ssm-b-dir path/to/ssm_b --n-components 10 --output-dir output/assmd
```

Use an explicit component count appropriate for the comparison. The value 10
above is an example. Alternatively, `--n-components-ccr 0.99` selects the
smallest component count reaching the requested cumulative variance ratio
in model A; this selection depends on which model is supplied as A.

For other filenames, specify the three paths for each model explicitly:

```cmd
python -m assmd.pipeline --ssm-a-mean-vtk path/to/a_mean.vtk --ssm-a-eigvecs path/to/a_pc.txt --ssm-a-eigvals path/to/a_variance.txt --ssm-b-mean-vtk path/to/b_mean.vtk --ssm-b-eigvecs path/to/b_pc.txt --ssm-b-eigvals path/to/b_variance.txt --n-components 10 --output-dir output/assmd
```

Use `--help` for sampling, registration, structure selection, and output options.
Keep those settings consistent when comparing results across runs.

## Comparison settings

The comparison matches PCA components between the models and evaluates
structure-wise surface distances at the selected sigma values. ASSMD averages
these distances over the evaluated sigmas, components, and common structures.
Distances use the mesh coordinate units (millimetres when the inputs use mm).

| Option | Default | Purpose |
|---|---|---|
| `--n-components M` | `10` | Number of model-A components to evaluate. Also accepts a text file containing one integer. |
| `--sigmas -1 1` | `-1 1` | Evaluate both ±1 standard deviation. |
| `--ssm-a-max-modes N` | All | Limit loaded model-A modes; must allow the requested component count. |
| `--ssm-b-max-modes N` | All | Limit model-B matching candidates; this can change results. |
| `--exclude-structure-ids ID...` | None | Exclude selected labels from the comparison. |
| `--do-centering` | Off | Centre each structure before comparison. |
| `--do-icp` | Off | Apply rigid ICP registration. |
| `--icp-backend` | `auto` | Select `trimesh` or optional `pytorch3d`; `auto` prefers PyTorch3D when available. |
| `--structure-groups PATH_OR_JSON` | None | Add group-level summaries. |
| `--n-workers N` | `1` | Number of distance-computation worker processes. |
| `--debug-meshes` | Off | Export evaluated meshes with distance arrays. |
| `--no-json` / `--no-excel` | Neither | Disable the corresponding output. |

`--sigmas -1 1` needs no intervening `--` separator. Using other sigma values
changes the evaluation from the canonical ±1σ definition. Model order,
component limits, structure selection, and registration settings should be
kept consistent when comparing results.

Only common structure IDs are compared, and all common IDs are included by
default. Exclude landmark or other non-anatomical labels explicitly when the
intended comparison is restricted to anatomical structures.

For example, a group-definition JSON can contain lists of structure IDs:

```json
{
  "group_a": [1, 2],
  "group_b": [3, 4]
}
```

Choose IDs that exist in the models, then pass `--structure-groups path/to/groups.json`.

## Outputs

The pipeline writes `assmd_result.json` and `assmd_result.xlsx` by default.
JSON contains the scalar ASSMD, individual distance records, and summaries.
Excel presents the results in multiple sheets. Prefer JSON when retaining full
floating-point precision; spreadsheet serialization may round the last digit.
With `--debug-meshes`, `debug_meshes/` contains evaluated VTK meshes with
structure labels and unsigned per-vertex surface distances (`dist_err`).

## Python API

For file-based use, `run_from_config` loads both models, computes the metric,
and writes the configured outputs:

```python
from assmd.datatypes import Config
from assmd.pipeline import run_from_config

result = run_from_config(
    {"npz": "ssm/models/hoa_auto_fwll_ssm_n560.npz"},
    {"npz": "ssm/models/non_hoa_reference_ssm_n121.npz"},
    config=Config(n_components=10, output_dir="output/assmd"),
)
print(result.assmd)
```

Use `compute_assmd` instead when both inputs are already `assmd.datatypes.SSM`
objects. Unlike the file-based entry point, it returns results without writing
output files.

## License

Source code is covered by the repository's [Apache License 2.0](../LICENSE).
Model artifacts have separate [data, model, and parameter terms](../DATA-MODEL-PARAMETER-LICENSE.md).
See [ssm/README.md](../ssm/README.md) for the distributed model files.
