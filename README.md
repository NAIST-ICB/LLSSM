# FWLL-SSM (LLSSM)

**Female Whole Lower Limb Statistical Shape Model (FWLL-SSM)**

FWLL-SSM is a statistical shape model of the whole lower limb musculoskeletal system, constructed from CT scans of 560 Japanese women with hip osteoarthritis. It represents 60 anatomical structures, including bones, muscles, and skin. The accompanying paper refers to this model as Auto-FWLL-SSM, reflecting its construction from automatically segmented anatomical shapes.

Official implementation of the paper:

> **Multi-structure statistical shape model of the lower limb musculoskeletal system in patients with hip osteoarthritis**
>
> Yuto Masaki, Mazen Soufi, Keisuke Uemura, Masaki Takao, Takuma Miyamoto, Yasuhito Tanaka, Seiji Okada, Nobuhiko Sugano, Yoshinobu Sato, Yoshito Otake
>
> *Scientific Reports — accepted; in proof.*
>
> DOI: [10.1038/s41598-026-82861-4](https://doi.org/10.1038/s41598-026-82861-4)

## Overview

This repository provides tools for:

- Reading and writing multi-structure polygon meshes (VTK format)
- Decomposing labeled meshes into individual anatomical structures
- Applying SSM-based shape deformation using PCA components

## Requirements

- Python 3.10+
- NumPy
- VTK

### Optional

- PyTorch (for GPU/batched SSM operations)
- SimpleITK (for reading `.mha`/`.mhd`/`.nii.gz` files)

## Modules

| Directory | Purpose | Documentation |
|---|---|---|
| `assmd/` | Compute Absolute Statistical Shape Model Distance (ASSMD) between two existing SSMs. | [ASSMD usage](assmd/README.md) |
| `ssm/` | Standalone shape simulation, reconstruction, and encoding/decoding using model and clinical-parameter NPZ files. | [Shape simulation](ssm/README.md) |
| `LLSSMExplorer/` | Explore model PCA shape modes interactively in 3D Slicer. | [LLSSM Explorer usage](LLSSMExplorer/README.md) |

### ASSMD comparison

The `assmd` Python package compares mean shapes and PCA shape variations using the file-based pipeline `python -m assmd.pipeline`. It accepts compatible NPZ model files through `--ssm-a-npz` and `--ssm-b-npz`, as well as mean VTK meshes with separate PCA component and variance files. Add `--common-ssm-mean-path same_ssm_a` to compare both models using model A's mean shape. See its [README](assmd/README.md) for dependencies, input filenames, and commands.

### Clinical-variable shape simulation

`ssm/clinical_shape_simulation.py` provides shape reconstruction, clinical-variable-associated shape simulation, and shape encoding/decoding using model and clinical-parameter NPZ files. These simulations visualize population-level shape associations rather than individual longitudinal clinical changes. See [ssm/README.md](ssm/README.md) for formats, requirements, and usage. The LLSSMExplorer UI loads model NPZ files for PCA exploration; clinical parameter files are used by the simulation script.

## License

The source code in this repository is released under the [Apache License 2.0 (Apache-2.0)](LICENSE).

SSM datasets, meshes, PCA components, model parameters, trained models, and other model artifacts may be distributed under separate research-only terms. When such an artifact is explicitly marked as covered, the [Research-Only Data, Model, and Parameter License](DATA-MODEL-PARAMETER-LICENSE.md) applies to it. These terms do not replace the licenses of third-party software, data, or other externally supplied assets.

## Usage

```bash
# Read a labeled mesh and export with structure decomposition
python multi_structure_mesh_reader.py <input.vtk> <output.vtk> <point_data_name>

# Apply SSM deformation
python multi_structure_mesh_reader.py <input.vtk> <output.vtk> <point_data_name> \
    <mean_mesh.vtk> <components.txt> <variances.txt> <num_components>

# Apply SSM deformation with explicit shape parameters
python multi_structure_mesh_reader.py <input.vtk> <output.vtk> <point_data_name> \
    <mean_mesh.vtk> <components.txt> <variances.txt> <num_components> <shape_params.txt>
```


## Simple Visualization

`visualize_3dslicer.py` is a 3D Slicer Python script for automated mesh visualization and screen capture.

Run from the repository root. On Windows (Command Prompt):

```bat
set "SLICER_EXE=<path to Slicer.exe>"
visualize_3dslicer.bat "input.vtk" --capture "output.png"
```

On Linux/macOS:

```bash
SLICER_EXE="/path/to/Slicer" bash visualize_3dslicer.sh "input.vtk" --capture "output.png"
```

The shell launcher also accepts `Slicer` on `PATH`. Add `--headless` before
the input path to launch without the main window.

To invoke the Python script directly with Slicer:

```bash
"/path/to/Slicer" --python-script visualize_3dslicer.py "input.vtk" --capture "output.png"
```

Options include `--array`, `--colormap`, `--opacity`, `--range-min`, `--range-max`,
`--rotx`, `--roty`, `--rotz`, `--zoom`, `--pan-x`, `--pan-y`, `--parallel`,
`--fov`, and `--capture`.

## LLSSM Explorer — 3D Slicer Plugin

A 3D Slicer plugin (`LLSSMExplorer/`) for real-time interactive exploration of PCA shape modes in the LLSSM. Load an `.npz` model file and interactively deform the mean shape along each principal component using a slider (-3σ to +3σ).

Features:
- Real-time PCA shape deformation with cumulative multi-component support
- Anatomical structure filtering by side (Left/Right/Center), region (Hip-Thigh/Lower Leg), and type (Bones/Muscles/Skin/Landmarks)
- Animation playback for automatic mode oscillation
- Configurable color tables and structure highlighting

```bat
"<path/to/Slicer>" ^
    --additional-module-paths "path\to\LLSSMExplorer" ^
    --LLSSMExplorer-npz "path\to\model.npz" ^
    --LLSSMExplorer-view "Posterior"
```

See [LLSSMExplorer/README.md](LLSSMExplorer/README.md) for full documentation.

## Data Availability

Download `FWLL-SSM-models-and-parameters.zip` from
[Releases](https://github.com/NAIST-ICB/LLSSM/releases) and extract it into
the repository root. It contains the HOA FWLL-SSM (N=560), non-HOA reference
SSM (N=121), and six clinical-variable parameter files.
The parameter files are also included in `ssm/parameters/` in this repository.
See [ssm/README.md](ssm/README.md) for usage.

The v1.0.0 source code, models, and parameters are archived on
[Zenodo](https://doi.org/10.5281/zenodo.24625389).

## Citation

The manuscript has been accepted for publication in Scientific Reports.
DOI: [10.1038/s41598-026-82861-4](https://doi.org/10.1038/s41598-026-82861-4).

If you use this code in your research, please cite:

```bibtex
@article{masaki_autofwllssm,
  title={Multi-structure statistical shape model of the lower limb musculoskeletal system in patients with hip osteoarthritis},
  author={Masaki, Yuto and Soufi, Mazen and Uemura, Keisuke and Takao, Masaki and Miyamoto, Takuma and Tanaka, Yasuhito and Okada, Seiji and Sugano, Nobuhiko and Sato, Yoshinobu and Otake, Yoshito},
  journal={Scientific Reports},
  doi={10.1038/s41598-026-82861-4},
  note={Accepted for publication; publication details pending}
}
```

For the archived v1.0.0 dataset and source code, cite
[Masaki et al. (2026), Zenodo](https://doi.org/10.5281/zenodo.24625389).
