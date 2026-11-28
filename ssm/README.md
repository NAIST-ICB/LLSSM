# FWLL-SSM models and shape simulation

Models accompanying “Multi-structure statistical shape model of the lower limb
musculoskeletal system in patients with hip osteoarthritis” (Scientific Reports,
accepted; in proof). [DOI: 10.1038/s41598-026-82861-4](https://doi.org/10.1038/s41598-026-82861-4).

FWLL-SSM is a statistical shape model of the whole lower limb musculoskeletal system, constructed from CT scans of 560 Japanese women with hip osteoarthritis. It represents 60 anatomical structures, including bones, muscles, and skin. The accompanying paper refers to this model as Auto-FWLL-SSM, reflecting its construction from automatically segmented anatomical shapes.

## Installation

Download the code from [NAIST-ICB/LLSSM](https://github.com/NAIST-ICB/LLSSM).
Download `FWLL-SSM-models-and-parameters.zip` from
[Releases](https://github.com/NAIST-ICB/LLSSM/releases) and extract it into the
repository root, merging the `ssm` directory. The ZIP includes the same six
parameter NPZ files supplied in `ssm/parameters/`.

The v1.0.0 source code, models, and parameters are also archived on
[Zenodo](https://doi.org/10.5281/zenodo.24625389).

See [models/README.md](models/README.md) for the model files and cohorts.

## Usage

Python 3.10+ and NumPy are required; VTK is needed for mesh IO.
Run from the repository root:

```cmd
python ssm/clinical_shape_simulation.py --help
python ssm/clinical_shape_simulation.py simulate --model ssm/models/hoa_auto_fwll_ssm_n560.npz --parameters ssm/parameters/hoa/age.npz --target 70 --output output/age70.npz
```

The output extension selects the format: `.npz`, `.npy`, `.vtk`, `.vtp`,
`.stl`, `.ply`, or `.obj`. For example, use `--output output/age70.vtk`
for a mesh (requires VTK). VTK/VTP retain anatomical labels;
STL/PLY/OBJ export geometry only.
The `encode` command requires `.npz` to save scores and residuals.

For Legacy `.vtk` output, select the file version with `--vtk-version 4.2`
or `--vtk-version 5.1` (default). For example:

```cmd
python ssm/clinical_shape_simulation.py simulate --model ssm/models/hoa_auto_fwll_ssm_n560.npz --parameters ssm/parameters/hoa/age.npz --target 70 --output output/age70.vtk --vtk-version 4.2
```

`simulate` changes a continuous target; `simulate-categories` applies category
differences; `reconstruct` creates a representative shape; `encode` and `decode`
project and reconstruct shapes. Use each command's `--help` for arguments.
Input shapes require corresponding vertices, topology, coordinates and units.

See [parameters/README.md](parameters/README.md) for clinical parameters.
LLSSMExplorer in the code repository loads model NPZ files for PCA exploration.

## License

Both model files and all six clinical-parameter NPZ files are covered by the
[Research-Only Data, Model, and Parameter License](../DATA-MODEL-PARAMETER-LICENSE.md).
The repository's source code is licensed separately under Apache 2.0.
