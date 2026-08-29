# LLSSM Explorer — 3D Slicer Plugin

A 3D Slicer plugin for real-time interactive exploration and visualization of PCA modes in the LLSSM (Lower Limb Statistical Shape Model).

---

## Requirements

- 3D Slicer 5.x or later
- No additional packages required (uses only Slicer's bundled numpy / vtk / Qt)

---

## Getting Started

### Option 1: Batch file launcher

```bat
run_llssm_explorer.bat  <path/to/model.npz>
run_llssm_explorer.bat  <path/to/model.npz>  GenericAnatomyColors
run_llssm_explorer.bat  <path/to/model.npz>  GenericAnatomyColors  Posterior
```

Launch without arguments to use the GUI file picker:

```bat
run_llssm_explorer.bat
```

Set the `SLICER_EXE` environment variable to your Slicer executable path.

### Option 2: Direct command line

```bat
"<path/to/Slicer>" ^
    --additional-module-paths "<path/to/LLSSMExplorer>" ^
    --LLSSMExplorer-npz "<path/to/model.npz>" ^
    --LLSSMExplorer-color "GenericAnatomyColors" ^
    --LLSSMExplorer-view "Posterior"
```

### Option 3: Environment variables

```bat
set LLSSM_EXPLORER_NPZ=<path/to/model.npz>
set LLSSM_EXPLORER_COLOR=MediumChartColors
set LLSSM_EXPLORER_VIEW=Posterior
```

### Option 4: Persistent Slicer settings

1. Launch Slicer
2. Go to `Edit` > `Application Settings` > `Modules`
3. Add the `LLSSMExplorer` folder path to `Additional module paths`
4. Restart Slicer

The previously selected NPZ path is automatically saved in Slicer settings and restored on next launch.

### Command-line arguments

| Argument | Environment Variable | Description | Default |
|----------|---------------------|-------------|---------|
| `--LLSSMExplorer-npz` | `LLSSM_EXPLORER_NPZ` | NPZ file path | Built-in path |
| `--LLSSMExplorer-color` | `LLSSM_EXPLORER_COLOR` | Color table name | GenericAnatomyColors |
| `--LLSSMExplorer-view` | `LLSSM_EXPLORER_VIEW` | Camera direction | Posterior |

### NPZ path resolution order

| Priority | Source |
|----------|--------|
| 1 | Command-line argument `--LLSSMExplorer-npz` |
| 2 | Environment variable `LLSSM_EXPLORER_NPZ` |
| 3 | Slicer persistent settings (previous value) |
| 4 | Built-in default path |

### Camera direction

Specify by preset name or angles:

| Preset | Direction |
|--------|-----------|
| `Anterior` | Front (RAS convention) |
| `Posterior` | Back (default; front-facing for LLSSM) |
| `Left` / `Right` | Lateral views |
| `Superior` / `Inferior` | Top / Bottom |

Custom angles: `"elevation,azimuth,roll"` in degrees (e.g., `"30,180,0"` = slightly above, front view)

---

## Input Data Format

An LLSSM `.npz` file with the following keys:

| Key | dtype | Shape | Description |
|-----|-------|-------|-------------|
| `v_template` | float32 | (V, 3) | Mean shape vertex coordinates |
| `shapedirs` | float32 | (V, 3, K) | PCA eigenvectors (sigma-scaled) |
| `faces` | int64 | (F, 3) | Triangle mesh face indices |
| `point_data__vertex_labels` | int64 | (V,) | Per-vertex structure label IDs (optional) |
| `__meta__` | object | () | JSON metadata including label_id_to_name (optional) |

### Deformation formula

```
deformed = v_template + Σ_k  beta[k] × shapedirs[:, :, k]
```

Since `shapedirs` is pre-scaled by eigenvalues (σ), beta=1.0 corresponds to a +1σ deformation.

---

## Usage

### Step 1: Open the module

In Slicer's module selector (top-left dropdown), find **LLSSM Explorer** under the `Shape Analysis` category.

### Step 2: Load an NPZ file

1. Specify the file path in the **NPZ File** field (Browse button or direct input)
2. Click **Load LLSSM**
3. Status shows e.g., `Loaded: 144,186 vertices, 10 components`
4. The mean shape mesh appears in the 3D view (Posterior direction)

### Step 3: Select a PCA mode

Use the **Component** dropdown to select a PCA mode:

- `PC1 (component 0)` — 1st principal component (largest variance)
- `PC2 (component 1)` — 2nd principal component
- ...
- `PC10 (component 9)` — 10th principal component

### Step 4: Deform with the Beta slider

Set the range with **Range (±)** (default ±3.0σ, expandable to ±10.0σ; positive and negative limits are independently configurable).

Drag the **Beta (σ)** slider to deform the mesh in real time.

| Value | Meaning |
|-------|---------|
| -3.0 | −3σ deformation from the mean |
| 0.0 | Mean shape |
| +3.0 | +3σ deformation from the mean |

### Step 5: Cumulative deformation

The **Active** text field displays the current beta values for all components in real time:

```
PC1:+2.00  PC3:-1.50  PC7:+0.80
```

Beta values are independently retained when switching components, enabling composite deformations across multiple modes.
Example: set PC1 to +2.0σ, switch to PC2 and set −1.0σ → the result is PC1:+2.0 + PC2:−1.0 combined shape.

### Reset

Click **Reset to Mean** to reset all component betas to 0 and return to the mean shape.

---

## Animation

The **Animation** section provides automatic playback:

| Control | Function |
|---------|----------|
| **Play / Stop** | Auto-oscillates the current component's slider |
| **Step size** | Change per frame (default 0.05σ) |
| **Interval** | Update interval (default 30ms ≈ 33fps) |

The slider bounces between the Range min/max values. Switching components during playback continues animation on the new component.

---

## Display Settings

The **Display** section (collapsed by default):

### Color table

Switch color tables via dropdown. Can be changed at any time after loading.

| Name | Description |
|------|-------------|
| GenericAnatomyColors | Standard anatomical colors (default) |
| MediumChartColors | Vivid colors |
| Random | Random coloring |
| ColdToHotRainbow | Blue-to-red gradient |
| PET-Heat | Heat map |
| Grey | Grayscale |

### Dim opacity

Opacity of non-selected structures in the structure filter (0 = fully transparent, 255 = opaque; default 40).

---

## Structure Filter

The **Structures** section (collapsed by default) allows highlighting specific anatomical structures.

### Quick selection

| Button | Action |
|--------|--------|
| **All** | Select all structures (returns to color table display) |
| **None** | Deselect all structures (all dimmed) |

### Filter toggles (checkboxes)

Three categories of checkboxes are combined with **AND** logic. Changes take effect immediately.

**Side** — Laterality selection

```
☑ Left   ☑ Center   ☑ Right
```

- Left / Right are based on **screen appearance** (auto-classified by vertex centroid X coordinate)
- Center includes midline structures such as sacrum

**Region** — Body region selection

```
☑ Hip/Thigh   ☑ Lower Leg
```

- Auto-classified by vertex centroid Z coordinate (boundary computed as midpoint between femur and tibia centroids)
- Whole-body structures (e.g., skin) always pass the Region filter (controlled by Type: Skin instead)

**Type** — Tissue type selection

```
☑ Bones   ☑ Muscles   ☑ Skin   ☑ Landmarks
```

- Bones: pelvis, femur, tibia, fibula, patella, sacrum, foot_bone, talus
- Muscles: all non-bone, non-landmark structures
- Skin: skin (label 0)
- Landmarks: structures with label ID ≥ 60

### Filter rules

- Only structures matching checked items in each category are displayed
- If **all checkboxes in a category are OFF**, that category's filter is **disabled** (pass-through)
- All classifications are **data-driven** (side and region auto-determined from vertex centroid positions, no label name hardcoding)

### Filter examples

| Goal | Side | Region | Type |
|------|------|--------|------|
| Left bones only | ☑L ☐C ☐R | (all OFF = disabled) | ☑Bones only |
| Right lower leg muscles | ☐L ☐C ☑R | ☐H ☑Lo | ☑Muscles only |
| All hip/thigh structures | (all ON) | ☑H ☐Lo | ☑Bones ☑Muscles |
| Midline structures only | ☐L ☑C ☐R | (all OFF) | (all ON) |
| Show everything | **All** button | | |

### Individual checklist

Below the filter toggles is a checklist of all structures. After applying filters, individual checkboxes allow fine-grained adjustments.

Each item shows classification tags:

```
[3] femur_l   (R H)    ← screen Right, Hip/Thigh
[43] tibia_l  (R Lo)   ← screen Right, Lower Leg
[59] sacrum   (C H)    ← Center, Hip/Thigh
[0] skin      (C -)    ← Center, no Region classification
```

---

## GUI Overview

```
┌─────────────────────────────────────────────┐
│  Load LLSSM                                 │
├─────────────────────────────────────────────┤
│  NPZ File: [______________] [Browse]        │
│  [Load LLSSM]                               │
│  Status: Loaded: 144,186 vertices, ...      │
├─────────────────────────────────────────────┤
│  Shape Controls                             │
├─────────────────────────────────────────────┤
│  Component: [▼ PC1 (component 0)]           │
│  Range:  [-3.0 σ]  to  [3.0 σ]             │
│  Beta (σ):  -3.0 ──────●────── +3.0        │
│  Active:  PC1:+2.00  PC3:-1.50             │
│  [Reset to Mean]                            │
├─────────────────────────────────────────────┤
│▸ Display (collapsed)                        │
│  Color Table: [▼ GenericAnatomyColors]      │
│  Dim opacity: [40 / 255]                    │
├─────────────────────────────────────────────┤
│▸ Structures (collapsed)                     │
│  [All] [None]                               │
│  Side:    ☑ Left   ☑ Center   ☑ Right      │
│  Region:  ☑ Hip/Thigh   ☑ Lower Leg        │
│  Type:    ☑ Bones  ☑ Muscles  ☑ Skin  ☑ LM │
│  ☑ [0] skin        (C -)                   │
│  ☑ [1] pelvis_l    (R H)                   │
│  ☑ [3] femur_l     (R H)                   │
│  ...                                        │
├─────────────────────────────────────────────┤
│▸ Animation (collapsed)                      │
│  [Play / Stop]                              │
│  Step size:  [0.05]                         │
│  Interval:   [30 ms]                        │
└─────────────────────────────────────────────┘
```

---

## Troubleshooting

### Module not visible

- Verify that `--additional-module-paths` points to the **folder** containing `LLSSMExplorer.py`
- Check for errors in Slicer's Python Console (`View` > `Python Console`)

### Error on Load LLSSM

- Verify the NPZ file contains the three required keys: `v_template`, `shapedirs`, `faces`
- Check the stack trace in the Python Console

### Model disappears on zoom

- Clipping range is automatically adjusted on load; if the model still disappears, right-click the 3D view and select "Reset Camera Clipping Range"

### Colors not showing / black mesh

- Verify `point_data__vertex_labels` is present in the NPZ file
- Skin (label 0) maps to the background color (black) in most color tables; the structure filter mode uses a skin-tone color instead
- Click **All** to return to color table display

### Slow performance

- Typically achieves 30–60 fps with 144K vertices
- If slow, reduce rendering quality in Slicer's `View` > `View Controllers`

---

## File Structure

```
LLSSMExplorer/
├── LLSSMExplorer.py       # Plugin (Module / Widget / Logic)
└── README.md              # This file

scripts/
└── run_llssm_explorer.bat # Launch script
```

---

## Technical Notes

- Deformation: `np.einsum("k,vck->vc", beta, shapedirs)` — approx. 2ms for 144K vertices × 10 components
- Mesh update: `vtk.util.numpy_support.numpy_to_vtk` for near-zero-copy vertex replacement
- No PyTorch dependency (NumPy only)
- point_data (vertex_labels) stored as vtkPolyData PointData in 1:1 correspondence with vertices
- Structure classification (side, region) is data-driven from vertex centroid positions (no naming convention dependency)
- Structure highlighting implemented via per-vertex RGBA color arrays (selected = color table color, unselected = dim grey)
