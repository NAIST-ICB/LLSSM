# LLSSM Explorer — 3D Slicer Plugin

A 3D Slicer plugin for real-time interactive exploration and visualization of PCA modes in the LLSSM (Lower Limb Statistical Shape Model).

For VTK mesh visualization and PNG capture, see the
[visualization scripts](../README.md#simple-visualization) in the repository root.

---

## Requirements

- 3D Slicer 5.x or later
- No additional packages required (uses only Slicer's bundled numpy / vtk / Qt)

---

## Getting Started

### Direct command line

```bat
"<path/to/Slicer>" ^
    --additional-module-paths "<path/to/LLSSMExplorer>" ^
    --LLSSMExplorer-npz "<path/to/model.npz>" ^
    --LLSSMExplorer-color "GenericAnatomyColors" ^
    --LLSSMExplorer-view "Posterior"
```

### Environment variables

```bat
set LLSSM_EXPLORER_NPZ=<path/to/model.npz>
set LLSSM_EXPLORER_COLOR=MediumChartColors
set LLSSM_EXPLORER_VIEW=Posterior
```

### Persistent Slicer settings

1. Launch Slicer
2. Go to `Edit` > `Application Settings` > `Modules`
3. Add the `LLSSMExplorer` folder path to `Additional module paths`
4. Restart Slicer

The previously selected NPZ path is automatically saved in Slicer settings and restored on next launch.

### Command-line arguments

| Argument | Environment Variable | Description | Default |
|----------|---------------------|-------------|---------|
| `--LLSSMExplorer-npz` | `LLSSM_EXPLORER_NPZ` | NPZ file path | File picker if no saved or default file is available |
| `--LLSSMExplorer-color` | `LLSSM_EXPLORER_COLOR` | Color table name | GenericAnatomyColors |
| `--LLSSMExplorer-view` | `LLSSM_EXPLORER_VIEW` | Camera direction | Posterior |

### NPZ path resolution order

| Priority | Source |
|----------|--------|
| 1 | Command-line argument `--LLSSMExplorer-npz` |
| 2 | Environment variable `LLSSM_EXPLORER_NPZ` |
| 3 | Slicer persistent settings (previous value) |
| 4 | `llssm.npz` in the current working directory, if present |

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

## LLSSM color table

[LLSSM.ctbl](LLSSM.ctbl) provides the anatomical and landmark colors for
label IDs 0–86 in the distributed HOA and non-HOA model files. Label 0 is
skin, not background; its alpha is approximately 0.3. Colors are stored as
8-bit RGBA values.

Load it in Slicer with **Add Data** (select the **Color Table** file type if
needed), or from Slicer's Python console:

```python
color_node = slicer.util.loadColorTable("path/to/LLSSMExplorer/LLSSM.ctbl")
```

For a model with per-vertex labels, select its label scalar array and this
color table in the **Models** module's display settings. Slicer displays
underscores in color names as spaces. The LLSSMExplorer color selector
currently lists built-in tables; loading this file does not add an entry to
that selector. Selecting another table or restoring label colors in
LLSSMExplorer may replace a table assigned through the Models module.

---

## Input Data Format

The distributed LLSSM `.npz` models use the following keys:

| Key | dtype | Shape | Description |
|-----|-------|-------|-------------|
| `v_template` | float32 | (V, 3) | Mean shape vertex coordinates |
| `shapedirs` | float32 | (V, 3, K) | Raw PCA basis vectors |
| `explained_variance` | float64 | (K,) | PCA eigenvalues |
| `faces` | int64 | (F, 3) | Triangle mesh face indices |
| `point_data__vertex_labels` | int32 | (V,) | Per-vertex structure label IDs (optional) |
| `__meta__` | Unicode | () | JSON metadata including label_id_to_name (optional) |

### Deformation formula

```
deformed = v_template + sum_k beta[k] * sqrt(explained_variance[k]) * shapedirs[:, :, k]
```

The distributed models store raw PCA directions. The viewer applies the square root of each eigenvalue on loading, so beta=1.0 corresponds to a one-standard-deviation deformation.

---

## Usage

### Step 1: Open the module

In Slicer's module selector (top-left dropdown), find **LLSSM Explorer** under the `Shape Analysis` category.

### Step 2: Load an NPZ file

1. Specify the file path in the **NPZ File** field (Browse button or direct input)
2. Click **Load LLSSM**
3. Status shows the vertex and component counts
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
| **Interval** | Update interval (default 30 ms) |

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
- Side uses vertex centroids; region uses centroid positions and anatomical names; tissue type uses anatomical names and label IDs.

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
│  Status: Loaded: ...                        │
├─────────────────────────────────────────────┤
│  Shape Controls                             │
├─────────────────────────────────────────────┤
│  Component: [▼ PC1 (component 0)]           │
│  Range:  [-3.0 σ]  to  [3.0 σ]              │
│  Beta (σ):  -3.0 ──────●────── +3.0         │
│  Active:  PC1:+2.00  PC3:-1.50              │
│  [Reset to Mean]                            │
├─────────────────────────────────────────────┤
│▸ Display (collapsed)                        │
│  Color Table: [▼ GenericAnatomyColors]      │
│  Dim opacity: [40 / 255]                    │
├─────────────────────────────────────────────┤
│▸ Structures (collapsed)                     │
│  [All] [None]                               │
│  Side:    ☑ Left   ☑ Center   ☑ Right       │
│  Region:  ☑ Hip/Thigh   ☑ Lower Leg         │
│  Type:    ☑ Bones  ☑ Muscles  ☑ Skin  ☑ LM  │
│  ☑ [0] skin        (C -)                    │
│  ☑ [1] pelvis_l    (R H)                    │
│  ☑ [3] femur_l     (R H)                    │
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
