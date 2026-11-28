"""Clinical-variable-associated shape simulation and representative reconstruction.

Python 3.10+ and NumPy; VTK is optional for mesh IO and original-model loading.
Run: python ssm/clinical_shape_simulation.py --help

Commands:
  reconstruct          mean + PCA * stored category/vector coefficients
  simulate             continuous linear inverse with an explicit minimum-change metric
  simulate-categories  preserve the input shape, add representative-score differences
  encode / decode      projection and residual-preserving reconstruction

Corresponding vertex order/topology, coordinates and units are required. No
registration or longitudinal clinical prediction is provided. NPZ input uses
its stored precision; float32 PCA exports cannot reproduce original float64
basis results exactly. For original reference geometry use --raw-model-dir,
the same component count and --coordinate-dtype float32 for historical VTK.
"""
import argparse
from dataclasses import dataclass
from functools import cached_property
import json
from pathlib import Path
import numpy as np
try:
    from .compatibility import validate_reference
except ImportError:
    from compatibility import validate_reference


def finite_array(value, name, shape=None):
    array = np.asarray(value, dtype=np.float64)
    if shape is not None and array.shape != shape:
        raise ValueError(f'{name}: expected shape {shape}, got {array.shape}')
    if not np.isfinite(array).all():
        raise ValueError(f'{name}: values must be finite')
    return array

@dataclass
class Projection:
    beta: np.ndarray
    reconstruction: np.ndarray
    residual: np.ndarray

class ShapeModel:

    def __init__(self, mean, directions, variance, faces=None, labels=None, total_components=None):
        self.mean = finite_array(mean, 'mean')
        if self.mean.ndim != 2 or self.mean.shape[1] != 3 or (not len(self.mean)):
            raise ValueError('mean must have shape (V, 3), V > 0')
        self.variance = finite_array(variance, 'variance')
        if self.variance.ndim != 1 or not len(self.variance) or np.any(self.variance < 0):
            raise ValueError('variance must be a nonempty nonnegative vector')
        self.directions = finite_array(directions, 'directions', (*self.mean.shape, len(self.variance)))
        self.total_components = int(total_components if total_components is not None else len(self.variance))
        if self.total_components < self.n_components:
            raise ValueError('total_components cannot be smaller than selected components')
        self.sigma = np.sqrt(self.variance)
        self.active = self.sigma > 0
        self.faces = None
        self.labels = None
        if faces is not None:
            faces = np.asarray(faces)
            if faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in 'iu':
                raise ValueError('faces must be an integer (F, 3) array')
            if faces.size and (faces.min() < 0 or faces.max() >= len(self.mean)):
                raise ValueError('face index outside vertex range')
            self.faces = faces.astype(np.int64)
        if labels is not None:
            labels = np.asarray(labels)
            if labels.shape != (len(self.mean),) or labels.dtype.kind not in 'iu':
                raise ValueError('labels must be an integer per-vertex vector')
            self.labels = labels.copy()

    @property
    def n_components(self):
        return len(self.variance)

    @cached_property
    def active_basis(self):
        return np.ascontiguousarray(self.directions.reshape(-1, self.n_components)[:, self.active])

    @cached_property
    def gram(self):
        gram = self.active_basis.T @ self.active_basis
        if gram.size:
            eigenvalues = np.linalg.eigvalsh(gram)
            if eigenvalues[0] <= eigenvalues[-1] * 1e-12:
                raise ValueError('Active PCA basis is rank deficient or ill conditioned')
        return gram

    def vertices(self, value):
        return finite_array(value, 'vertices', self.mean.shape)

    def coefficients(self, value):
        beta = finite_array(value, 'beta', (self.n_components,))
        if np.any(beta[~self.active] != 0):
            raise ValueError('Zero-variance modes require beta=0')
        return beta

    def displacement(self, beta):
        beta = self.coefficients(beta)
        return (self.sigma * beta @ self.directions.reshape(-1, self.n_components).T).reshape(self.mean.shape)

    def decode(self, beta, residual=None):
        result = self.mean + self.displacement(beta)
        if residual is not None:
            result = result + self.vertices(residual)
        return finite_array(result, 'decoded vertices', self.mean.shape)

    def encode(self, vertices):
        difference = (self.vertices(vertices) - self.mean).ravel()
        beta = np.zeros(self.n_components, dtype=np.float64)
        if self.active.any():
            raw = np.linalg.solve(self.gram, self.active_basis.T @ difference)
            beta[self.active] = raw / self.sigma[self.active]
        return finite_array(beta, 'encoded beta')

    def project(self, vertices):
        vertices = self.vertices(vertices)
        beta = self.encode(vertices)
        reconstructed = self.decode(beta)
        return Projection(beta, reconstructed, vertices - reconstructed)

def load_model(path: str | Path, num_components=None):
    with np.load(path, allow_pickle=False) as data:
        for key in ('v_template', 'shapedirs', 'explained_variance', 'faces'):
            if key not in data.files:
                raise ValueError(f'Missing model key: {key}')
        raw = data['shapedirs']
        if raw.ndim != 3:
            raise ValueError('shapedirs must be (V, 3, K)')
        total = raw.shape[2]
        k = total if num_components is None else num_components
        if type(k) is not int or not 1 <= k <= total:
            raise ValueError('num_components must be between 1 and model K')
        variance = data['explained_variance']
        if variance.shape != (total,):
            raise ValueError('Model eigenvalue count does not match directions')
        return ShapeModel(data['v_template'], raw[:, :, :k], variance[:k], faces=data['faces'], labels=data['point_data__vertex_labels'] if 'point_data__vertex_labels' in data.files else None, total_components=total)

def load_raw_model(directory, num_components=None):
    """Read original VTK + PCA text without the exporter's float32 basis cast.

    Canonical filenames: ssm.vtk, ssm_pc.txt, ssm_explained_variance.txt.
    Both row-PC and column-PC layouts are recognized from vertex count.
    """
    vtk, _, vtk_to_numpy = _vtk()
    directory = Path(directory)
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName(str(directory / 'ssm.vtk'))
    reader.Update()
    mesh = reader.GetOutput()
    if not mesh.GetPoints():
        raise ValueError('Original model has no mean vertices')
    mean = vtk_to_numpy(mesh.GetPoints().GetData()).copy()
    variance = np.loadtxt(directory / 'ssm_explained_variance.txt', ndmin=1)
    total = len(variance)
    k = total if num_components is None else num_components
    if type(k) is not int or not 1 <= k <= total:
        raise ValueError('num_components must be between 1 and original model K')
    path = directory / 'ssm_pc.txt'
    first = np.loadtxt(path, max_rows=1, ndmin=2)
    if first.shape[1] == mean.size:
        components = np.loadtxt(path, max_rows=k, ndmin=2)
        if components.shape != (k, mean.size):
            raise ValueError('Original row-PC matrix shape mismatch')
        directions = components.T.reshape(*mean.shape, k)
    elif first.shape[1] == total:
        components = np.loadtxt(path, usecols=tuple(range(k)), ndmin=2)
        if components.shape != (mean.size, k):
            raise ValueError('Original column-PC matrix shape mismatch')
        directions = components.reshape(*mean.shape, k)
    else:
        raise ValueError('Cannot determine original PCA matrix layout')
    cells = mesh.GetPolys()
    if mesh.GetNumberOfVerts() or mesh.GetNumberOfLines() or mesh.GetNumberOfStrips():
        raise ValueError('Original mean must contain triangle polygons only')
    if not np.all(np.diff(vtk_to_numpy(cells.GetOffsetsArray())) == 3):
        raise ValueError('Original mean has non-triangle polygons')
    faces = vtk_to_numpy(cells.GetConnectivityArray()).copy().reshape(-1, 3)
    labels = None
    for name in ('label', 'Labels', 'structure_ids', 'structure_id', 'Label', 'StructureId'):
        array = mesh.GetPointData().GetArray(name)
        if array is not None:
            raw_labels = vtk_to_numpy(array)
            if not np.isfinite(raw_labels).all() or not np.all(raw_labels == np.rint(raw_labels)):
                raise ValueError('Original model labels must be finite integers')
            labels = raw_labels.astype(np.int32)
            break
    return ShapeModel(mean, directions, variance[:k], faces, labels, total_components=total)

RANGE_KEYS = ('category_lower', 'category_upper', 'category_lower_inclusive', 'category_upper_inclusive')

class ClinicalParameters:

    def __init__(self, categories, vectors, weight=None, mean_target=None, source_components=None, ranges=None):
        self.categories = np.asarray(categories)
        if self.categories.ndim != 1 or self.categories.dtype.kind != 'U' or (not len(self.categories)):
            raise ValueError('categories must be a nonempty Unicode vector')
        if len(set(self.categories.tolist())) != len(self.categories) or any((not s.strip() for s in self.categories)):
            raise ValueError('categories must be unique and nonblank')
        self.vectors = finite_array(vectors, 'vectors')
        if self.vectors.ndim != 2 or self.vectors.shape[0] != len(self.categories) or self.vectors.shape[1] == 0:
            raise ValueError('vectors must have shape (N categories, K), K > 0')
        self.weight = None if weight is None else finite_array(weight, 'linear weight', (self.n_components + 1,))
        self.mean_target = None if mean_target is None else finite_array(mean_target, 'mean target', ()).item()
        if self.mean_target is not None and self.weight is not None and (not np.isclose(self.mean_target, self.weight[0], rtol=1e-10, atol=1e-10)):
            raise ValueError('This linear prototype requires mean target equal to the untransformed intercept')
        self.source_components = source_components
        if source_components is not None and (type(source_components) is not int or source_components < self.n_components):
            raise ValueError('Invalid source component count')
        self.ranges = None
        if ranges is not None:
            n = len(self.categories)
            if set(ranges) != set(RANGE_KEYS):
                raise ValueError('All four range arrays are required')
            values = [np.asarray(ranges[key]) for key in RANGE_KEYS]
            for key, a, dtype in zip(RANGE_KEYS, values, (np.float64, np.float64, np.bool_, np.bool_)):
                if a.shape != (n,) or a.dtype != np.dtype(dtype):
                    raise ValueError(f'{key} shape/dtype mismatch')
            lo, hi, li, ui = values
            if np.isnan(lo).any() or np.isnan(hi).any() or np.isposinf(lo).any() or np.isneginf(hi).any():
                raise ValueError('Invalid range bound')
            if not np.all((lo < hi) | (lo == hi) & li & ui):
                raise ValueError('Empty or reversed range')
            if np.any(np.isneginf(lo) & li) or np.any(np.isposinf(hi) & ui):
                raise ValueError('Unbounded endpoints must be open')
            self.ranges = dict(zip(RANGE_KEYS, values))

    @property
    def n_components(self):
        return self.vectors.shape[1]

    def index(self, category):
        matches = np.flatnonzero(self.categories == str(category))
        if not len(matches):
            raise ValueError(f'Unknown category {category!r}; choose from {self.categories.tolist()}')
        return int(matches[0])

    def matching_categories(self, target):
        target = finite_array(target, 'target', ()).item()
        if self.ranges is None:
            raise ValueError('Parameter NPZ has no four-field ranges')
        lo, hi, li, ui = [self.ranges[key] for key in RANGE_KEYS]
        mask = np.where(li, target >= lo, target > lo) & np.where(ui, target <= hi, target < hi)
        return self.categories[mask].tolist()

def load_parameters(path):
    with np.load(path, allow_pickle=False) as data:
        for key in ('categories', 'vectors'):
            if key not in data.files:
                raise ValueError(f'Missing parameter key: {key}')
        metadata = json.loads(data['__meta__'].item()) if '__meta__' in data.files else {}
        if not isinstance(metadata, dict):
            raise ValueError('Parameter metadata must be a dictionary')
        source_components = metadata.get('num_components_total')
        if 'num_components_saved' in metadata and metadata['num_components_saved'] != data['vectors'].shape[1]:
            raise ValueError('Saved component metadata does not match vectors')
        any_ranges = any((key in data.files for key in RANGE_KEYS))
        ranges = {key: data[key] for key in RANGE_KEYS if key in data.files} if any_ranges else None
        return ClinicalParameters(data['categories'], data['vectors'], weight=data['weight'] if 'weight' in data.files else None, mean_target=data['mean_shape_target_prediction'] if 'mean_shape_target_prediction' in data.files else None, source_components=source_components, ranges=ranges)

def check_pair(model, parameters):
    if model.n_components != parameters.n_components:
        raise ValueError('Model selection must match the parameter vector component count')
    if parameters.source_components is not None and parameters.source_components != model.total_components:
        raise ValueError('Model and parameter source component counts differ; check cohort/model pairing')

def load_pair(model_path, parameter_path, raw_model_dir=None):
    parameters = load_parameters(parameter_path)
    if (model_path is None) == (raw_model_dir is None):
        raise ValueError('Provide exactly one model NPZ or original model directory')
    with np.load(parameter_path, allow_pickle=False) as archive:
        meta = json.loads(archive['__meta__'].item()) if '__meta__' in archive.files else {}
    reference = meta.get('model_reference')
    if reference is not None:
        if raw_model_dir is not None:
            raise ValueError('Versioned parameters require an annotated model NPZ for compatibility verification')
        with np.load(model_path, allow_pickle=False) as archive:
            validate_reference(archive, reference)
    model = load_raw_model(raw_model_dir, num_components=parameters.n_components) if raw_model_dir is not None else load_model(model_path, num_components=parameters.n_components)
    check_pair(model, parameters)
    return (model, parameters)

@dataclass
class SimulationResult:
    vertices: np.ndarray
    beta_input: np.ndarray
    beta_output: np.ndarray
    residual: np.ndarray
    report: dict

def predict(model, parameters, beta):
    check_pair(model, parameters)
    if parameters.weight is None:
        raise ValueError('Continuous prediction requires linear regression weight')
    beta = model.coefficients(beta)
    value = parameters.weight[0] + parameters.weight[1:] @ (model.sigma * beta)
    return finite_array(value, 'predicted target', ()).item()

def _start(model, parameters, vertices):
    check_pair(model, parameters)
    vertices = model.mean.copy() if vertices is None else model.vertices(vertices)
    return (vertices, model.project(vertices))

def _result(model, parameters, vertices, projection, delta_beta, report):
    beta_output = model.coefficients(projection.beta + delta_beta)
    output = vertices + model.displacement(delta_beta)
    finite_array(output, 'simulated vertices')
    report.update(components=model.n_components, residual_rms=float(np.sqrt(np.mean(projection.residual ** 2))), displacement_rms=float(np.sqrt(np.mean((output - vertices) ** 2))), max_abs_beta=float(np.max(np.abs(beta_output))), residual_preserved=True)
    if parameters.weight is not None:
        report['predicted_input'] = predict(model, parameters, projection.beta)
        report['predicted_output'] = predict(model, parameters, beta_output)
        if parameters.ranges is not None:
            report['input_categories'] = parameters.matching_categories(report['predicted_input'])
            report['output_categories'] = parameters.matching_categories(report['predicted_output'])
    return SimulationResult(output, projection.beta, beta_output, projection.residual, report)

def simulate_linear(model, parameters, target_value, vertices=None, current_value=None, metric='standardized'):
    """Change one target with minimal beta-norm (or explicit raw-score-norm).

    Default delta = requested target - predicted current target.
    An observed current_value instead applies target-current_value and
    preserves the input's prediction offset; predicted_output need not then
    equal the requested observed target. No clipping or refitting occurs.
    """
    if metric not in ('standardized', 'raw'):
        raise ValueError('metric must be standardized or raw')
    target = finite_array(target_value, 'target_value', ()).item()
    vertices, projection = _start(model, parameters, vertices)
    predicted = predict(model, parameters, projection.beta)
    current = predicted if current_value is None else finite_array(current_value, 'current_value', ()).item()
    delta = target - current
    weights = parameters.weight[1:]
    q = weights * model.sigma if metric == 'standardized' else np.where(model.active, weights, 0.0)
    scale = float(np.max(np.abs(q)))
    update = np.zeros(model.n_components, dtype=np.float64)
    if delta != 0:
        if scale == 0:
            raise ValueError('A constant regression cannot change the target')
        normalized = q / scale
        change = normalized * (delta / scale / (normalized @ normalized))
        if metric == 'standardized':
            update = change
        else:
            update[model.active] = change[model.active] / model.sigma[model.active]
    return _result(model, parameters, vertices, projection, update, {'method': 'linear_minimum_change', 'metric': metric, 'current_value': current, 'current_value_source': 'predicted' if current_value is None else 'provided', 'target_value': target, 'target_delta': delta, 'expected_predicted_output': predicted + delta})

def simulate_categories(model, parameters, current_category, target_category, vertices=None):
    """Add g(target_category)-g(current_category); no interpolation/inversion."""
    vertices, projection = _start(model, parameters, vertices)
    current = parameters.index(current_category)
    target = parameters.index(target_category)
    update = parameters.vectors[target] - parameters.vectors[current]
    model.coefficients(update)
    return _result(model, parameters, vertices, projection, update, {'method': 'category_difference', 'current_category': str(current_category), 'target_category': str(target_category), 'representative_target_prediction_not_guaranteed': True})

def _vtk():
    try:
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
    except ImportError as exc:
        raise ValueError('Mesh IO requires the optional vtk dependency') from exc
    return (vtk, numpy_to_vtk, vtk_to_numpy)

def read_vertices(path, model):
    path = Path(path)
    suffix = path.suffix.lower()
    faces = labels = None
    if suffix == '.npy':
        vertices = np.load(path, allow_pickle=False)
    elif suffix == '.npz':
        with np.load(path, allow_pickle=False) as data:
            if 'vertices' not in data.files:
                raise ValueError("Input shape NPZ requires 'vertices'; model NPZ is not an input mesh")
            vertices = data['vertices']
            faces = data['faces'] if 'faces' in data.files else None
            labels = data['point_data__vertex_labels'] if 'point_data__vertex_labels' in data.files else None
    elif suffix in ('.vtk', '.vtp'):
        vtk, _, vtk_to_numpy = _vtk()
        reader = vtk.vtkPolyDataReader() if suffix == '.vtk' else vtk.vtkXMLPolyDataReader()
        reader.SetFileName(str(path))
        reader.Update()
        mesh = reader.GetOutput()
        if not mesh.GetPoints() or mesh.GetNumberOfVerts() or mesh.GetNumberOfLines() or mesh.GetNumberOfStrips():
            raise ValueError('Input must be a nonempty triangle polygon mesh')
        vertices = vtk_to_numpy(mesh.GetPoints().GetData()).copy()
        cells = mesh.GetPolys()
        offsets = vtk_to_numpy(cells.GetOffsetsArray())
        connectivity = vtk_to_numpy(cells.GetConnectivityArray())
        if not np.all(np.diff(offsets) == 3):
            raise ValueError('Input polygon mesh must contain only triangles')
        faces = connectivity.reshape(-1, 3)
        for name in ('label', 'Labels', 'structure_ids', 'structure_id', 'Label', 'StructureId'):
            array = mesh.GetPointData().GetArray(name)
            if array is not None:
                labels = vtk_to_numpy(array).copy()
                break
    else:
        raise ValueError('Input shape must be .npy, .npz, .vtk or .vtp')
    vertices = model.vertices(vertices)
    if faces is not None and model.faces is not None and (not np.array_equal(faces, model.faces)):
        raise ValueError('Input mesh topology/order differs from model; corresponding vertices are required')
    if labels is not None and model.labels is not None and (not np.array_equal(labels, model.labels)):
        raise ValueError('Input vertex labels/order differ from model')
    return vertices

def write_result(path, model, arrays, report, overwrite=False, coordinate_dtype='float64', vtk_version='5.1'):
    path = Path(path)
    if path.exists() and (not overwrite):
        raise ValueError(f'Output exists: {path}; choose another path or use --overwrite')
    suffix = path.suffix.lower()
    if suffix not in ('.npz', '.npy', '.vtk', '.vtp', '.stl', '.ply', '.obj'):
        raise ValueError('Output must be .npz, .npy, .vtk, .vtp, .stl, .ply or .obj')
    if suffix in ('.vtk', '.vtp', '.stl', '.ply', '.obj') and model.faces is None:
        raise ValueError('Mesh output requires model triangle faces')
    if coordinate_dtype not in ('float32', 'float64'):
        raise ValueError('coordinate_dtype must be float32 or float64')
    if vtk_version not in ('4.2', '5.1'):
        raise ValueError('vtk_version must be 4.2 or 5.1')
    vertices = np.asarray(arrays['vertices'], dtype=coordinate_dtype)
    if not np.isfinite(vertices).all():
        raise ValueError('Coordinates cannot be represented finitely in output dtype')
    path.parent.mkdir(parents=True, exist_ok=True)
    if suffix == '.npz':
        payload = dict(arrays)
        payload['vertices'] = vertices
        if model.faces is not None:
            payload['faces'] = model.faces
        if model.labels is not None:
            payload['point_data__vertex_labels'] = model.labels
        payload['__meta__'] = np.asarray(json.dumps(report, allow_nan=False))
        np.savez(path, **payload)
    elif suffix == '.npy':
        np.save(path, vertices, allow_pickle=False)
    else:
        vtk, numpy_to_vtk, _ = _vtk()
        mesh = vtk.vtkPolyData()
        points = vtk.vtkPoints()
        points.SetData(numpy_to_vtk(np.ascontiguousarray(vertices), deep=True))
        mesh.SetPoints(points)
        cells = vtk.vtkCellArray()
        offsets = np.arange(len(model.faces) + 1, dtype=np.int64) * 3
        connectivity = np.ascontiguousarray(model.faces, dtype=np.int64).ravel()
        cells.SetData(numpy_to_vtk(offsets, deep=True, array_type=vtk.VTK_ID_TYPE), numpy_to_vtk(connectivity, deep=True, array_type=vtk.VTK_ID_TYPE))
        mesh.SetPolys(cells)
        if model.labels is not None:
            labels = numpy_to_vtk(model.labels, deep=True)
            labels.SetName('label')
            mesh.GetPointData().SetScalars(labels)
        writers = {
            '.vtk': vtk.vtkPolyDataWriter,
            '.vtp': vtk.vtkXMLPolyDataWriter,
            '.stl': vtk.vtkSTLWriter,
            '.ply': vtk.vtkPLYWriter,
            '.obj': vtk.vtkOBJWriter,
        }
        writer = writers[suffix]()
        if suffix == '.vtk':
            writer.SetFileVersion({'4.2': 42, '5.1': 51}[vtk_version])
        if suffix in ('.vtk', '.stl', '.ply'):
            writer.SetFileTypeToBinary()
        writer.SetFileName(str(path))
        writer.SetInputData(mesh)
        if writer.Write() != 1:
            raise ValueError(f'Could not write mesh: {path}')

def _parser():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    for name in ('simulate', 'simulate-categories', 'reconstruct', 'encode', 'decode'):
        command = commands.add_parser(name)
        model_source = command.add_mutually_exclusive_group(required=True)
        model_source.add_argument('--model', type=Path, help='Model NPZ (retains its stored precision)')
        model_source.add_argument('--raw-model-dir', type=Path, help='Original VTK/PCA-text directory without float32 basis conversion')
        command.add_argument('--output', type=Path, required=True)
        command.add_argument('--overwrite', action='store_true')
        command.add_argument('--report-json', type=Path)
        command.add_argument('--coordinate-dtype', choices=['float32', 'float64'], default='float64', help='Output coordinate dtype; historical VTK meshes use float32')
        command.add_argument('--vtk-version', choices=['4.2', '5.1'], default='5.1', help='Legacy .vtk output version (default: 5.1); applies only to .vtk output')
        if name.startswith('simulate'):
            command.add_argument('--parameters', type=Path, required=True)
            command.add_argument('--input-shape', type=Path, help='Corresponding mesh/vertices; omit for mean shape')
            if name == 'simulate':
                command.add_argument('--target', type=float, required=True)
                command.add_argument('--current-value', type=float, help='Observed baseline; otherwise use predicted baseline')
                command.add_argument('--metric', choices=['standardized', 'raw'], default='standardized')
            else:
                command.add_argument('--current-category', required=True)
                command.add_argument('--target-category', required=True)
        elif name == 'reconstruct':
            coefficients = command.add_mutually_exclusive_group(required=True)
            coefficients.add_argument('--beta-file', type=Path, help='Original standardized PC vector .txt or .npy')
            coefficients.add_argument('--parameters', type=Path)
            command.add_argument('--category', help='Public category label when using --parameters')
            command.add_argument('--num-components', type=int)
        else:
            command.add_argument('--num-components', type=int)
            if name == 'encode':
                command.add_argument('--input-shape', type=Path, required=True)
            else:
                command.add_argument('--encoded', type=Path, required=True, help='encode or simulation NPZ, with beta or beta_output')
                command.add_argument('--discard-residual', action='store_true')
    return parser

def main(argv=None):
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        protected = [args.model]
        protected += [getattr(args, key, None) for key in ('parameters', 'input_shape', 'encoded')]
        protected += [getattr(args, 'beta_file', None)]
        if args.raw_model_dir is not None:
            protected += [args.raw_model_dir / name for name in ('ssm.vtk', 'ssm_pc.txt', 'ssm_explained_variance.txt')]
        protected = {str(path.resolve()).casefold() for path in protected if path is not None}
        outputs = [args.output] + ([args.report_json] if args.report_json is not None else [])
        for output in outputs:
            if str(output.resolve()).casefold() in protected:
                raise ValueError('Output/report must not overwrite any input')
            if output.exists() and (not args.overwrite):
                raise ValueError(f'Output exists: {output}')
        if args.report_json is not None and args.report_json.resolve() == args.output.resolve():
            raise ValueError('Report path and output path must differ')
        if args.command.startswith('simulate'):
            model, parameters = load_pair(args.model, args.parameters, args.raw_model_dir)
            vertices = read_vertices(args.input_shape, model) if args.input_shape is not None else None
            if args.command == 'simulate':
                result = simulate_linear(model, parameters, args.target, vertices, args.current_value, args.metric)
            else:
                result = simulate_categories(model, parameters, args.current_category, args.target_category, vertices)
            arrays = {'vertices': result.vertices, 'beta_input': result.beta_input, 'beta_output': result.beta_output, 'residual': result.residual}
            report = result.report
        elif args.command == 'reconstruct':
            if args.parameters is not None:
                if args.category is None:
                    raise ValueError('reconstruct --parameters requires --category')
                model, parameters = load_pair(args.model, args.parameters, args.raw_model_dir)
                if args.num_components is not None and args.num_components != model.n_components:
                    raise ValueError('num_components must match saved parameter vectors')
                beta = parameters.vectors[parameters.index(args.category)]
            else:
                if args.category is not None:
                    raise ValueError('--category requires --parameters')
                beta = np.load(args.beta_file, allow_pickle=False) if args.beta_file.suffix.lower() == '.npy' else np.loadtxt(args.beta_file, ndmin=1)
                if beta.ndim != 1:
                    raise ValueError('beta-file must hold one standardized score vector')
                k = len(beta) if args.num_components is None else args.num_components
                if type(k) is not int or not 1 <= k <= len(beta):
                    raise ValueError('Invalid beta component count')
                beta = beta[:k]
                model = load_raw_model(args.raw_model_dir, k) if args.raw_model_dir is not None else load_model(args.model, k)
            arrays = {'vertices': model.decode(beta), 'beta': beta}
            report = {'method': 'reconstruct_representative', 'components': model.n_components, 'origin': 'model_mean'}
            if args.category is not None:
                report['category'] = args.category
        elif args.command == 'encode':
            if args.output.suffix.lower() != '.npz':
                raise ValueError('encode output must be NPZ to retain beta and residual')
            model = load_raw_model(args.raw_model_dir, args.num_components) if args.raw_model_dir is not None else load_model(args.model, args.num_components)
            vertices = read_vertices(args.input_shape, model)
            projection = model.project(vertices)
            arrays = {'vertices': vertices, 'beta': projection.beta, 'reconstruction': projection.reconstruction, 'residual': projection.residual}
            report = {'method': 'encode', 'components': model.n_components, 'residual_rms': float(np.sqrt(np.mean(projection.residual ** 2)))}
        else:
            with np.load(args.encoded, allow_pickle=False) as data:
                key = 'beta' if 'beta' in data.files else 'beta_output'
                if key not in data.files:
                    raise ValueError('Encoded NPZ needs beta or beta_output')
                beta = data[key]
                if beta.ndim != 1:
                    raise ValueError('Encoded beta must be one-dimensional')
                k = beta.size if args.num_components is None else args.num_components
                if k != beta.size:
                    raise ValueError('Decode component count must match saved beta')
                model = load_raw_model(args.raw_model_dir, k) if args.raw_model_dir is not None else load_model(args.model, k)
                metadata = json.loads(data['__meta__'].item()) if '__meta__' in data.files else {}
                if 'model_total_components' in metadata and metadata['model_total_components'] != model.total_components:
                    raise ValueError('Encoded source model component count differs; check cohort pairing')
                if 'faces' in data.files and model.faces is not None and (not np.array_equal(data['faces'], model.faces)):
                    raise ValueError('Encoded topology does not match model')
                if 'point_data__vertex_labels' in data.files and model.labels is not None and (not np.array_equal(data['point_data__vertex_labels'], model.labels)):
                    raise ValueError('Encoded labels do not match model')
                residual = data['residual'] if not args.discard_residual and 'residual' in data.files else None
                arrays = {'vertices': model.decode(beta, residual), 'beta': beta}
                if residual is not None:
                    arrays['residual'] = residual
                report = {'method': 'decode', 'components': k, 'residual_preserved': residual is not None}
        report['model_total_components'] = model.total_components
        report['model_source'] = 'original_precision' if args.raw_model_dir is not None else 'npz_stored_precision'
        report['coordinate_dtype'] = args.coordinate_dtype
        if args.output.suffix.lower() == '.vtk':
            report['vtk_version'] = args.vtk_version
        write_result(args.output, model, arrays, report, args.overwrite, args.coordinate_dtype, args.vtk_version)
        text = json.dumps(report, indent=2, allow_nan=False)
        if args.report_json is not None:
            args.report_json.parent.mkdir(parents=True, exist_ok=True)
            args.report_json.write_text(text + '\n', encoding='utf-8')
        print(text)
        print(f'Wrote {args.output}')
        return 0
    except (ValueError, OSError, KeyError, TypeError, IndexError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))

if __name__ == "__main__":
    raise SystemExit(main())
