import numpy as np
import pytest

from ssm.clinical_shape_simulation import ShapeModel, write_result


@pytest.mark.parametrize('suffix,reader_name', [
    ('.vtk', 'vtkPolyDataReader'),
    ('.vtp', 'vtkXMLPolyDataReader'),
    ('.stl', 'vtkSTLReader'),
    ('.ply', 'vtkPLYReader'),
    ('.obj', 'vtkOBJReader'),
])
def test_mesh_round_trip(tmp_path, suffix, reader_name):
    vtk = pytest.importorskip('vtk')
    from vtk.util.numpy_support import vtk_to_numpy

    vertices = np.array([[0., 0., 0.], [2., 0., 0.], [0., 3., 0.]])
    faces = np.array([[0, 1, 2]])
    labels = np.array([1, 2, 3], dtype=np.int32)
    model = ShapeModel(vertices, np.zeros((3, 3, 1)), np.ones(1), faces, labels)
    path = tmp_path / ('shape' + suffix)
    write_result(path, model, {'vertices': vertices}, {})
    assert path.stat().st_size > 0
    reader = getattr(vtk, reader_name)()
    reader.SetFileName(str(path))
    reader.Update()
    mesh = reader.GetOutput()
    assert mesh.GetNumberOfPoints() == 3
    assert mesh.GetNumberOfPolys() == 1
    loaded = vtk_to_numpy(mesh.GetPoints().GetData())
    # Readers may reorder vertices; compare triangle geometry independently.
    np.testing.assert_allclose(sorted(map(tuple, loaded)), sorted(map(tuple, vertices)))
    cell = mesh.GetCell(0)
    triangle = [tuple(loaded[cell.GetPointId(i)]) for i in range(3)]
    assert set(triangle) == set(map(tuple, vertices))
    if suffix in ('.vtk', '.vtp'):
        np.testing.assert_array_equal(vtk_to_numpy(mesh.GetPointData().GetArray('label')), labels)
    else:
        assert mesh.GetPointData().GetArray('label') is None
    with pytest.raises(ValueError, match='Output exists'):
        write_result(path, model, {'vertices': vertices}, {})


@pytest.mark.parametrize('suffix', ['.vtk', '.vtp', '.stl', '.ply', '.obj'])
def test_mesh_requires_faces(tmp_path, suffix):
    vertices = np.zeros((3, 3))
    model = ShapeModel(vertices, np.zeros((3, 3, 1)), np.ones(1))
    with pytest.raises(ValueError, match='triangle faces'):
        write_result(tmp_path / ('shape' + suffix), model, {'vertices': vertices}, {})


@pytest.mark.parametrize('version', ['4.2', '5.1'])
def test_cli_legacy_vtk_version(tmp_path, version, capsys):
    vtk = pytest.importorskip('vtk')
    from vtk.util.numpy_support import vtk_to_numpy
    from ssm.clinical_shape_simulation import main

    vertices = np.array([[0., 0., 0.], [2., 0., 0.], [0., 3., 0.]])
    model_path = tmp_path / 'model.npz'
    np.savez(model_path, v_template=vertices, shapedirs=np.zeros((3, 3, 1)),
             explained_variance=np.ones(1), faces=np.array([[0, 1, 2]]),
             point_data__vertex_labels=np.array([1, 2, 3], dtype=np.int32))
    beta_path = tmp_path / 'beta.npy'
    np.save(beta_path, np.zeros(1))
    output = tmp_path / 'shape.vtk'
    assert main(['reconstruct', '--model', str(model_path), '--beta-file', str(beta_path),
                 '--output', str(output), '--vtk-version', version]) == 0
    assert output.read_bytes().splitlines()[0] == ('# vtk DataFile Version ' + version).encode()
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName(str(output))
    reader.Update()
    mesh = reader.GetOutput()
    assert mesh.GetNumberOfPolys() == 1
    np.testing.assert_allclose(vtk_to_numpy(mesh.GetPoints().GetData()), vertices)
    np.testing.assert_array_equal(vtk_to_numpy(mesh.GetPointData().GetArray('label')), [1, 2, 3])
