"""NPZ CLI and file-pipeline routing regression tests."""
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

from assmd.datatypes import Config
from assmd.pipeline import run_from_config
from assmd.pipeline.__main__ import main, _n_components_from_ccr


def test_cli_npz_and_mixed_inputs():
    with patch('assmd.pipeline.__main__.run_from_config', return_value=SimpleNamespace(assmd=0., diagnostics={})) as run:
        main(['--ssm-a-npz', 'a.npz', '--ssm-b-dir', 'legacy'])
    assert run.call_args.args[0] == {'npz': 'a.npz'}
    assert run.call_args.args[1]['mean_vtk'] == 'legacy/ssm.vtk'
    with pytest.raises(SystemExit):
        main(['--ssm-a-npz', 'a.npz', '--ssm-a-dir', 'legacy', '--ssm-b-npz', 'b.npz'])


def test_pipeline_npz_load_and_ccr(tmp_path):
    path = tmp_path / 'model.npz'
    np.savez(path, v_template=np.zeros((3, 3)), shapedirs=np.ones((3, 3, 2)),
             faces=np.array([[0, 1, 2]]), explained_variance=np.array([4., 1.]),
             point_data__vertex_labels=np.ones(3, dtype=int))
    assert _n_components_from_ccr(str(path), .8) == 1
    with patch('assmd.pipeline._run.compute_assmd', return_value=SimpleNamespace(assmd=0., diagnostics={})) as compute:
        run_from_config({'npz': str(path)}, {'npz': str(path)},
                        config=Config(n_components=1, ssm_a_max_modes=1, out_json=False, out_excel=False))
    a, b = compute.call_args.args[:2]
    assert a.eigvals.shape == (1,)
    assert b.eigvals.shape == (2,)
    np.testing.assert_array_equal(a.eigvals, [4.])


@pytest.mark.parametrize('sentinel,expected', [('same_ssm_a', 'a.npz'), ('same_ssm_b', 'b.npz')])
def test_common_mean_cli(sentinel, expected):
    with patch('assmd.pipeline.__main__.run_from_config', return_value=SimpleNamespace(assmd=0., diagnostics={})) as run:
        main(['--ssm-a-npz', 'a.npz', '--ssm-b-npz', 'b.npz', '--common-ssm-mean-path', sentinel])
    assert run.call_args.kwargs['common_mean_path'] == expected


def test_shared_mean_preserves_modes_and_checks_size(tmp_path):
    from assmd.io import load_ssm_npz, apply_common_mean
    a, b = tmp_path / 'a.npz', tmp_path / 'b.npz'
    for path, offset in ((a, 0.), (b, 5.)):
        np.savez(path, v_template=np.full((3, 3), offset), shapedirs=np.ones((3, 3, 2)),
                 faces=np.array([[0, 1, 2]]), explained_variance=np.array([4., 1.]),
                 point_data__vertex_labels=np.ones(3, dtype=int))
    original = load_ssm_npz(b)
    shared = apply_common_mean(original, a)
    np.testing.assert_array_equal(shared.mean, np.zeros((3, 3)))
    np.testing.assert_array_equal(original.mean, np.full((3, 3), 5.))
    assert shared.eigvecs is original.eigvecs
    assert shared.eigvals is original.eigvals
    with patch('assmd.pipeline._run.compute_assmd', return_value=SimpleNamespace(assmd=0., diagnostics={})) as compute:
        result = run_from_config({'npz': str(a)}, {'npz': str(b)}, common_mean_path=str(a),
                                config=Config(n_components=1, out_json=False, out_excel=False))
    np.testing.assert_array_equal(compute.call_args.args[0].mean, compute.call_args.args[1].mean)
    assert result.diagnostics['common_mean_path'] == str(a)
    wrong = tmp_path / 'wrong.npz'
    np.savez(wrong, v_template=np.zeros((4, 3)))
    with pytest.raises(ValueError, match='vertex count'):
        apply_common_mean(original, wrong)
