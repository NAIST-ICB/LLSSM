import json
import numpy as np
import pytest
from ssm.compatibility import CORE_KEYS, array_hash, validate_reference


def model(version='1.0.0', changed=False):
    data = dict(v_template=np.zeros((1, 3)), shapedirs=np.ones((1, 3, 1)), explained_variance=np.ones(1), faces=np.zeros((1, 3), dtype=int))
    if changed:
        data['shapedirs'][0, 0, 0] = 2
    meta = dict(model_id='test', model_version=version, content_sha256=array_hash(data), compatibility_sha256=array_hash(data, CORE_KEYS))
    data['__meta__'] = np.asarray(json.dumps(meta))
    return data


def reference():
    data = model()
    meta = json.loads(data['__meta__'].item())
    return dict(meta, compatible_model_versions='>=1.0.0,<1.1.0')


def test_exact_and_compatible_patch():
    validate_reference(model(), reference())
    validate_reference(model('1.0.1'), reference())


@pytest.mark.parametrize('version,changed', [('1.0.0', True), ('1.0.1', True), ('1.1.0', False), ('2.0.0', False)])
def test_incompatible_models(version, changed):
    with pytest.raises(ValueError):
        validate_reference(model(version, changed), reference())


def test_stale_hash_and_wrong_id():
    data = model()
    data['v_template'][0, 0] = 1
    with pytest.raises(ValueError, match='stale'):
        validate_reference(data, reference())
    ref = reference()
    ref['model_id'] = 'other'
    with pytest.raises(ValueError, match='ID'):
        validate_reference(model(), ref)


def test_simulation_loader_enforces_reference(tmp_path):
    from ssm.clinical_shape_simulation import load_pair
    m, p = tmp_path / 'model.npz', tmp_path / 'parameter.npz'
    np.savez(m, **model('1.0.1'))
    np.savez(p, vectors=np.zeros((1, 1)), categories=np.asarray(['a']),
             __meta__=json.dumps({'model_reference': reference(), 'num_components_saved': 1}))
    loaded, parameters = load_pair(m, p)
    assert loaded.n_components == parameters.n_components == 1
    np.savez(m, **model('1.0.1', changed=True))
    with pytest.raises(ValueError, match='incompatible'):
        load_pair(m, p)


def test_explicit_mean_patch_approval():
    data = model('1.0.1')
    data['v_template'][0, 0] = 1
    meta = json.loads(data['__meta__'].item())
    meta['content_sha256'] = array_hash(data)
    meta['compatibility_sha256'] = array_hash(data, CORE_KEYS)
    data['__meta__'] = np.asarray(json.dumps(meta))
    ref = reference()
    with pytest.raises(ValueError):
        validate_reference(data, ref)
    ref['mean_corrected_models'] = [{k: meta[k] for k in ('model_version', 'content_sha256', 'compatibility_sha256')}]
    validate_reference(data, ref)
    meta['model_version'] = '1.0.2'
    data['__meta__'] = np.asarray(json.dumps(meta))
    with pytest.raises(ValueError):
        validate_reference(data, ref)
