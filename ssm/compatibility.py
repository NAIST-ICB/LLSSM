"""Model compatibility contract shared with the NPZ converters."""
import hashlib
import json
import re
import numpy as np

CORE_KEYS = ('v_template', 'shapedirs', 'explained_variance', 'faces', 'point_data__vertex_labels')


def version_tuple(value):
    if not isinstance(value, str) or re.fullmatch(r'(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)', value) is None:
        raise ValueError('Version must use MAJOR.MINOR.PATCH')
    return tuple(map(int, value.split('.')))


def array_hash(data, keys=None):
    digest = hashlib.sha256()
    for key in sorted((k for k in data if k != '__meta__') if keys is None else (k for k in keys if k in data)):
        arr = np.asarray(data[key])
        if arr.dtype.hasobject:
            raise ValueError('Object arrays are unsupported')
        header = json.dumps([key, arr.dtype.str, arr.shape], separators=(',', ':')).encode()
        digest.update(len(header).to_bytes(8, 'big'))
        digest.update(header)
        digest.update(arr.nbytes.to_bytes(8, 'big'))
        digest.update(arr.tobytes(order='C'))
    return digest.hexdigest()


def patch_range(version):
    major, minor, patch = version_tuple(version)
    return f'>={major}.{minor}.{patch},<{major}.{minor + 1}.0'


def validate_reference(model_data, reference):
    """Validate model identity, version range and approved array hashes."""
    if not isinstance(reference, dict):
        raise ValueError('model_reference must be an object')
    meta = json.loads(str(np.asarray(model_data['__meta__']).item()))
    if reference.get('model_id') != meta.get('model_id') or not meta.get('model_id'):
        raise ValueError('Corresponding model ID mismatch')
    fitted = version_tuple(reference.get('model_version'))
    current = version_tuple(meta.get('model_version'))
    full_hash = array_hash(model_data)
    if meta.get('content_sha256') != full_hash:
        raise ValueError('Model content hash is stale')
    if current == fitted:
        if reference.get('content_sha256') != full_hash:
            raise ValueError('Same model version has different arrays')
        return
    expected = patch_range(reference['model_version'])
    if reference.get('compatible_model_versions') != expected:
        raise ValueError('Unsupported or missing compatible_model_versions')
    if current[:2] != fitted[:2] or current < fitted:
        raise ValueError('Model version is outside the compatibility range')
    core = array_hash(model_data, CORE_KEYS)
    for approved in reference.get('mean_corrected_models', []):
        if (isinstance(approved, dict)
                and approved.get('model_version') == meta.get('model_version')
                and approved.get('content_sha256') == full_hash
                and approved.get('compatibility_sha256') == core
                and meta.get('compatibility_sha256') == core):
            return
    if not reference.get('compatibility_sha256') or reference['compatibility_sha256'] != core:
        raise ValueError('Reconstruction arrays changed; parameter is incompatible')
    if meta.get('compatibility_sha256') != core:
        raise ValueError('Model compatibility hash is stale')
