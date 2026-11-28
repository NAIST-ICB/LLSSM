# Clinical-variable shape parameters

| Directory | Model | Parameters | PCs |
|---|---|---|---|
| `hoa/` | HOA FWLL-SSM | Age, BMI, left/right HOA severity | 95 |
| `non_hoa/` | non-HOA reference SSM | Age, BMI | 51 |

Use each parameter file with its corresponding model. From the repository root:

```cmd
python ssm/clinical_shape_simulation.py simulate --model ssm/models/hoa_auto_fwll_ssm_n560.npz --parameters ssm/parameters/hoa/age.npz --target 70 --output output/age70.npz
```

For representative category shapes, use `reconstruct --parameters ... --category ...`.
See [ssm/README.md](../README.md) for usage.

These files are covered by the
[Research-Only Data, Model, and Parameter License](../../DATA-MODEL-PARAMETER-LICENSE.md).
