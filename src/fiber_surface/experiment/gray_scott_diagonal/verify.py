"""Check reproduced meshes byte for byte and every recorded metric against the reference."""
import json
import math
import os
from pathlib import Path

out = Path(os.environ['GS_RUN'])
reference = json.loads(Path(__file__).with_name('reference.json').read_text())
actual = json.loads((out / 'metrics.json').read_text())
actual.pop('starting_mesh')  # Its absolute location is chosen for each submission.
differences = []


def compare(path, value, expected):
    if isinstance(expected, dict):
        for key in sorted(set(value) | set(expected)):
            if key not in value or key not in expected:
                differences.append(f'{path}.{key} only appears in one report')
            else:
                compare(f'{path}.{key}', value[key], expected[key])
    elif isinstance(expected, list) and len(value) == len(expected):
        for index, (item, baseline) in enumerate(zip(value, expected)):
            compare(f'{path}[{index}]', item, baseline)
    elif isinstance(expected, float):
        if not math.isclose(value, expected, rel_tol=1e-9, abs_tol=1e-14):
            differences.append(f'{path}: {value!r} vs {expected!r}')
    elif value != expected:
        differences.append(f'{path}: {value!r} vs {expected!r}')


compare('metrics', actual, reference)
report = dict(matches_reference=not differences, differences=differences)
(out / 'verification.json').write_text(json.dumps(report, indent=2) + '\n')
if differences:
    raise SystemExit('\n'.join(differences))
print('Four directed diagonal faces and all final mesh checksums and metrics match the recorded run.')
