"""Run the two inspected exact producers and compare their expected outputs.

The producers are unchanged from the preceding verified revision.
Inspect this file and both producer scripts before running.
No network requests or private source files are used.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

base = Path(__file__).resolve().parent
records = []
for folder, script, output in [
    ('four_rows', 'constants_producer.py', 'constants_results.json'),
    ('collision', 'collision_cas.py', 'collision_cas_results.json'),
]:
    directory = base / folder
    subprocess.run([sys.executable, str(directory / script)], cwd=directory, check=True)
    actual = (directory / output).read_bytes()
    expected = (directory / ('expected_' + output)).read_bytes()
    if actual != expected:
        raise SystemExit('Output differs from the recorded bytes: ' + script)
    records.append({'producer': script, 'bytes_match': True,
                    'sha256': hashlib.sha256(actual).hexdigest()})
print(json.dumps({'status': 'PASS', 'exact_producers': len(records), 'outputs': records}, indent=2))
