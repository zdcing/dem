#!/usr/bin/env python3
"""Verify files supplied in the source bundle; extra build/results files are ignored."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
manifest = json.loads((root / 'tools' / 'BUNDLE_SHA256.json').read_text(encoding='utf-8'))
bad = []
for relative, expected in manifest.items():
    path = root / relative
    if not path.is_file():
        bad.append(relative + ': missing')
    elif hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        bad.append(relative + ': changed')
for message in bad:
    print(message)
print('{} checked, {} mismatches'.format(len(manifest), len(bad)))
raise SystemExit(bool(bad))
