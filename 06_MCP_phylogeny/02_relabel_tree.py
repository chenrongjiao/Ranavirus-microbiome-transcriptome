#!/usr/bin/env python3
"""Reproduce the two reference-label substitutions from the original audit."""
import argparse
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--tree', required=True, type=Path)
p.add_argument('--out', required=True, type=Path)
args = p.parse_args()
text = args.tree.read_text(encoding='utf-8')
for old, new in {'REF_MF359927': 'REF_HAP08_shared',
                 'REF_HQ684746': 'REF_HAP19_shared'}.items():
    if text.count(old) != 1:
        raise ValueError(f'Expected exactly one occurrence of {old}')
    text = text.replace(old, new)
args.out.parent.mkdir(parents=True, exist_ok=True)
with args.out.open('x', encoding='utf-8') as handle:
    handle.write(text)
print('Reference labels updated; topology and branch lengths unchanged:', args.out)
