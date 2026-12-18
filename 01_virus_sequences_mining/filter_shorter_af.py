#!/usr/bin/env python3
"""Filter native ANI rows using coverage of the shorter genome explicitly."""
import csv
import json
from decimal import Decimal
from pathlib import Path

WORK = Path(__file__).resolve().parent
with (WORK / 'ani.tsv').open(newline='') as f:
    reader = csv.DictReader(f, delimiter='\t')
    header = reader.fieldnames
    accepted, excluded = [], []
    for r in reader:
        assert Decimal(r['ani']) >= Decimal('0.95')
        af = r['qcov'] if int(r['qlen']) <= int(r['rlen']) else r['rcov']
        (accepted if Decimal(af) >= Decimal('0.85') else excluded).append(r)
for filename, rows in [('ani.shorter_af.tsv', accepted), ('ani.excluded_shorter_af.tsv', excluded)]:
    with (WORK / filename).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=header, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
summary = {'ANI_threshold': '0.95', 'shorter_AF_threshold': '0.85',
           'AF_rule': 'qcov if qlen <= rlen, otherwise rcov; native metrics unchanged',
           'raw_ANI_passing_directed_rows': len(accepted) + len(excluded),
           'eligible_directed_rows': len(accepted), 'excluded_directed_rows': len(excluded)}
(WORK / 'shorter_af_filter.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary))
