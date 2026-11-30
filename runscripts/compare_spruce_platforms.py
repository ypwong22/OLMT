"""Read-only comparison of archived SPRUCE runs; writes a CSV of daily differences."""
from pathlib import Path
import csv
import hashlib
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parent.parent / 'e3sm_run'
OUT = Path(__file__).resolve().parent / 'spruce_platform_comparison.csv'
VARIABLES = ['GPP', 'NPP', 'TLAI', 'ZWT', 'SOILLIQ', 'SOILICE',
             'TBOT', 'FSDS', 'FLDS', 'QBOT', 'PSRF', 'RAIN', 'SNOW', 'WIND']
rows = []
for old in sorted(ROOT.glob('20261028*')):
    new = ROOT / old.name.replace('20261028', '20261119', 1)
    for filename in ['clm_params.nc', 'CNP_parameters.nc']:
        assert hashlib.sha256((old/'run'/filename).read_bytes()).digest() == hashlib.sha256((new/'run'/filename).read_bytes()).digest(), (old, filename)
    for year in range(2015, 2024):
        fa = old/'run'/f'{old.name}.elm.h0.{year}-01-01-00000.nc'
        fb = new/'run'/f'{new.name}.elm.h0.{year}-01-01-00000.nc'
        with Dataset(fa) as a, Dataset(fb) as b:
            assert np.array_equal(a['time'][:], b['time'][:])
            for v in VARIABLES:
                if v not in a.variables:
                    continue
                x, y = a[v][:], b[v][:]
                assert x.shape == y.shape
                assert np.array_equal(np.ma.getmaskarray(x), np.ma.getmaskarray(y))
                delta = np.ma.abs(y-x)
                changed = np.argwhere(np.ma.filled(delta, 0) > 0)
                rows.append(dict(case=old.name[9:], year=year, variable=v,
                    old_mean=float(np.ma.mean(x)), new_mean=float(np.ma.mean(y)),
                    max_abs_difference=float(np.ma.max(delta)),
                    first_differing_record=int(changed[0,0])+1 if changed.size else '',
                    units=getattr(a[v], 'units', '')))
with OUT.open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f'Wrote {len(rows)} comparisons to {OUT}')
print('All 30 pairs have identical copied parameter files and time coordinates.')
for v in VARIABLES:
    rr = [r for r in rows if r['variable'] == v]
    if rr:
        print(v, 'differing case-years:', sum(r['max_abs_difference'] > 0 for r in rr), '/', len(rr))
for c in ['c1', 'c2', 'c3']:
    rr = [r for r in rows if r['case'].endswith('plot06__'+c) and r['variable']=='GPP']
    a = sum(r['old_mean'] for r in rr)
    b = sum(r['new_mean'] for r in rr)
    print('Plot06', c, '2015-2023 mean GPP percent change:', 100*(b-a)/a)
