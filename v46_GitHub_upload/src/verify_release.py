"""Regression checks against the rounded manuscript values."""
import os
import pandas as pd
from engine35a import here

clinical = pd.read_csv(next(here.glob('02_*.csv'))).set_index('model')
base = clinical.loc['基础']
for field, expected, precision in [
    ('stock', 8.04, 2), ('F4_10', 32.05, 2), ('LRE_10', 9.78, 2),
    ('F4_2040', 110401, 0), ('ICER', 14400, 0), ('budget_bn', 22.77, 2),
]:
    actual = base[field] / (1e6 if field == 'stock' else 1)
    assert round(actual, precision) == expected, (field, actual, expected)

persistence = pd.read_csv(here / 'persistence.csv').set_index('mode')
assert round(persistence.loc['fit:0.2:', 'NMB']) == 13377
assert round(persistence.loc['fit:0.1:', 'NMB']) == 12711
curves = pd.read_csv(here / 'clinical_curves.csv').query("mode=='fit'")
peak = curves.loc[curves.F4.idxmax()]
assert peak.year == 15 and round(peak.F4, 2) == 33.47

if not os.environ.get('MASH_QUICK'):
    ce = pd.read_csv(next(here.glob('13_*.csv')))
    assert round(100*ce.query("model=='基础' and GDP==1").p.item(), 2) == 98.33
    costs = pd.read_csv(next(here.glob('22_*.csv')))
    for path, expected in [('普通成人', 43.29), ('基层', 27.85), ('肥胖', 25.47)]:
        value = costs.query("qual=='文献' and policy=='仅检查' and share==0.25 and path==@path").totalYi.item()
        assert round(value/10, 2) == expected
    for name in ['1', '2', '3', '4', 'S1', 'S2', 'S3']:
        assert (here / f'Fig{name}.png').stat().st_size > 1000
print('Manuscript regression checks passed.')
