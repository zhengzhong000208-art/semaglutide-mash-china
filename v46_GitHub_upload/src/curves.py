"""Cumulative clinical outcomes for Figures 2 and S3."""
import numpy as np
import pandas as pd
from engine35a import calc, draw, here, save

def main():
    d = draw(0)
    by_persistence = []
    by_efficacy = []
    for mode, borrow in [('fit', 1), ('continuous', 1), ('china', 1), ('fit', 0)]:
        increments = []
        result = calc(d, mode=mode, borrow=borrow, trace=increments).iloc[0]
        cumulative = np.vstack(([0., 0.], np.cumsum(np.asarray(increments)[:, 0, :], axis=0)))
        np.testing.assert_allclose(cumulative[10], [result.F4_10, result.LRE_10])
        if borrow:
            by_persistence.extend((mode, year, *row) for year, row in enumerate(cumulative[:46]))
        if mode == 'fit':
            by_efficacy.extend((borrow, year, *row) for year, row in enumerate(cumulative[1:46], 1))
    pd.DataFrame(by_persistence, columns=['mode', 'year', 'F4', 'LRE']).to_csv(here/'clinical_curves.csv', index=False)
    save('31_clinical_curves', pd.DataFrame(by_efficacy, columns=['borrow','year','F4_avoided','LRE_avoided']))

if __name__ == '__main__':
    main()
