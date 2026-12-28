"""Cross-check tests with a separate polynomial implementation and rank adjustment."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
def read(path):
    return pd.read_csv(ROOT/path, sep='\t')

def bh(p):
    p = np.asarray(p, dtype=float)
    if not np.all(np.isfinite(p) & (p >= 0) & (p <= 1)):
        raise ValueError('Invalid probability')
    order = np.argsort(p)
    raw = p[order] * len(p) / np.arange(1, len(p)+1)
    return np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])[np.argsort(order)]

def counts(m):
    # Exponentiate each binomial polynomial by multiplicity, then convolve over control counts.
    coeff = np.array([1.])
    units = 0
    for k,n in m.groupby('positive_controls').sites.sum().items():
        units += k*n
        one = np.polynomial.polynomial.polypow([1-k/20,k/20], int(n))
        coeff = np.convolve(coeff, one)
    obs = m.observed @ m.sites
    eligible = abs(20*np.arange(len(coeff))-units) >= abs(20*obs-units)
    np.testing.assert_allclose(coeff.sum(), 1, atol=1e-11,rtol=0)
    return m.sites.sum(), obs, units/20, coeff[eligible].sum()

data = read('reproducibility/inputs/focus_counts.tsv')
s = read('tables/support/S5_assembly_and_matching.tsv')
old = read('tables/support/S5_exploratory_adjustment.tsv')
original = read('tables/Table_S4_Matched_structural_outcomes.tsv')
cases = s[s.subset.ne('repair')].copy()
if len(cases)!=24 or len(old)!=42 or len(s)!=36:
    raise ValueError('Unexpected test counts')
for row in cases.itertuples():
    m = data[(data.cohort==row.cohort)&(data.outcome==row.outcome)]
    if row.subset=='identity':
        m = m[m.tier<=3]
    elif row.subset=='original':
        m = m[m.source=='original']
    else:
        raise ValueError(row.subset)
    np.testing.assert_allclose(counts(m), [row.sites,row.observed,row.expected,row.exact_p],
                               rtol=1e-10, atol=1e-12)
def compare(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-12)
for _,group in cases.groupby(['cohort','subset']):
    compare(bh(group.exact_p),group.q_six)
compare(bh(cases.exact_p),cases.q_24)
compare(bh(old.exact_p),old.q_42)
both = pd.concat([old,cases],ignore_index=True)
compare(bh(both.exact_p),both.q_66)
for (co,o), rows in s[s.subset!='identity'].groupby(['cohort','outcome']):
    whole = original[(original.selection==co)&(original.outcome==o)]
    cols = ['sites','observed','expected']
    compare(rows[cols].sum().values, whole[cols].iloc[0].values)
print('[PASS] Polynomial check of 24 tests, assembly partitions and 6/24/42/66 adjustments')
