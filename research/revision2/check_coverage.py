"""Verify the DLK1 coverage calculation using exact arithmetic and archived tables."""
from collections import Counter, defaultdict
from pathlib import Path
from math import comb, prod
from fractions import Fraction
from itertools import product, combinations
import csv

here = Path(__file__).resolve().parent
data = here.parent / 'source_data/peptides/source_data'

def read(name, sep='\t'):
    with name.open(encoding='utf-8-sig', newline='') as h:
        return list(csv.DictReader(h, delimiter=sep))

def rank(rows):
    pivots = {}
    for key in set(rows):
        v = list(map(Fraction,key))
        for j in sorted(pivots):
            if v[j]:
                v = [a-v[j]*b for a,b in zip(v,pivots[j])]
        if any(v):
            j = next(j for j,x in enumerate(v) if x)
            pivots[j] = [x/v[j] for x in v]
    return len(pivots)

reference = read(data/'incidence.tsv')
labels = list(reference[0])[1:]
members = defaultdict(set)
observed = set()
for row in read(data/'digest.tsv'):
    peptide = row['peptide'].replace('I','L')
    if len(peptide) >= 7:
        members[peptide].add(row['product'])
        if row['observed'].lower()=='true':
            observed.add(peptide)
matrix = {p:tuple(int(c in m) for c in labels) for p,m in members.items()}
filtered = {a['key']:tuple(int(a[c]) for c in labels) for a in reference}
assert len(labels)==10 and len(matrix)==123 and len(filtered)==99
assert all(matrix[k]==v for k,v in filtered.items())
assert len(observed)==6 and all(all(matrix[k]) for k in observed)
targets = [tuple(int(c.startswith(s)) for c in labels) for s in 'ACD']

def test(rows):
    r = rank(rows)
    return r, rank(rows+targets)==r

base = list(filtered.values())
assert test(base)==(8, False)
omitted = read(here/'omitted.csv', ',')
assert {a['key'] for a in omitted}==matrix.keys()-filtered.keys()
extra = [matrix[row['key']] for row in omitted]
groups = Counter(extra)
assert len(groups)==4 and set(groups.values())=={6}
for row,v in zip(omitted,extra):
    assert sum(v)==1 and row['kind']==labels[v.index(1)]
    assert int(row['length'])==len(row['key'])
for v in groups:
    print(labels[v.index(1)], test(base+[v]))
# Count the subsets via the multiplicities of each of the four observed row patterns.
totals = Counter()
for counts in product(range(7),repeat=4):
    selected = [v for v,n in zip(groups,counts) if n]
    r, ok = test(base+selected)
    totals[sum(counts),r,ok] += prod(comb(6,n) for n in counts)
assert sum(totals.values())==2**24
summary=read(here/'coverage.csv',',')
assert [int(a['k']) for a in summary]==list(range(25))
for a in summary:
    k = int(a['k'])
    sums = [sum(n for (m,r,c),n in totals.items() if m==k and cond(r,c))
            for cond in [lambda r,c:True,lambda r,c:c,lambda r,c:r==10]]
    assert sums==[int(a[t]) for t in ('subsets','classes','products')]
    assert sums==[comb(24,k),comb(24,k)-2*comb(12,k)+comb(6,k),
                  comb(24,k)-3*comb(12,k)+2*comb(6,k)]
print('Verified all',sum(totals.values()),'subsets.')
schedules=read(here/'schedule.csv',',')
assert len(schedules)==6
for label in ['segregated','balanced']:
    seen = []
    for row in schedules:
        if row['schedule']!=label:continue
        ix=list(map(int,row['zeroBasedRows'].split(',')))
        seen+=ix
        assert len(ix)==8
        for g in ['C042','D042','D045','C195']:
            assert sum(omitted[j]['kind']==g for j in ix)==int(row[g])
        result=test(base+[extra[j] for j in ix])
        assert result==(int(row['rank']),bool(int(row['recoverClasses'])))
        print(label,row['run'],result)
    assert sorted(seen)==list(range(24))
short = [v for k,v in matrix.items() if len(k)<=30]
print('Complete 7-30 digest',len(short),test(short))
assert not test(short)[1]
shared=[matrix[k] for k in observed]
assert rank(shared)==1
options=set(matrix.values())-set(shared)
for n in range(6):
    solutions=[c for c in combinations(options,n) if test(shared+list(c))[1]]
    if solutions:
        print('Minimum additions to measured panel',n,'solutions',len(solutions))
        print([[','.join(l for l,x in zip(labels,v) if x) for v in c] for c in solutions])
        break
assert n==5 and solutions
