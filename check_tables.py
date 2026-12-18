from decimal import Decimal as D
from pathlib import Path
import csv,re
if not __debug__:raise RuntimeError
import sys
if len(sys.argv)>2: raise SystemExit("Usage: python3 check_tables.py [main.tex]")
s=Path(sys.argv[1]).read_text() if len(sys.argv)==2 else Path('table_values.txt').read_text()
rows={int(r['h']):r for r in csv.DictReader(open('bounds.csv'))}
assert sorted(rows)==list(range(2,40))
def display(h,k,v):
 for side in ('lo','hi'):
  z=D(rows[h][k+'_'+side+'_E16'])/10**16
  assert abs(z-v)<D(5).scaleb(v.as_tuple().exponent-1),(h,k,z,v)
for name,indices in [('Included lower endpoint',[12,14,16,18]),('Excluded upper endpoint',[11,13,15,17])]:
 line=next(x for x in s.splitlines() if x.startswith(name))
 vs=re.findall(r'0\.\d{6}',line)
 assert len(vs)==4
 for h,v in zip(indices,vs):display(h,'G',D(v))
seen=set()
for line in s.splitlines():
 if not re.match(r'^\d+ &',line):continue
 h,l,*v=line.replace('$','').removesuffix('\\\\').split(' & ')
 h=int(h)
 assert h not in seen and rows[h]['cutoff']==l and len(v)==6
 seen.add(h)
 for k,x in zip(['t','G','L','alpha','beta','width'],v):
  display(h,k,D(x.replace(r'\times10^{','e').replace('}','')))
assert seen==set(range(2,15))|{16,18}
print('Table 1: 8 endpoints. Table 2: 15 cutoffs and 90 values. All rounding checks passed.')
