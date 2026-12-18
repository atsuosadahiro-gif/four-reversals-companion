"""Finite rational certificate. Run with Python 3. All comparisons and proposed contacts are exact."""
from fractions import Fraction as Q
from math import comb
import csv,sys
if not __debug__: raise RuntimeError("Enable assertions")
interior=set(range(2,15))|{16,18}
def J(h,i,x):return comb(h,i)*(2+x)**i*(2-x)**(h-i)/4**h
def val(h,l,x):
 # (1+x) gain and derivative
 n=2*h+1
 B=sum(J(h,i,x) for i in range(l))
 d=0*x if l==h+1 else -h*J(h-1,l-1,x)/4
 c=sum(comb(h,i)*3**(h-i) for i in range(l))
 c=Q(c,4**h)
 return c*x-B*x**n,c-n*x**(n-1)*B-d*x**n
def root(h,l):
 # Integer sign of (1+x)N'(x)-N(x) at x=u/v.
 c=sum(comb(h,i)*3**(h-i) for i in range(l))
 n=2*h+1
 u=0
 for r in range(1,49):
  v=1<<r
  u=2*u+1
  a,b=2*v+u,2*v-u
  S=sum(comb(h,i)*a**i*b**(h-i) for i in range(l))
  D=-h*comb(h-1,l-1)*a**(l-1)*b**(h-l) if l<=h else 0
  # B=S/(4^h v^h), B'=D/(4^h v^(h-1))
  sign=c*v**(n+h)-u**(n-1)*((n*v+(n-1)*u)*S+(v+u)*u*D)
  if sign<=0:u-=1
 return Q(u,1<<48)
def certify(h):
 # independently select winner
 bets=[]
 for l in range(1,h+2):
  t=root(h,l)
  assert Q(0)<=t<=Q(1)
  v,d=val(h,l,t)
  bets.append((v/(1+t),l,t))
 L,l,t=max(bets)
 E=Q(4**h-sum(comb(h,i)*3**min(i,h-i) for i in range(h+1)),2*4**h)
 if L<=E:
  L=E;l=0
  assert h not in interior
 else:
  assert h in interior
  # strict comparison in K=h against critical odds for K<h
  lo=t-Q(1,10**10);hi=t+Q(1,10**10)
  for i in range(h+1):
   def bounds(j):
    return (lo**(2*h)*(2+lo)**j*(2-hi)**(h-j)-3**(h-j),
            hi**(2*h)*(2+hi)**j*(2-lo)**(h-j)-3**(h-j))
   sign=1 if i>=l else -1
   U=min(sign*v for v in bounds(i))
   V=min(-sign*v for v in bounds(h-i))
   assert U>0 and U+((2-lo)/(2+lo))**h*min(0,V)>0
  # exact isolator
  for x,sgn in [(t-Q(1,10**10),1),(t+Q(1,10**10),-1)]:
   v,d=val(h,l,x)
   assert 0<x<1 and sgn*((1+x)*d-v)>0
 # tangent check on both endpoints. l=0 constant zero
 for _,k,y in bets:
  if k==l:continue
  if not l:
   v,d=val(h,k,Q(1))
   if v==2*E:y=Q(1)
  v,d=val(h,k,y)
  assert L>v-y*d and (2*L>v+(1-y)*d or (not l and 2*L==v+(1-y)*d))
 return l,E
class I:
 def __init__(self,l,r=None):
  self.l=Q(l);self.r=Q(r) if r!=None else self.l
  assert self.l<=self.r
 def __add__(self,y):
  y=iv(y);return I(self.l+y.l,self.r+y.r)
 __radd__=__add__
 def __neg__(self):return I(-self.r,-self.l)
 def __sub__(self,y):return self+-iv(y)
 def __rsub__(self,y):return -self+y
 def __mul__(self,y):
  y=iv(y);v=[a*b for a in (self.l,self.r) for b in (y.l,y.r)]
  return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,y):
  y=iv(y);assert y.l*y.r>0
  return self*I(1/y.r,1/y.l)
 def __pow__(self,n):
  z=I(1)
  for _ in range(n):z=z*self
  return z
def iv(y):return y if isinstance(y,I) else I(y)

def local(h,l):
 # Stationary root bracket by exact bisection
 lo,hi=Q(0),Q(1)
 for _ in range(90):
  x=(lo+hi)/2
  v,d=val(h,l,x)
  if (1+x)*d>v:lo=x
  else:hi=x
 assert 0<lo<hi<1
 for y,orientation in [(lo,1),(hi,-1)]:
  v,d=val(h,l,y)
  assert orientation*((1+y)*d-v)>=0
 t=I(lo,hi)
 n=2*h+1
 def jet(x):
  # A, A', A'' from binomial CDF
  B=sum(J(h,i,x) for i in range(l))
  D=-h*J(h-1,l-1,x)/4 if l<=h else I(0)
  DD=D*(I(l-1)/(2+x)-I(h-l)/(2-x))
  return (x-x**n*B,1-n*x**(n-1)*B-x**n*D,
          -n*(n-1)*x**(n-2)*B-2*n*x**(n-1)*D-x**n*DD)
 a=-jet(I(-1))[0];b=jet(I(1))[0]
 A,_,A2=jet(t);Am,Am1,_=jet(-t)
 m=(A+a)/(1+t);L=m-a;j=(b-Am)/(1+t)
 F=L-b+j
 H2=A2/(1+t);D1=(Am1-j)/(1+t)
 e=1 if 2*m.r<1 else -1
 assert (e==-1)==(h in (11,13))
 assert (e*(1-2*m)).l>0 and F.l>0 and H2.r<0
 alpha=e*(1-2*m)/F
 beta=(e*(j-m)*alpha-D1**2*alpha**2/(2*H2))/F
 assert (e*beta).l>0
 def majority(x):
  return sum((2 if 2*i>h else 1)*J(h,i,x) for i in range((h+1)//2,h+1))/2
 G=t*(majority(t)-majority(I(-1)))/(1+t)
 width=F/(1+((2+t)/(2-t))**h)
 assert 0<G.l and G.r<(L-width).l and width.l>0
 return [G,L,t,alpha,beta,width]

def units(x):
 d=10**16
 a=x.l*d//1;b=-(-x.r*d//1)
 assert b-a<=2
 return [a,b]
G={};L={}
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow(['h','cutoff']+[k+'_'+j+'_E16' for k in 'G L t alpha beta width'.split() for j in ('lo','hi')])
for h in range(2,40):
 l,E=certify(h)
 r=local(h,l) if l else [I(E),I(E),I(1)]
 G[h],L[h]=r[:2]
 w.writerow([h,l or 'end']+[v for x in r for v in units(x)]+['']*(12-2*len(r)))
assert 241**2*Q(3,4)**40<1 and 247**2*3<241**2*4
drops=(11,13,15,17)
for h in range(2,39):
 if h in drops: assert G[h+1].r<G[h].l
 elif h>=19 and h%2: assert G[h].l==G[h].r==G[h+1].l==G[h+1].r
 else: assert G[h].r<G[h+1].l
for k in drops:
 assert G[k-1].r<G[k+1].l and G[k].r<G[k+2].l
 if k<17:assert G[k].r<G[k+3].l
assert G[12].r<Q(46,100)<G[11].l and Q(46,100)<L[10].l
