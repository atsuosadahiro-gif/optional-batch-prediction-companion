if not __debug__: raise RuntimeError("Run without -O")
from fractions import Fraction as F
from math import factorial as fac,comb
# Machin identity, alternating lower/upper bounds
def atan(q,m):return sum((-1)**i*q**(2*i+1)/(2*i+1) for i in range(m))
lo,hi=F('3.1415926'),F('3.1415927')
assert lo<16*atan(F(1,5),10)-4*atan(F(1,239),11)
assert hi>16*atan(F(1,5),11)-4*atan(F(1,239),10)
def trig(x,r,n):return sum((-1)**i*x**(2*i+r)/fac(2*i+r) for i in range(n))
def bounds(a,b):
 x,y=lo*a/2,hi*b/2
 l=trig(x,1,10)/trig(x,0,11)
 u=trig(y,1,11)/trig(y,0,10)
 return l,u,l+lo*(1-b)/2,u+hi*(1-a)/2
K=[F('.42806'),F('.42808')]
B=[F('.36739'),F('.36740')]
for clas,ends in enumerate([K,B]):
 for i,t in enumerate(ends):
  a=(1+t)/2 if clas else t
  l,u,L,U=bounds(a,a)
  rhs=(1-2*t)/((2-clas)*t*(1-t))
  assert (hi*u*u/(4*L)<rhs if not i else lo*l*l/(4*U)>rhs)
x,_,L,U=bounds(*K)
k,j=K
b,e=B
_,_,V,W=bounds((1+b)/2,(1+e)/2)
c=F('1.789')
assert 2*L/(hi*j*(1-j))>F('2.09')**2
assert c**2<V/(hi*e*(1-e)) and W/(lo*b*(1-b))<F('1.8')**2
print('Machin, four derivative signs, c* and cf enclosures OK')
def check(name,u,v):
 assert u>v,name
 print(name,'strict margin %.9g'%float(u-v))
check('small batch',F('.96')**2/F('.9'),1)
check('upper endpoint',F('.46')*F('2.09')**2/2,1)
check('lower endpoint',F('.63')*c*c/2,1)
A=F('.09')*c*c/2
check('minority 1',F('1.7')**2*A,F('.4'))
check('minority 2',F('.3')**2*A,F('.012'))
check('cap squared',4*(1-e)*F('.95')*4*b*(1-e)*lo**2*c**2/64,F('1.04')**2)
check('classification squared',2*b*(1-e)*c*c,(F('1.15')+F('.04')*(1+e))**2)
check('minimizing R',2*F('.09')*F('.829')**2*x*x,F('.077'))
check('clipped squared',F('1.78')**2,F('.83')**2*8*(1+hi/4)/lo)
check('tilt optimizer',lo/(4+hi),F('.34')/F('.829'))
# At c_f, 2(P-R) = 1-(4-8b+4b^2)B = 1-(1-b)/(2b)
assert F('.13')<1-(1-b)/(2*b)<1-(1-e)/(2*e)<F('.15')
count=0
for h in range(4,65):
 for t in range((h+3)//4,3*h//4+1):
  for v in [F(1,h*h),F(1,7),F(1,2),F(9,10)]:
   a=(1-v)/(1+v)
   r=t*a/(h-t+1)
   if r>=1:continue
   Y=sum(comb(h,t-i)*a**i for i in range(t+1))/comb(h,t)
   assert 1-r**(t//2+1)-8*r*r/(h*(1-r)**2)<=Y*(1-r)<=1
   count+=1
print('exact lattice tails',count)

# Identical observations, opposite predictions. Enumerate every pure rule.
from itertools import product
nodes = [-1, F(-1,2), 0, F(1,2), 1]
laws = [[17,4,18,0,17],[14,16,0,12,14]]
def mean(weights, f):
    return sum(F(w,56)*f(x) for x,w in zip(nodes,weights))

cells = list(product([0,1], repeat=2))
def prob(x,i,j):
    return (x*x if i else 1-x*x)*(1+(2*j-1)*F(x,2))/2

batches, risks = [], []
for w, sign in zip(laws,[-1,1]):
    assert [mean(w,lambda x:x**k) for k in range(4)] == [1,F(-1,28),F(5,8),F(-1,112)]
    batch = [mean(w,lambda x:prob(x,i,j)) for i,j in cells]
    batches.append(batch)
    scores = [mean(w,lambda x:x*prob(x,i,j)) for i,j in cells]
    assert scores[1] == sign*F(9,896)
    risk = {(a,):mean(w,lambda x:(1-a*x)*F(1,2)) for a in [-1,1]}
    for rule in product([-1,1],repeat=4):
        risk[rule] = F(1,8)+(1-sum(a*s for a,s in zip(rule,scores)))/2
    assert risk[-1,1,-1,1] == F(15,32)
    best = min(risk.values())
    risks.append({r:v-best for r,v in risk.items()})
assert batches[0] == batches[1]
lower = min((risks[0][r]+risks[1][r])/2 for r in risks[0])
upper = max((d[-1,-1,-1,1]+d[-1,1,-1,1])/2 for d in risks)
assert lower == upper == F(9,1792)
print('two-prior minimax regret',lower)
