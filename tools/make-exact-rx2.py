# Writes exact p-values of Fisher's test for 490 random m x 2 tables, by
# integer arithmetic: type, p-value, counts, row totals.
# Usage (from the package root):
#   python3 tools/make-exact-rx2.py > inst/tinytest/exact_rx2.txt
import random
from math import comb
from fractions import Fraction
random.seed(3)
T=Fraction(345254,10**12)
def exact(y,r):
    c=sum(y); st={0:{1:1}}
    for k,rk in enumerate(r):
        rest=sum(r[k+1:]); nx={}
        for a,d in st.items():
            for v in range(max(0,c-a-rest),min(rk,c-a)+1):
                e=nx.setdefault(a+v,{}); b=comb(rk,v)
                for q,n in d.items(): e[q*b]=e.get(q*b,0)+n
        st=nx
    o=1
    for a,b in zip(y,r): o*=comb(b,a)
    lim=o*(1+T); s=sum(q*n for q,n in st[c].items() if q<=lim)
    return Fraction(s,comb(sum(r),c))
def f2s(x):
    # decimal string with 17 digits, any exponent
    if x==0: return '0'
    e=0; n,d=x.numerator,x.denominator
    e=len(str(n))-len(str(d)); s=(n*10**(20-e))//d if 20-e>=0 else n//(d*10**(e-20))
    return '%se%d'%(s,e-20)
def emit(k,y,r): print(k,f2s(exact(y,r)),','.join(map(str,y)),','.join(map(str,r)))
for i in range(250):
    m=random.randint(2,8); r=[random.randint(1,12) for _ in range(m)]; p=random.random(); emit('mixed',[sum(random.random()<p for _ in range(k)) for k in r],r)
for i in range(120):
    m=random.randint(2,6); r=[random.randint(5,14) for _ in range(m)]; emit('smallp',[k if random.random()<.5 else random.randint(0,1) for k in r],r)
for i in range(60):
    m=random.randint(2,3); r=[random.randint(100,900) for _ in range(m)]; p=random.choice([.004,.05,.3]); emit('large',[sum(random.random()<p for _ in range(k)) for k in r],r)
for i in range(30):
    r=[random.randint(200,700) for _ in range(2)]; emit('extreme',[r[0]-random.randint(0,60),random.randint(0,60)],r)
for i in range(30):
    m=random.randint(15,24); r=[random.randint(1,3) for _ in range(m)]; y=[0]*m
    for j in random.sample(range(m),4): y[j]=1
    emit('manyrows',y,r)
