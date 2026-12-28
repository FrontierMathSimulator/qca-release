"""Exact checks for the rank-five and recurrence papers. Python 3.10+, SymPy 1.14."""
from itertools import product, permutations
from indices import rank_five, same_rank_five
import sympy as s

if not __debug__:
    raise RuntimeError('Run without -O to enable mathematical checks.')

I=s.eye(5)
weights=[(i,j) for i in range(5) for j in range(5-i)]
F=s.Matrix([[int(b in ((i+1,j),(i-1,j+1),(i,j-1))) for b in weights] for i,j in weights])
keep=[weights.index(w) for w in [(0,0),(3,0),(0,3),(1,1),(2,2)]]
assert F*F.T==F.T*F
full=F**3-2*F*F.T+s.eye(15)
assert full.extract(keep,[i for i in range(15) if i not in keep])==s.zeros(5,10)
A=full.extract(keep,keep)
B=A.T
C=A*B-I
D=A*A-B
L=[I,A,B,C,D]
assert A==s.Matrix([[int(c) for c in row] for row in ('01000','00101','10010','01011','00110')])
assert all(v>0 for v in A**6) and A.det()==-2
assert A**5==D*(2*I+A+4*C)
assert (I+D)**3==I+3*D+3*D**2+D**3 and all(v>0 for v in (I+D)**3)
def combine(mats,coeff):
    return sum((k*M for k,M in zip(coeff,mats)),s.zeros(mats[0].rows))

# All products are read from their unit row, then checked on every row.
G=s.Matrix([[0,1,0],[1,1,1],[0,1,1]])
small=[s.eye(3),G,G,G*G-s.eye(3),G*G-G]
assert [M[0,0] for M in small]==[1,0,0,0,1]
assert G.row(0)==s.eye(3).row(1)
assert (small[4]-s.eye(3)).row(0)==s.eye(3).row(2)
u,v,t=s.symbols('u v t')
f=u**3+u**2-2*u-1
g=v*v+v+2
linear=[s.Integer(1),1+u,1+u,u**2+2*u,u**2+u]
quadratic=[s.Integer(1),v,-1-v,s.Integer(1),s.Integer(-1)]
for i,j in product(range(5),repeat=2):
    row=L[i].row(j)
    assert min(row)>=0
    assert L[i]*L[j]==combine(L,row)
    assert small[i]*small[j]==combine(small,row)
    for col,poly,z in [(linear,f,u),(quadratic,g,v)]:
        assert s.rem(col[i]*col[j]-sum(a*b for a,b in zip(col,row)),poly,z)==0
for P in [A,G]:
    assert s.expand(P.charpoly(t).as_expr()-f.subs(u,t-1)*g.subs(v,t)**int(P==A))==0
    j=int(P==A)
    assert (P.trace(),(P*P).trace(),(P*P.T).trace())==(2-j,6-3*j,6+4*j)
    print('action of rank',P.rows,'characteristic polynomial',s.factor(P.charpoly(t).as_expr()))
assert not any(a*a+b*b+c*c==7 for a,b,c in product(range(3),repeat=3))
assert all(any(x*x+y*y+z*z==q for x,y,z in product(range(3),repeat=3)) for q in [0,1,2,3,4,5,6])
# Exhaust symmetric three-vertex alternatives up to relabeling.
possible=set()
for a,b,c,i,j,k in product(range(3),repeat=6):
    if a+b+c!=2 or a*a+b*b+c*c+2*(i*i+j*j+k*k)!=6: continue
    M=s.Matrix([[a,i,j],[i,b,k],[j,k,c]])
    if M.det()==-1 and sum(q>0 for q in (i,j,k))>=2:
        possible.add(tuple(M))
assert possible=={tuple(G.extract(p,p)) for p in permutations(range(3))}
def coeffs(expr,z,n):
    return [s.expand(expr).coeff(z,i) for i in range(n)]
P=s.Matrix([coeffs(a,u,3)+coeffs(b,v,2) for a,b in zip(linear,quadratic)])
assert abs(P.det())==7
assert all((a.subs(u,2)-b.subs(v,3))%7==0 for a,b in zip(linear,quadratic))
assert f.subs(u,2)%7==g.subs(v,3)%7==0
w=1+u+u**2
assert s.resultant(f,w,u)==7
assert {pow(3,j,7) for j in range(6)}==set(range(1,7))
assert {pow(2,j,7) for j in range(3)}=={1,2,4}
assert s.rem(u*(u**2+u-2)-1,f,u)==0 and s.rem((1+u)*(2-u**2)-1,f,u)==0
print('coordinate lattice index',abs(P.det()),'norm of w',s.resultant(f,w,u))

intervals=[(124,125),(-45,-44),(-181,-180)]
intervals=[(s.Rational(a,100),s.Rational(b,100)) for a,b in intervals]
assert all(f.subs(u,a)*f.subs(u,b)<0 for a,b in intervals)
for i,j in product((-1,1),repeat=2):
    upper=sum(max(abs(a)**i,abs(b)**i)*max(abs(1+a)**j,abs(1+b)**j) for a,b in intervals)
    print('corner',i,j,'trace bound',upper)
    assert upper<6
M=s.Matrix([coeffs(s.rem(u**i*u,f,u),u,3) for i in range(3)])
Q=s.Matrix(3,3,lambda i,j:(M**(i+j)).trace())
assert list(Q.inv().diagonal())==[1,s.Rational(2,7),s.Rational(2,7)]
short=set()
for a,b,c in product(range(-2,3),range(-1,2),range(-1,2)):
    r=s.Matrix([a,b,c])
    if 0<(r.T*Q*r)[0]<=5: short.add((a,b,c))
expected={(1,0,0),(0,1,0),(-2,0,1),(-1,1,1)}
assert short==expected|{tuple(-a for a in z) for z in expected}
assert s.rem(u*(u*u+u-1)-(1+u),f,u)==0
print('short vectors',sorted(short))

# Construct the rank-three product b explicitly. Multiplication by 1+D
# annihilates the quadratic component. Check x^2=(1+D)b integrally.
K=(I+D)
assert K.rank()==3
# For y=0 on the quadratic component, y=(1+D)b is possible there after squaring.
preimages=[]
for row in [s.Matrix([[1,0,0,0,1]]),s.Matrix([[-1,0,0,1,0]]),s.Matrix([[1,1,1,0,0]])]:
    assert (row*P)[0,3:]==s.zeros(1,2)
    preimages.append(row)
N=s.Matrix.vstack(*preimages)
assert abs(N.extract(range(3),[0,1,3]).det())==1
embed=N*K
proj=embed.extract(range(3),[0,1,3]).inv()
lift=proj*N
def conv(a,b):
    return a*combine(L,b)
for a,b in product(preimages,repeat=2):
    c=conv(a,b)
    z=c.extract([0],[0,1,3])*lift
    assert all(t.is_integer for t in z) and z*K==c and (z*P)[0,3:]==s.zeros(1,2)
print('singular lattice basis: 9/9 products lift integrally')
# Independent check of the two-site test on the finite box.
keys={}
hits=0
for r in product(range(5),repeat=5):
    if sum(r[1:])==0: continue
    a=s.Matrix([r])
    R=a*P
    h,k=R[3],R[4]
    delta,beta,image=rank_five(r)
    assert delta==tuple(R[:3]) and beta==(h,k)
    assert same_rank_five(r,(r[0],r[2],r[1],r[3],r[4]))
    conj=min((h,k),(-h,-k),(h-k,-k),(k-h,k))
    key=tuple(R[:3])+conj
    sq=tuple(conv(a,a))
    sig=min(sq,(sq[0],sq[2],sq[1],sq[3],sq[4]))
    assert keys.setdefault(key,sig)==sig
    hits+=1
assert len(set(keys.values()))==len(keys)
print(hits,'site vectors,',len(keys),'two-site classes')
for i in range(1,501):
    assert 'sqrt' in rank_five([i,0,0,0,i])[2]
    assert 'index-three' in rank_five([i+1,0,0,0,i])[2]
assert rank_five([0,1,0,0,0])[2]=='S'
assert rank_five([0,0,1,0,0])[2]=='S'
print('All exact checks passed.')
