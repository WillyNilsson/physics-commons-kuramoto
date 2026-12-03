"""Exact algebra, integer optimum, and an independent small full-graph Hessian check."""
from fractions import Fraction
from sympy import I, Matrix, Symbol, expand


def algebra():
    p = [Symbol(f"p{j}", real=True) for j in range(4)]
    u, v = p[0]-p[2], p[3]-p[1]
    x, y = p[0]+p[2], p[1]+p[3]
    # This is s times the complex off-diagonal Fourier coefficient.
    coeff = sum(I**j * val for j,val in enumerate((p[0]*u,-p[1]*v,-p[2]*u,p[3]*v)))
    assert expand(coeff-(x*u-I*y*v)) == 0
    assert expand((u*u+v*v)**2-x*x*u*u-y*y*v*v
                  -2*u*u*v*v+4*u*u*p[0]*p[2]+4*v*v*p[1]*p[3]) == 0


def finite_bound():
    best = Fraction(0); maximizers = []
    for b in range(1,501):
        for a in range(b,1001-b):
            cap = (6*b+5*a+1)//2-2
            score = Fraction(cap,4*(a+b)-1)
            if score>best:
                best=score; maximizers=[]
            if score==best:maximizers.append((a,b,cap))
    assert best==Fraction(2743,3991) and maximizers==[(499,499,2743)]
    print(f"Finite ceiling {best}, attained at {maximizers}.")


def explicit_small_graph(m):
    # Multiply all Hessian weights by sqrt(m²+(m-r)²). For non-square roots
    # the same-corner weight is rounded DOWN to the neighboring integer.
    from math import isqrt
    r=(m-1)//2
    radius=isqrt(m*m+(m-r)**2)
    size=8*m
    lap=Matrix.zeros(size);degrees=[0]*size;forces=[0]*size
    for i in range(size):
        side,corner,local=i//(4*m),i//m%4,i%m
        for j in range(i+1,size):
            side2,c2,l2=j//(4*m),j//m%4,j%m
            offset=(c2-corner)%4
            if side==side2:
                if offset==2:continue
                weight=radius if offset==0 else 0
                # The two adjacent complete clusters cancel exactly at each vertex.
                torque=0
            else:
                if offset==2 or (offset==1 and (l2-local)%m>=r):continue
                weight=(m,-(m-r),-m,m-r)[offset]
                torque=(m-r,m,-(m-r),-m)[offset]
            degrees[i]+=1;degrees[j]+=1;forces[i]+=torque;forces[j]-=torque
            lap[i,i]+=weight;lap[j,j]+=weight;lap[i,j]-=weight;lap[j,i]-=weight
    assert set(degrees)=={5*m-1+r} and set(forces)=={0}
    # Grounded, exact LDL pivots certify positivity for the rounded-down matrix.
    A=lap[1:,1:]
    for k in range(A.rows):
        pivot=A[k,k]
        assert pivot>0
        if k+1<A.rows:
            col=A[k+1:,k]
            A[k+1:,k+1:]=A[k+1:,k+1:]-col*col.T/pivot
    print(f"Exact full-graph test passed for m={m}, degree={degrees[0]}.")


if __name__=='__main__':
    algebra()
    finite_bound()
    for m in (1,2,3,4):explicit_small_graph(m)
