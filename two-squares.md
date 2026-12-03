# The exact finite ceiling for two square orbits of phases

Consider a homogeneous unweighted Kuramoto network on a finite simple graph. Suppose its phases occupy two rotated squares: the angles of the first are \(j\pi/2\), each with \(a\) oscillators, and those of the second are \(\theta+j\pi/2\), each with \(b\) oscillators. The wiring is arbitrary. Strict stability means positivity of the energy Hessian modulo global rotation. The two integers \(a,b\) may differ.

**Theorem.** At a strictly stable equilibrium the minimum degree \(\delta\) satisfies
\[
\delta+1 < 3\min(a,b)+\tfrac52\max(a,b).
\]
When \(a=b=m\) the exact maximum is \(5m-1+\lfloor(m-1)/2\rfloor\). With at most 4,000 oscillators, even allowing different masses on the two squares, the maximum connectivity over this entire class is \(2743/3991\). An example attaining this fraction is already known. The upper bound applies also to graphs with no rotational symmetry.

### Proof of the upper bound

Use cyclic subscripts modulo four for the corners of each square. Relabel them so \(0\le\theta<\pi/2\). If \(\theta=0\), move all oscillators on each occupied angle together with different displacements at opposite angles. Between different angles the Hessian weights are zero or negative; there is no strict stability.

Average the adjacency matrix over all permutations within each phase block and simultaneous quarter turns of the eight blocks. Every conjugate adjacency matrix is an equilibrium on the same assigned phases, since shifting all phases by a constant preserves the equation. Each conjugate has degrees at least \(\delta\) and strictly positive Hessian on the complement of constants. Balance, the degree lower bound, and positive definiteness there survive averaging. It suffices to derive necessary conditions for this weighted matrix, whose entries are in \([0,1]\).

Write \(p_j\) for the edge density linking corner \(A_i\) to \(B_{i+j}\), and \(o_A,o_B\) for densities between opposite corners on each square. Set
\[
 U=p_0-p_2,\quad V=p_3-p_1,\quad X=p_0+p_2,\quad Y=p_1+p_3,\quad D=X+Y.
\]
Balance gives \(U\sin\theta=V\cos\theta\); same-square torques cancel. Rotating the whole first square relative to the second shows \(s=U\cos\theta+V\sin\theta>0\). Thus \(U=s\cos\theta>0,\ V=s\sin\theta>0,\ s^2=U^2+V^2\).

Consider the first discrete Fourier mode on the four corners of each square. Use block-constant perturbations \(v_{A,j}=\xi i^j,\ v_{B,j}=\eta i^j\). These modes have zero sum, and the real positive quadratic form remains positive on its complexification. In orthonormal block coordinates the \(2\times2\) Hessian has diagonal \(b s-2a o_A,\ a s-2b o_B\). The squared modulus of its off-diagonal is \(ab F^2\), where
\[
 F^2=X^2\cos^2\theta+Y^2\sin^2\theta .
\]
Indeed same-square neighbors at a quarter turn have zero cosine. Opposite corners have cosine \(-1\) and opposite Fourier sign. The four cross-block weights are \(p_0\cos\theta,-p_1\sin\theta,-p_2\cos\theta,p_3\sin\theta\), and their first Fourier coefficient has real part \(X\cos\theta\) and imaginary part \(-Y\sin\theta\).

Dropping the nonpositive \(o_A\) contribution from the first diagonal preserves positive definiteness. The determinant gives
\[
 2(b/a)o_B\,s < s^2-F^2
 =\frac{2U^2V^2}{s^2}\left(1-2Z\right),\qquad
 Z=\frac{p_0p_2}{V^2}+\frac{p_1p_3}{U^2}.
\]
Since \(U,V\le1\), \(Z\ge p_0p_2+p_1p_3\) and
\(s^3=(U^2+V^2)^{3/2}\ge(2UV)^{3/2}\ge2U^2V^2\).
Consequently \(p_0p_2+p_1p_3+(b/a)o_B<1/2\).
For \(x,y\in[0,1]\), \(x+y\le 1+xy\), so
\[
 D+(b/a)o_B<5/2.
\]
Exchanging the two diagonal roles gives \(D+(a/b)o_A<5/2\) as well. The averaged degree of a \(B\)-vertex is at most \(3b-1+b o_B+aD\) by counting its own corner and two adjacent corners. The analogous bound holds on \(A\). Choosing the smaller square proves the theorem.

### Attainment and the integer optimum

Take both squares to have \(m\) vertices per corner. Fill each corner as a clique and all adjacent pairs on the same square completely. Between squares, use complete pairs at offsets 0 and 3, empty pairs at offset 2, and an \(r\)-regular bipartite graph at offset 1, with \(r=\lfloor(m-1)/2\rfloor\) (for instance cyclic offsets \(0,\ldots,r-1\)). Set \(\tan\theta=1-r/m\). Balance holds at every vertex.

Apply the same four Fourier modes to the eight-dimensional block-constant subspace. Mode 0 has precisely the common rotation as kernel, since \(s>0\). Mode 2 has off-diagonal modulus \(m|U\cos\theta-V\sin\theta|<ms\). For modes 1 and 3 the strict determinant inequality is \(2r<m\), by the identity above with \(p_0=p_3=1,\ p_1=r/m,\ p_2=o_A=o_B=0\). On the remaining subspace of vectors with zero sum in every block, complete bipartite blocks have zero off-diagonal action. Each diagonal is \(m+ms\) after including its own clique, and the single partial bipartite block has operator norm at most \(r\sin\theta\). This gives strict positivity. Each vertex has degree \(5m-1+r\), the largest integer allowed by \(\delta+1<11m/2\).

For the overall finite maximum enumerate positive integers \(a,b\) with \(4(a+b)\le4000\). The integral upper bound is \(\delta\le \lceil 3\min(a,b)+5\max(a,b)/2\rceil-2\). Dividing by \(4(a+b)-1\) gives its unique unordered maximum at \(a=b=499\), where the construction attains it.

### Literature and scope

Canale established the eight-cluster lower bound and O’Keeffe describes the two rotated squares and their blow-ups. Our argument gives a converse for all wirings and arbitrary relative angles in this population class. It does not cover unequal populations *within* one square or phase profiles occupying other angles. We have not established priority for the converse. [Canale, 2022](https://arxiv.org/abs/2209.06362v3) · [O’Keeffe, October 2026, Sections III–IV](https://arxiv.org/html/2610.21271v1)
