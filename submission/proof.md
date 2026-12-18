# Sharp endpoint laws for XOR with quantum memories

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90294 / Partial solution / 18 December 2026

## 1. The extremal function

Let $X_1,X_2$ be independent uniform bits, with the two
bit–memory pairs in a product state. Each memory is arbitrary
finite dimensional, with conditional states $\rho_0,\rho_1$.
Use bits for information and entropy, $\ln$ for natural logs. Write
$$
 x=I(X_1:B_1),\quad y=I(X_2:B_2),\quad
 J_{12}=I(X_1\oplus X_2:B_1 B_2).
$$
Let $M(x,y)$ be the supremum of $J_{12}$ over such choices,
including all memory dimensions. For binary entropy $h$ write
$p_x=h^{-1}(x)\in[0,1/2]$, $u*v=u+v-2uv$, and
$$
 F(x,y)=h(p_x*p_y),\qquad G(x,y)=x+y-F(x,y).
$$
Hirche and Reeb [1, Conjecture VII.1], the question in [2,3],
would give $M=G$ when $x+y\le1$. This paper bounds the possible
excess **relative to the small quantity $G$**.

**Theorem.** Put $T=\max(x,y)$. As $T\downarrow0$, uniformly for
all positive $x,y$,
$$
       1\le \frac{M(x,y)}{G(x,y)}
          \le 1+O\!\left(\frac1{\ln(1/T)}\right).              \tag{1}
$$
For any fixed $0<\kappa\le1$ there exists $\eta=\eta(\kappa)>0$
such that, if $\min(x,y)\ge\kappa T$, then
$$
       1\le\frac{M(x,y)}{G(x,y)}\le 1+O_\kappa(T^\eta).        \tag{2}
$$
In particular $M(x,x)\sim 2x/\log_2(1/x)$, and in (2) one may
use the conjectured expression through every fixed inverse-log
order. Section 8 gives a necessary concentration property of
both memories for asymptotic equality. The memories need not be
identical, even at $x=y$.

Equivalently, let $L(s,t)$ be the infimum of the conditional XOR
entropy with **conditional** input entropies $s,t$. At the two ends,
$$
        1-L(1-x,1-y)=x+y-L(x,y)=M(x,y).
$$
Thus (1) and (2) address both branches. They neither prove the
pointwise conjecture nor imply an exact equality neighborhood.

\newpage

## 2. Normalization and prior bounds

The first identity for $L$ follows by definition. The second
uses the duality of [1, §IV.A, especially (43)–(46)]. For a
pair of channels of conditional entropies $s,t$, their duals
have conditional entropies $1-s,1-t$, and their XOR conditional
entropy differs from the original by $1-s-t$. Applying this
in each direction gives $L(s,t)=s+t-1+L(1-s,1-t)$ without
assuming the original channels symmetric or any infimum attained.

Two pure-output channels attain $J_{12}=G(x,y)$ [1, §VII.A].
Directly, take the two vectors
$\sqrt{1-p_x}|0\rangle\pm\sqrt{p_x}|1\rangle$ and likewise
for $y$. The average-state entropies are $x,y$; conditioned on
either parity, the equiprobable pair of tensor-product vectors
has overlap $(1-2p_x)(1-2p_y)$. Its mixture has entropy $F(x,y)$.
If an input information vanishes, its bit is independent of its
memory, so $J_{12}=0$.

The single-channel entropy gain on the diagonal is $x-J_{12}$.
A bound keeping a positive fraction of $x$ in this gain
would not identify the first surviving term in $J_{12}$.
See [1, §VI] for general lower bounds on the conditional entropy.
A recent abstract [4] reports a uniform linear gain bound and the
classical- or pure-partner cases. We make no priority claim for
such results or for blocklength consequences. Related exact
order-two identities [5] concern a different entropy. The
depolarizing result in [6, Theorem 2] is an output-entropy bound;
its Proposition 30 compares partial pinchings. Here both inputs
may have noncommuting mixed outputs.

**Scalar properties.** We use separate convexity of $F$, the
classical Mrs. Gerber inequality [1, Eq. (20)]. Consequently
$G$ is separately concave. It is nonnegative, vanishes on the
axes, is nondecreasing and satisfies $G(x,y)\le\min(x,y)$.
Indeed $G$ is the conditional entropy of either of two independent
Bernoulli bits of entropies $x,y$ given their parity. Monotonicity
also follows by differentiating $F$: the derivative in $x$ is
$(1-2p_y)h'(p_x*p_y)/h'(p_x)$, in $[0,1]$ in the interior.

For later use, writing $u=p_x,v=p_y$ and $w=u*v$,
conditioning on the actual value of the parity gives
$$
 G(x,y)= w\,h\!\left(\frac{u(1-v)}{w}\right)
                 +(1-w)h\!\left(\frac{uv}{1-w}\right),       \tag{3}
$$
with zero-weight terms omitted. In particular
$G(x,x)\ge 2p_x(1-p_x)\ge p_x$, and $G(x,x)\sim2p_x$
as $x\downarrow0$. Also $p_x\sim x/\log_2(1/x)$ by inversion.

\newpage

## 3. A spectral probability law

For one channel put $A=(\rho_0+\rho_1)/2$, $D=(\rho_0-\rho_1)/2$.
On the support of $A$ write
$$
             D=A^{1/2} C A^{1/2},\qquad -I\le C\le I .
$$
Indeed $-A\le D\le A$; both outputs vanish on the discarded
kernel. Choose an eigenbasis of $A$ with positive eigenvalues
$\lambda_i$. Define a random variable $U$ with atoms
$$
 u_{ij}=\frac{\min(\lambda_i,\lambda_j)}{\lambda_i+\lambda_j},
 \qquad
 w_{ij}=\frac{\lambda_i+\lambda_j}{2}|C_{ij}|^2 .              \tag{4}
$$
These use **ordered** pairs. Their total mass is
$\operatorname{Tr}(AC^2)\le1$; put any missing mass at zero.
The law is independent of basis choices within eigenspaces by
summing squared block norms.

**Lemma.** For $J=I(X:B)$,
$$
 \mathbb E\,l(U)\le J\le \mathbb E\,h(U),\qquad
 l(u)=\frac{u(1-u)}{1-2u}\log_2\frac{1-u}{u},                \tag{5}
$$
continuously extended by $l(0)=0,\ l(1/2)=1/(2\ln2)$.
For two channels take their laws independently. Then
$$
               J_{12}\le \mathbb E\,G(h(U_1),h(U_2)).         \tag{6}
$$

**Proof.** Set
$M_s=A(A+sI)^{-1}$, $m_i=\lambda_i/(\lambda_i+s)$ and
$T_s=M_s^{1/2} C M_s^{1/2}$. In nats the entropy difference is
$$
 (\ln2)J=-\frac12\int_0^\infty\ln\det(I-T_s^2)\,ds
        =\sum_{k\ge1}\frac1{2k}\int_0^\infty
                          \operatorname{Tr}(T_s^{2k})\,ds .    \tag{7}
$$
Indeed integrate $\ln\det(A+sI)$ minus the average of
$\ln\det(A\pm D+sI)$ first up to a finite cutoff. The primitive
of $\ln(s+\lambda)$ is $(s+\lambda)\ln(s+\lambda)-(s+\lambda)$;
upper terms cancel in the limit by equal traces and dimensions.
The lower endpoint includes zero eigenvalues by continuity.
Factoring out $A+sI$ gives the determinant formula. Since
$\|T_s\|<1$ for $s>0$, expand and use nonnegative convergence.
The $k=1$ term divided by $\ln2$ equals $\mathbb E\,l(U)$ by
integrating $m_i m_j$ (at equal eigenvalues the integral is
$\lambda_i$).

\newpage

## 4. The trace comparison and the XOR law

For every integer $k\ge1$,
$$
             \operatorname{Tr}(T_s^{2k})
                \le \sum_{i,j}|C_{ij}|^2 m_i^k m_j^k .         \tag{8}
$$
To see this, dilate $C$ to a self-adjoint unitary
$$
             R=\begin{pmatrix} C&\sqrt{I-C^2}\\
                               \sqrt{I-C^2}&-C\end{pmatrix},
           \qquad B=M_s\oplus0 .
$$
Then $T_s\oplus0=B^{1/2}RB^{1/2}$. Applying the
Araki–Lieb–Thirring inequality [7, Eq. (3)] to $B,RBR$
gives
$$
 \operatorname{Tr}\big[(B^{1/2}(RBR)B^{1/2})^k\big]
              \le \operatorname{Tr}\big[B^k R B^k R\big].
$$
This is (8), including singular $B$.

For $a=\lambda_i,b=\lambda_j$, the sum of the scalar integrals
in (8) with coefficients $1/k$ is
$$
 \int_0^\infty\ln\frac{(s+a)(s+b)}{s(s+a+b)}\,ds
    =(a+b)\,h\!\left(\frac{a}{a+b}\right)\ln2 .
$$
Use the same primitive as in (7). This proves the upper bound
in (5).

The XOR channel has average $A_1\otimes A_2$ and half-difference
$D_1\otimes D_2$, hence contraction $C_1\otimes C_2$.
To compute its spectral expectation, sample an ordered pair
from each input using (4). For nonmissing pairs flip their
orientations independently and uniformly; this preserves each
law by Hermiticity. Equivalently sort each pair into large and
small eigenvalues first and then take random orientations.
For fractions $u,v$ the product weight relative to the input
weight product is
$$
  2(1-u*v)\ \text{for like orientations},\qquad
  2(u*v)\ \text{for opposite orientations}.
$$
This follows by replacing $a+b$ and $c+d$ in the two inputs by
$ac+bd$ in the product. Ties give the same value either way.
The product fraction, up to reflection about $1/2$, is
$uv/(1-u*v)$ or $u(1-v)/(u*v)$, respectively. Thus the average
of its entropy with this reweighting is precisely (3).
Missing mass on either side contributes zero. Applying (5) to
the product proves (6).

**Warning about direction.** It would be incorrect to substitute
$J$ for $\mathbb E h(U)$ in Jensen's inequality without a loss
estimate. For $A=I/2$ and $C=\operatorname{diag}(c,-c)$,
$\mathbb E h(U)=c^2$ while $J=1-h((1-c)/2)$, strictly smaller
for sufficiently small positive $c$.

\newpage

## 5. A finite estimate and arbitrary imbalance

For $0\le u\le1/2$ we have
$$
 l(u)\ln2\ge u,\qquad
 0\le (h(u)-l(u))\ln2\le-\ln(1-u)\le 2u .                   \tag{9}
$$
Indeed $\ln r\ge1-1/r$ for $r=(1-u)/u$. Also
$h(u)\ln2=-\ln(1-u)+u\ln r$, and $l(u)\ln2\ge u\ln r$.
Nonnegativity of the difference follows from the scalar series
in §4 and its first term. In particular $h\le3l$.

Fix $0<\tau<1/2$, put $Y_i=h(U_i)\mathbf1_{\{U_i\le\tau\}}$
and $m_i=\mathbb E Y_i$ (hereafter these means are unrelated to
the resolvent entries of §3). Then
$$
 m_i\le (1+\epsilon_\tau) J_i,\qquad
 \epsilon_\tau=\frac1{(1-\tau)\ln((1-\tau)/\tau)},           \tag{10}
$$
where $J_1=x,J_2=y$. This uses $-\ln(1-u)\le u/(1-u)$ and
$l(u)\ln2\ge u\ln((1-u)/u)$. Also $\Pr(U_i>\tau)\le
(\ln2)J_i/\tau$. Using $G(a,b)\le\min(a,b)$ and independence,
the two discarded tails in (6) together cost at most
$6(\ln2)xy/\tau$ by (9). Thus
$$
 \begin{aligned}
 J_{12}&\le \mathbb E G(Y_1,Y_2)+6(\ln2)xy/\tau\\
       &\le G(m_1,m_2)+6(\ln2)xy/\tau\\
       &\le (1+\epsilon_\tau)^2 G(x,y)+6(\ln2)xy/\tau .
 \end{aligned}                                                \tag{11}
$$
The last two steps are separate Jensen and concave scaling
from zero in each coordinate (if a mean decreases, use
monotonicity).

By separate concavity, $G(x,y)\ge(xy/T^2)G(T,T)$, regardless
of which information is smaller. Hence
$$
              \frac{xy}{G(x,y)}\le \frac{T^2}{p_T}
                               =O(T\ln(1/T)).
$$
Taking $\tau=\sqrt T$ for small $T$ proves (1). The power
estimate (2) will require exploiting the Jensen gap, rather than
dropping it, and recovering part of the higher terms in (7).

\newpage

## 6. Curvature on the relevant scale

Set $p=p_T$. As $T\downarrow0$,
$$
    \frac{G(Ta,Tb)}p \ \longrightarrow\
         \Psi(a,b)=(a+b)h(a/(a+b))                            \tag{12}
$$
in $C^2$ on compact rectangles in $(0,\infty)^2$.

Indeed $u(a)=p_{Ta}/p$ tends uniformly to $a$ there by the
inverse asymptotic of §2. Differentiating $h(pu)=Ta$ gives
$u'=T/(p h'(pu))\to1$ and
$u''=-p h''(pu)(u')^2/h'(pu)\to0$ uniformly, using
$h'(v)=\log_2((1-v)/v)$ and
$h''(v)=-1/((\ln2)v(1-v))$. Use (3) with the two probabilities
$pu(a),pu(b)$. Its first term divided by $p$ converges in $C^2$
to $\Psi$. In the second term the entropy argument is $p^2$
times a function bounded above and away from zero with bounded
first two derivatives. Thus that term and its first two derivatives
are $O(p^2\ln(1/p))$ before division, proving (12).

From now on assume $x,y\in[\kappa T,T]$. Take $\tau$ sufficiently
small, fixed depending only on $\kappa$. We may work with
$$
               \kappa T/2\le m_i\le 2T.                     \tag{13}
$$
Indeed if, for instance, $m_1<x/2$, (10) and (12) show that
$G(m_1,m_2)\le G(x,y)-c_\kappa p$ for small $T$. To see the
uniform margin, $\Psi(a,b)-\Psi(a/2,b)$ is strictly positive
on $[\kappa,1]^2$; increasing $b$ to $(1+\epsilon_\tau)b$
in the second term preserves a positive minimum for small $\tau$.
The tail in (11) is $o(p)$. This also excludes such means for
any asymptotically maximizing sequence. The other case is
symmetric.

Write $v(t)=(t-1)^2/(1+t)$ and $V_i=\mathbb E v(Y_i/m_i)$.
Under (13) there are constants $c,C>0$ depending only on
$\kappa$ such that
$$
 \mathbb E G(Y_1,Y_2)
 \le G(x,y)+C p\sum_i\frac{(m_i-J_i)_+}{T}
                        -c p\sum_i V_i .                      \tag{14}
$$
In fact $-\Psi_{aa}=b/((\ln2)a(a+b))>0$. Thus the gap below the
tangent at $t=1$ of $G(m_1 t,m_2)$ is at least a constant times
$p(t-1)^2$ for $1/2\le t\le2$ by (12). Convexity of the gap,
zero at one, extends the lower bound in the form $c' p v(t)$
to its full domain: use the secant slopes from one to either
endpoint of that interval. Average this bound after applying
Jensen in the other variable. Interchange the variables and
average the two resulting bounds. Finally the partial derivatives
of $G$ in the box (13) are bounded by $Cp/T$ by (12), giving (14).

\newpage

## 7. Recovering higher entropy terms

We prove the estimate that lets the last term of (14) absorb
the first-order approximation error. Work with a single memory,
dropping its subscript. Put $m=\mathbb E Y>0$, $r=p_m$ and
$V=\mathbb E v(Y/m)$. For every $\delta>0$, if $\tau$ is
sufficiently small, there is $0<\alpha<1/2$ such that, for
sufficiently small $m$,
$$
 m+\mathbb E[h(U)\mathbf1_{\{U>\tau\}}]/3
                 \le J+\delta m V+O_\delta(m r^\alpha).      \tag{15}
$$
All constants are independent of the spectrum and dimension.

**The target contribution.** Call a pair in (4) typical if
$Y/m\in[1/2,2]$. For small $m$ these pairs have unequal
eigenvalues. Orient them with $\lambda_i>\lambda_j$; write
$b_{ij}=|C_{ij}|^2$, $t_{ij}=\lambda_j/(r\lambda_i)$ and
$a_i=\sum_{j:\,i\to j} b_{ij}\le1$. A sum over $i\to j$
uses each typical pair once. Its probability weight including
both orientations is $\lambda_i(1+rt_{ij})b_{ij}$.
Uniformly,
$$
 \begin{gathered}
  1/4\le t_{ij}\le5,\qquad
  \sum_i\lambda_i(1-a_i)=O(V+r),\\
  \sum_{i\to j}\lambda_i b_{ij}(t_{ij}-1)^2=O(V+r^2).
 \end{gathered}                                               \tag{16}
$$
Indeed $t_{ij}$ as a function of $u=Y/m$ is
$p_{mu}/(r(1-p_{mu}))$. It converges in $C^1$ to $u$ on
$[1/2,2]$ as in §6, and equals $1+O(r)$ at one. The atypical
probability is $O(V)$ since $v$ is bounded below away from
zero there. Now use the paired weights above and
$\sum_i\lambda_i=1$.

On $U>\tau$, (9) gives $l\ge h/3$. On atypical $U\le\tau$ the
loss $h-l$ has expectation at most $O(\epsilon_\tau m V)$ by
(10)'s pointwise estimate and $u\le6v(u)$ for
$u\notin[1/2,2]$, $u\ge0$. On typical pairs, by (9) the loss
**in nats** has expectation at most
$$
 \sum_{i\to j}\lambda_i b_{ij}(1+rt_{ij})\ln(1+rt_{ij})
            \le r\sum_{i\to j}\lambda_i b_{ij}t_{ij}+O(r^2).
                                                               \tag{17}
$$

It remains to recover (17) from
$R=(\ln2)(J-\mathbb E l(U))$, the $k\ge2$ terms of (7).

\newpage

**The moving cut.** In the integral at $s>0$, split the indices
into $H=\{i:\lambda_i>s/\sqrt r\}$ and its complement $L$.
Keeping only the two off-diagonal blocks of $T_s$ contracts its
Schatten $2k$ norm: it gives $(T_s-U_s T_s U_s)/2$ for the sign
matrix of this split. The two blocks are adjoints, so if $B$
is the $H,L$ block, then
$$
 \operatorname{Tr}(T_s^{2k})\ge
  2\operatorname{Tr}((BB^*)^k)\ge
  2\sum_{i\in H}
    \left(\frac{\lambda_i}{\lambda_i+s}
       \sum_{j\in L} b_{ij}\frac{\lambda_j}{\lambda_j+s}
    \right)^k .                                               \tag{18}
$$
The second inequality is scalar Jensen on each diagonal of the
positive matrix. Here $b_{ij}=|C_{ij}|^2$ also on nontypical
entries.

Fix $0<\alpha<1/2$. After (18), in the integral of each row
substitute $s=r\lambda_i z$ and keep
$I_r=[r^\alpha,r^{-\alpha}]$. For small $r$, throughout this
interval $i\in H$ and every $j$ with $i\to j$ belongs to $L$,
since $\sqrt r\,z<1$ and $5r\le\sqrt r\,z$. Put
$$
       f_t(z)=\frac{t}{z+t},\qquad
       \phi(q)=-\ln(1-q)-q=\sum_{k\ge2} q^k/k .
$$
Discard the other columns, sum (18) with the coefficients from
(7), and use positivity to get
$$
 R\ \ge\ r\sum_i\lambda_i\int_{I_r}
       \phi\left(\frac{\sum_{j:i\to j} b_{ij} f_{t_{ij}}(z)}
                       {1+rz}\right) dz .                     \tag{19}
$$
The factor two in (18) has canceled the factor $1/2$ in
(7); we are now summing over the high row only.

**Recovering a mixture in a row.** If $a_i>0$ let $b_{ij}/a_i$
be the probabilities defining a row expectation $\mathbb E_i$,
and $\bar f=\mathbb E_i f_t(z)$. Then
$$
 0\le \mathbb E_i\phi(f_t)-\phi(\bar f)
            \le \frac{C}{(1+z)^2}\mathbb E_i(t-1)^2 .          \tag{20}
$$
Indeed $\phi''(q)=(1-q)^{-2}\le(1+5/z)^2$ on the relevant
range, and $|f_t-f_1|\le C z|t-1|/(1+z)^2$.
Apply Taylor's estimate around $\bar f$, using
$\operatorname{Var}_i(f_t)\le\mathbb E_i(f_t-f_1)^2$.

\newpage

**Attenuation and tails.** By convexity,
$$
 \begin{aligned}
 a_i\phi(\bar f)-\phi(a_i\bar f/(1+rz))
   &\le \phi(\bar f)-\phi(a_i\bar f/(1+rz))\\
   &\le (1-a_i+rz)\frac{\bar f^2}{1-\bar f}
    \le C\frac{1-a_i+rz}{z(1+z)} .
 \end{aligned}                                                \tag{21}
$$
Here $\bar f\le5/(z+5)$. Integrating the right side over $I_r$
costs at most $C(1-a_i+r)(1+\alpha\ln(1/r))$ with an absolute
constant. For zero row mass both the term in (19) and the
intended sum of row contributions are zero.

For $1/4\le t\le5$,
$$
             \int_0^\infty \phi(f_t(z))\,dz=t,
$$
since $\int_0^\infty f_t(z)^k dz=t/(k-1)$ for $k\ge2$.
Below $r^\alpha$ the omitted integral is
$O(r^\alpha(1+\alpha\ln(1/r)))$, by $\phi(f_t)\le\ln(1+5/z)$;
above $r^{-\alpha}$ it is $O(r^\alpha)$ by quadratic decay.

Substitute (20) multiplied by $a_i$, (21) and the last integral
in (19). With $L_r=\ln(1/r)$, (16) yields
$$
 R\ \ge\ r\sum_{i\to j}\lambda_i b_{ij}t_{ij}
       - C r\left[(V+r)(1+\alpha L_r)+r^\alpha(1+L_r)\right].
                                                               \tag{22}
$$
All constants in this bound can be taken absolute once $r$ is
small enough for the chosen $\alpha$. In particular the coefficient
of $\alpha L_r V$ is independent of $\alpha$.

**Proof of (15).** Combine (17), (22) and the atypical estimates,
and convert back to bits. Since $m=h(r)\sim r L_r/\ln2$,
$$
 m+\tfrac13\mathbb E[h(U)\mathbf1_{\{U>\tau\}}]-J
    \le C m \big[(\epsilon_\tau+\alpha+1/L_r)V+r^\alpha\big]
$$
for an absolute $C$. Choose $\tau$ and $\alpha$ sufficiently
small in terms of $\delta$, then take $m$ small, proving (15).
The moving cut was only used for a lower estimate of nonnegative
terms. In particular it requires neither a bound on the number
of eigenvalues nor a uniform positive lower bound on them.

\newpage

## 8. Power remainder and near equality

Use (14), choosing $\delta$ in (15) small enough that
$2C\delta<c/2$ with the constants of (14). Then choose $\tau$
and $\alpha$ as in §7, also ensuring the reduction (13).
For $r_i=p_{m_i}=O_\kappa(p)$, (11), (14) and (15) now give
$$
 J_{12}\le G(x,y)-\tfrac{c}2 p(V_1+V_2)
                    +O_\kappa(p^{1+\alpha}+T^2).             \tag{23}
$$
Here the factor two comes from $m_i/T\le2$. Since $G(x,y)$
is comparable to $p$ by (12), and $T^2/p=O(T\ln(1/T))$,
this proves (2) with $\eta=\alpha$.

**Concentration.** Suppose in this comparable regime that actual
channels satisfy $J_{12}/G(x,y)\to1$. Then for each input
$$
       \mathbb E\left|\frac{h(U_i)}{J_i}-1\right|\to0,
            \qquad \frac{U_i}{p_{J_i}}\to1
                              \quad\text{in probability}.     \tag{24}
$$
Indeed eventually (13) holds and (23) forces $V_i\to0$.
By (15), $m_i\le J_i+o(T)$. A deficit of order $T$ along a
subsequence would contradict near equality by (11), (12) and
strict monotonicity of $\Psi$. Thus $m_i/J_i\to1$, and (15)
also gives $\mathbb E[h(U_i)\mathbf1_{\{U_i>\tau\}}]=o(T)$.

Finally $\mathbb E|Y_i/m_i-1|\le\sqrt{2 V_i}$ by Cauchy–Schwarz.
This proves the first assertion of (24); the second follows by
monotonicity and $p_{a J_i}/p_{J_i}\to a$ at fixed $a>0$.
In particular $\operatorname{Tr}(A_i C_i^2)\to1$ since the
missing mass was placed at zero. This describes the distribution
under (4), not a trace-distance classification of the states.

**Example and limitation.** A pure-output pair in the basis of
§2 has $C$ exchanging the two coordinates and constant spectral
fraction $p_x$. Conversely, a channel whose average has bounded
condition number on its support has all nonmissing fractions
bounded away from zero, ruling out (24). Indeed by (5) its
nonmissing mass is $O(J)$; in (6) the other input has
$\mathbb E h(U)\le3J_{\rm other}$. Thus even one such channel
gives $J_{12}=O(xy)$ with a constant depending on the condition
number.

The estimates do not decide the sign of a possible smaller
correction to $G$. In particular, (23) is a quantitative
restriction on any violation at comparable small informations,
not a replacement of the remainder by zero.

\newpage

## 9. A fixed-ratio expansion

To make the precision in (2) concrete, fix $b>0$ and write
$r=p_x$, $L_r=\ln(1/r)$. Then
$$
 \frac{M(x,bx)}{r}
  =(1+b)h\!\left(\frac1{1+b}\right)
   +\frac{b\ln b}{L_r}\log_2\!\left(\frac{1+b}{b}\right)
   +O_b(L_r^{-2}).
$$
Indeed put $z=p_{bx}/r$, which tends to $b$. Expanding
$h(rz)=b h(r)$ gives
$(z-b)(L_r+1)=z\ln z+O_b(r)$, hence
$z=b+b\ln b/L_r+O_b(L_r^{-2})$ by substitution. Equation (3)
gives $G(x,bx)/r=\Psi(1,z)+O_b(r L_r)$. Use (2) and
$\partial_2\Psi(1,b)=\log_2((1+b)/b)$ to conclude. At $b=1$,
(2) gives $M(x,x)=2p_x(1+O(x^\eta))$, reducing $\eta$ if needed.

## References

1. C. Hirche and D. Reeb, [Bounds on Information Combining With Quantum Side Information](https://arxiv.org/pdf/1706.09752v2), Eq. (20), §IV.A, §VI and Conjecture VII.1.
2. L. Yan, [Physics Commons PC-90294, proposal #2867](https://github.com/OpenRSI-Foundation/physics-commons/issues/2867).
3. Q. Qian, [independent proposal #2884](https://github.com/OpenRSI-Foundation/physics-commons/issues/2884), including its [calibration and witness checker](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/quantum-mrs-gerber-information-combining/verify.py).
4. P. Anand, [Polynomial-Blocklength Quantum Polar Codes via Nonlinear Dephasing Contraction](https://doi.org/10.5281/zenodo.24581227), [DataCite abstract](https://api.datacite.org/dois/10.5281/zenodo.24581227), November 2026. Abstract only; not a proof input.
5. C. Hirche, X. Guan and M. Tomamichel, [Chain Rules for Rényi Information Combining](https://arxiv.org/pdf/2305.02589), §V.
6. S. Beigi and H. Mehrabi, [From Qubit Tensorization to Gaussian Optimizers in Bosonic Systems](https://arxiv.org/pdf/2610.28902v1), Theorem 2, footnote 1 and Proposition 30.
7. D. Sutter, M. Berta and M. Tomamichel, [Multivariate Trace Inequalities](https://arxiv.org/pdf/1604.03023v3), Eq. (3) for the Araki–Lieb–Thirring inequality.
