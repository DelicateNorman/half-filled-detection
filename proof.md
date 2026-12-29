# A Fermi sea before the first click

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

At half filling the fastest particles travel at speed two. What happens to the probability of a long interval without a detection when the loss at a single site is tuned to this same number?

## Question and result

On $\ell^2(\mathbb Z)$ set
$$
 (H u)_j=-u_{j-1}-u_{j+1},\qquad
 P=\mathbf1_{(-\infty,0)}(H),\qquad A=-iH-2|0\rangle\langle0|.
$$
The initial state fills the range of $P$. At time zero turn on the detector. Define the probability of no click through time $T$ by the Fredholm determinant
$$
 S(T)=\det\!\left[I-P(I-e^{TA^*}e^{TA})P\right].
$$
Use natural logs and write $L=\log T$, $l=\log L$, $c=\log(2\pi)$. Put
$$
 B(L)=L^3/3-L^2 l+(3/2+c)L^2+L l^2-(2+2c)L l .
$$

**Result for review.** We prove
$$
 \log S(T)=-2T+\frac4{\pi^2} B(L)+O(L).
 \tag{1}
$$

**Open question.** Does
$$
 \lim_{T\to\infty}\frac{\log S(T)+2T-4B(L)/\pi^2}{L}
$$
exist as a finite real number? If so, determine it. This asks about a power of time multiplying the no-click law.

\newpage

# 1. An observation in time

For background on localized loss, the no-click probability and waiting times see [1–3]. In a finite Slater state the squared norm after no-click evolution is the determinant of the Gram matrix of the propagated occupied vectors. The definition above gives the infinite-sea version. Indeed
$$
 I-e^{TA^*}e^{TA}=4\int_0^T e^{tA^*}|0\rangle\langle0|e^{tA}\,dt
$$
is positive trace class by contractivity. The compression to any increasing sequence of finite occupied subspaces exhausting $\operatorname{ran}P$ converges in trace norm. Also $e^{TA}$ is boundedly invertible for each finite $T$, so $S(T)>0$.

The key comparison replaces the detector turned on at time zero by a stationary frequency filter. We first control the cost of that change. The stationary determinant has a symbol vanishing to order four on only one side of the Fermi edge. To treat it we smooth a narrow interval and compare the cost of smoothing with that of a constant jump.

## Free spectrum and causal response

The free amplitude at site zero from that site is $J_0(2t)$ by Fourier transformation. The spectral measure there is
$$
 d\mu(E)=\frac{dE}{\pi v(E)},\qquad v(E)=\sqrt{4-E^2},\qquad -2<E<2
$$
by the dispersion $-2\cos k$. Put $D_T$ equal to convolution by $\mathbf1_{t>0}J_0(2t)$ on $(0,T)$ and $R_T=(I+2D_T)^{-1}$. Let $U_\pm$ map the positive or negative half of $L^2(d\mu)$ into $L^2(0,T)$ using the kernel $e^{-iEt}$. Then $U_-U_-^*$ is the free time covariance for the filled sea. Duhamel's formula and cycling the determinant give
$$
 S(T)=\det B_T,\qquad B_T=I-4R_T U_- U_-^* R_T^* .
$$

\newpage

Since $U_-U_-^*+U_+U_+^*=D_T+D_T^*$, putting $F_T=2R_T-I$ gives
$$
 B_T=F_T F_T^*+4R_T U_+ U_+^* R_T^* .
 \tag{2}
$$
The Laplace multipliers of $R_T,F_T$ are the restrictions of causal convolutions $R,F$ with
$$
 p=\sqrt{s^2+4},\qquad R=\frac{p}{p+2},\qquad F=\frac{p-2}{p+2}
$$
in $\operatorname{Re}s>0$, with positive square root on the positive axis. This follows by integrating $(s+iE)^{-1}$ against $\mu$ to get $1/p$. Let $h$ be the causal kernel of $1/(p+2)$, so $F=I-4h$ in convolution notation. We show below that $h\in L^1$. Because
$$
 1/F=1+16/s^2+4/(p+2),
$$
the inverse of $F_T$ has norm $O(1+T^2)$ by causal composition. Thus $B_T\ge c_0(1+T)^{-4} I$ for an absolute $c_0>0$.

## Stationary response

Write $W_T(b)$ for compression to $(0,T)$ of the frequency multiplier $b(E)$, with inverse transform
$$
 b^\vee(t)=\frac1{2\pi}\int b(E)e^{-iEt}\,dE.
$$
In the stationary version of (2), use the whole-line $FF^*$ before compression, and replace $2R_T U_+$ by $Z$ with kernel $2R(-iE+0)e^{-iEt}$, $0<E<2$. Denote the result by $C_T$. On the band the boundary value of $p$ is $v$, and off it $|F|=1$. On the positive half of the band the two terms sum to one since $|F|^2+8v/(v+2)^2=1$. Thus
$$
 C_T=W_T(\sigma),\qquad
 \sigma(E)=\begin{cases} (2-v)^2/(2+v)^2,&-2<E<0,\\
                         1,&\text{elsewhere}.\end{cases}
 \tag{3}
$$

\newpage

# 2. Cost of turning on the detector

We prove for some $0<C_*<\infty$ that
$$
 \frac{\det B_T}{\det C_T}\longrightarrow C_*.
 \tag{4}
$$
Use $T\ge2$. We have $\sigma(E)\ge c_0\min(E^4,1)$, since it equals $E^4/(2+v)^4$ on the occupied band. For a function supported on the time interval the spectral mass in $|E|<1/T$ is at most a fraction $1/\pi$ of the total by Cauchy–Schwarz and Plancherel. Hence $C_T\ge c_0' T^{-4}I$.

## Branch integrals

The kernel $h$ has the representation for $t>0$
$$
 h(t)=\sum_{\pm}\int_0^\infty b_\pm(u)e^{(-u\pm2i)t}\,du,\qquad
 |b_\pm(u)|\le C\frac{\sqrt u}{(1+u)^{3/2}} .
 \tag{5}
$$
Indeed use $p=\sqrt{s-2i}\sqrt{s+2i}$ with both principal branches, with cuts extending left. The denominator $p+2$ has no zero in this cut plane since a zero requires $s=0$, where $p=2$. The jump of $1/(p+2)$ across either cut has modulus $2|p|/|s|^2$ there. This gives (5) by Cauchy integration of $1/(p+2)$ around the cuts, including the factor $1/(2\pi i)$ in the densities. Equivalently the Cauchy formula expresses the multiplier as an integral against $(s+u\mp2i)^{-1}$. The outer circle gives zero in the limit by $O(1/|s|)$ decay, and small circles at the branch points vanish. The bounds imply $\int |h(t)|dt<\infty$ by integrating $|b_\pm(u)|/u$.

\newpage

For the restricted vectors $v_u(t)=e^{(-u\pm2i)t}$, $0<t<T$, we have
$$
 \|C_T^{-1/2}v_u\|\le C u^{-1/2}.
 \tag{6}
$$
To see this, first extend the exponential to the entire positive half-line. On the negative half-line add a linear combination of $e^t,t e^t$ to make the Fourier transform and its derivative vanish at $E=0$. The two moment vectors are independent. The required coefficients are $O((1+u)^{-1})$ since the positive transform is $(u-i(E\pm2))^{-1}$. On $|E|\le1$ the resulting transform is $O(E^2/(1+u))$ by the uniform second derivative bound there. Elsewhere use the ordinary $L^2$ norm of the extension, $O(u^{-1/2})$. Thus its Fourier transform divided by $\sqrt\sigma$ has norm $O(u^{-1/2})$. Testing on functions supported in $(0,T)$ by Plancherel and Cauchy–Schwarz gives (6).

## Missing past inputs

The stationary compression of $FF^*$ is $F_T F_T^*+HH^*$ where $H$ has kernel $-4h(t+r)$, $r>0$, by splitting the input at zero and using causality. Likewise $Z=2R_TU_++J$, where
$$
 J(t,E)=-4\int_0^\infty h(t+r)e^{iEr}\,dr .
$$
Both $C_T^{-1/2}H$ and $C_T^{-1/2}J$ are trace class with uniformly bounded trace norm. For $H$ integrate rank-one trace norms in (5) using (6) and an input norm $(2u)^{-1/2}$. For $J$ the input factor is $(u-i(E\pm2))^{-1}$ on $0<E<2$ in $L^2(d\mu)$. Its norm is $O(u^{-3/4})$ for $u\le1$ by integrating $(2-E)^{-1/2}/(u^2+(2-E)^2)$ for the squared norm, and $O(u^{-1})$ for $u\ge1$. The resulting integrals converge at both ends.

\newpage

Since $ZZ^*\le C_T$, (2) implies
$$
 \|C_T^{-1/2} B_T C_T^{-1/2}-I\|_1\le C .
$$
Here $\|\cdot\|_1$ denotes trace norm. Expand $(Z-J)(Z-J)^*-ZZ^*-HH^*$ between the inverse weights to obtain this bound.

## Two packets for the reverse estimate

We also have
$$
 \|B_T^{-1/2}v_u\|\le C u^{-1/2}.
$$
First (2) gives
$$
 \|B_T^{-1/2}F_T\|\le1,\qquad
 \|B_T^{-1/2}(2R_T U_+)\|\le1.
$$
On the entire positive time axis choose two packets
$$
 w_j(t)=\int_0^2 e^{-iEt}\rho_j(E)\,d\mu(E),\qquad j=1,2 ,
$$
with smooth $\rho_j$ supported on compact subintervals of $(0,2)$, such that the two pairs of moments of orders zero and one in time are independent. The packets decay faster than every power by integration by parts. Their moments are integrals against $(iE)^{-1}$ and $(iE)^{-2}$, as follows by Abel damping. Nonnegative bumps concentrated near two distinct interior energies give independent pairs since these two functions have different ratios there.

Using $2R_T=I+F_T$ on each such packet gives
$$
 \|B_T^{-1/2}U_+\rho_j\|
 \le \|\rho_j\|_{L^2(d\mu)}+\|w_j\|_{L^2(0,\infty)}.
$$
Only these fixed smooth packets are used here.

From $v_u$ on positive time subtract a combination of these packets making the two moments zero. The coefficients are $O((1+u)^{-1})$ by the same moment computation as in (6). Denote the difference by $r_u$. For the twice-integrated part of $F_T^{-1}$ we now have
$$
 \int_0^t(t-s)r_u(s)\,ds=\int_t^\infty(s-t)r_u(s)\,ds .
$$
For each packet the integral on the right is square integrable. For the exponential it is $v_u(t)/(u\mp2i)^2$. Thus this term and $r_u$ itself have norm at most $C u^{-1/2}$ on positive time.

\newpage

Using the inverse in Section 1 and $h\in L^1$ gives $\|F_T^{-1}r_u\|\le C u^{-1/2}$ on restriction. The bounds for $B_T^{-1/2}F_T$ and $B_T^{-1/2}U_+\rho_j$ prove the reverse estimate. Consequently the same trace-norm argument applies to $B_T^{-1/2}H$ and $B_T^{-1/2}J$. In particular $C_T\le C B_T$ by (2) and the stationary decomposition, so the relative operator $C_T^{-1/2}B_T C_T^{-1/2}$ is bounded below by a fixed positive multiple of identity. Its trace-class difference from identity is uniformly bounded in trace norm, so its determinant is bounded above and away from zero.

## Existence of the ratio limit

Approximate $H,J$ by finite sums of the rank-one terms from (5), with trace-norm errors after multiplication by $C_T^{-1/2}$ uniformly small for every $T\ge2$. Indeed one may truncate the $u$ integrals to a compact subinterval by the integrable bounds. On this subinterval the vectors $v_u$ are uniformly continuous in the weighted norm of (6), uniformly in $T$, by using the same full-line extension for their differences. The rational transforms and their first two derivatives vary continuously near zero, and the extensions vary continuously in $L^2$. The input factors are continuous in norm as well, using the explicit branch jumps. Riemann sums suffice.

After these replacements in the relative difference, the determinants are approximated uniformly by trace-norm continuity, using $\|C_T^{-1/2}Z\|\le1$. Each finite-rank determinant depends continuously on finitely many inner products
$$
 \langle u,C_T^{-1}v\rangle
$$
for restrictions of fixed positive-time vectors, either exponentials or images by $Z$ of fixed inputs. Indeed expand the relative difference and cycle the finite-rank factors. Each quadratic form is uniformly bounded and nondecreasing in $T$, since its variational formula is the supremum of $2\operatorname{Re}\langle u,x\rangle-\langle x,C_T x\rangle$ over $x$ supported on $(0,T)$, with the same multiplier for every compression. By polarization the inner products converge. This proves (4) by uniform approximation and the positive lower bound.

\newpage

# 3. The stationary determinant

For a real function $f$ with $e^f-1$ bounded and integrable put
$$
 d_T(f)=\log\det W_T(e^f),\qquad
 {\cal F}_T(f)=d_T(f)-\frac{T}{2\pi}\int f .
$$
We take $f$ integrable and assume the compression is strictly positive. Integrable symbols give trace class corrections by integration of rank-one kernels. Our main symbol is
$$
 f(E)=\log\sigma(E)
 =4\log\frac{|E|}{2+\sqrt{4-E^2}}\quad (-2<E<0)
$$
and zero elsewhere. Substituting $|E|=2\sin\theta$ and integrating by parts gives
$$
 \int f(E)\,dE=8\int_0^{\pi/2}\cos\theta\log\tan(\theta/2)\,d\theta=-4\pi.
$$
Thus the linear term of $d_T(f)$ is $-2T$. The jump into a one-sided logarithm makes the usual quadratic correction divergent. To estimate the rest we will smooth over width of order $(\log T)/T$ and evaluate the cost of smoothing separately.

\newpage

# 4. A quantitative smooth determinant estimate

We give details of the continuous Borodin–Okounkov identity used here, following the factorization of Basor and Chen [4]. For real smooth compactly supported $q$ let
$$
 D(q)=\int_0^\infty t |q^\vee(t)|^2\,dt
     =\frac1{8\pi^2}\iint\frac{(q(x)-q(y))^2}{(x-y)^2}\,dx\,dy .
 \tag{7}
$$
The second formula follows from Plancherel and $\int_{\mathbb R}(1-\cos u)u^{-2}du=\pi$.

Split $q=q_-+q_+$ according to negative and positive times of its inverse transform. Let $W$ denote compression to the positive time half-line. Set $U=W(q_+)$, $V=W(q_-)=U^*$. The one-sided supports give $W(e^q)=e^V e^U$ by convolution. The commutator $[V,U]$ is positive trace class of trace $D(q)$, since the missing negative input in $UV$ gives the Hankel product with kernel factors $q^\vee(x+y)$ for $x,y>0$ and their conjugates.

Put $M=e^{-U}e^V e^U e^{-V}$. This is identity plus trace class with $\det M=\exp D(q)$. Indeed replace $V$ by $tV$ in this formula. The difference $e^{-U}Ve^U-V$ is trace class with trace $\operatorname{tr}[V,U]$ by integrating the conjugated commutator. Differentiating the product thus gives a trace-class path derivative and the logarithmic determinant derivative equals this same trace, using cyclicity on trace-class differences.

Let $P_T$ and $Q_T$ here denote projections in positive time onto $(0,T)$ and its complement. The compression of $M$ equals
$$
 P_T M P_T=e^{-U_T} W_T(e^q)e^{-V_T}
$$
on the range, with $U_T,V_T$ the compressions, by triangularity.

\newpage

Its determinant equals $e^{{\cal F}_T(q)}$. In fact $U_T+V_T=W_T(q)$ is trace class with trace $T\int q/(2\pi)$. For the product $e^{-sU_T}e^{-sV_T}$ the logarithmic derivative as an operator is $-e^{-sU_T}(U_T+V_T)e^{sU_T}$, which is trace class. This gives the required determinant factor, with the middle $W_T(e^q)$ incorporated by similarity and multiplication.

By the block determinant identity,
$$
 e^{{\cal F}_T(q)}=\det M\,\det(Q_T M^{-1}Q_T).
$$
Indeed the compressed block is invertible by the preceding formula, and the inverse of its Schur complement is the complementary compression of $M^{-1}$. Put $b=e^{q_- -q_+}$, a unimodular multiplier. Then $M^{-1}=W(b)W(b)^*$ by the same one-sided support rules. In particular
$$
 Q_T M^{-1} Q_T=I-K,\quad 0\le K,\qquad
 \operatorname{tr}K=\int_T^\infty(t-T)|b^\vee(t)|^2\,dt .
 \tag{8}
$$
This uses the missing negative inputs of the full unitary convolution. The identity component at time zero does not enter. Since $\operatorname{Re}q_\pm=q/2$, the four factors of $M$ each have norm at most $\exp(\|q\|_\infty/2)$ by triangularity and the multiplier norm. Hence $I-K\ge e^{-2\|q\|_\infty}I$.

In particular if $\|q\|_\infty=O(L)$ and $\operatorname{tr}K=O(1)$ then
$$
                 {\cal F}_T(q)=D(q)+O(L).
 \tag{9}
$$
Indeed only a bounded number of eigenvalues of $K$ can exceed $1/2$. Below that threshold use $-\log(1-x)\le2x$.

\newpage

# 5. Choosing the smoothing scale

All estimates below are for sufficiently large $T$. Choose a large fixed $C_0$ and set
$$
 \epsilon=C_0 L/T,\qquad a=L-l+\log4 .
$$
Use a fixed smooth function $\theta$ equal to zero on $(-\infty,1]$, equal to one on $[2,\infty)$ and between zero and one everywhere.

First modify $f$ at the outer band edge $-2$ by multiplying it on the band by $\theta((E+2)/\epsilon)$, writing $f^o$ for the result. Put
$$
 \begin{aligned}
 q(E)&=f^o(E)\,\theta(-E/\epsilon),\\
 g(E)&=-4a\,\mathbf1_{(-1,0)}(E),\\
 p(E)&=g(E)\,\theta(-E/\epsilon)\,\theta((1+E)/\epsilon).
 \end{aligned}
$$
Thus $q$ and $p$ are smooth, and $g$ is a reference step chosen to approximate $f$ near $-\epsilon$. We will show that (9) holds for $q,p$, also with $T$ replaced by $T'=T+O(1/\epsilon)$ and the symbols held fixed.

## Phase derivative bounds

For either smooth log symbol let $b=e^{i\beta}$ be as in Section 4. The real phase $\beta$ is a Hilbert transform of that symbol up to sign by the time split. Uniformly,
$$
 \|\beta'\|_\infty\le C L/\epsilon,\qquad
 \|\beta''\|_{L^1}\le C L/\epsilon .
 \tag{10}
$$
To see this near each endpoint, partition the smoothed function at distances $r$ doubling from $\epsilon$ to order one. A smooth dyadic partition follows by differences of dilates of a fixed cutoff. Each piece after rescaling to a fixed interval has derivatives through order three and function value bounded by $CL$. The constants may be taken independent of the fixed $C_0$ for all sufficiently large $T$.

\newpage

Indeed at the Fermi edge the singularity is logarithmic. At the other band edge $f$ is a smooth function of the square root of the distance. For each rescaled piece the Hilbert transform of the first derivative is uniformly $O(L)$ by subtracting its value at the singular point in the principal value integral. The transform of the second derivative has $L^1$ norm $O(L)$ by the same bound locally and inverse square decay outside, using the vanishing integral of the derivative. Scaling back and summing $CL/r$ gives (10).

Choose $C_0$ so large that $\|\beta'\|_\infty<T/4$. For $t\ge T/2$ nonstationary integration of $e^{i\beta(E)-itE}$ gives
$$
 |b^\vee(t)|\le C\|\beta''\|_{L^1}/t^2 .
$$
One may subtract the constant multiplier one before integrating. The boundary terms at infinity cancel since $\beta,\beta'$ tend to zero, and differentiating the inverse phase derivative yields the bound. Thus (8) at $T'$ is bounded by $C(L/(\epsilon T))^2=O(1)$, proving the assertion.

# 6. The cost of smoothing a jump

The next step transfers that cost from the one-sided logarithm to a constant step. We give the details since the required precision is finer than the order of the cost itself.

Represent the compressed space in frequency by the unitary Fourier image $\mathcal P_t$ of functions supported on $[-t/2,t/2]$. Translating the time interval does not change any of the compressed determinants. Use ordinary Lebesgue measure and the unitary transform. For a denominator weight $A$ and an increment $V\ge0$, define
$$
 J_t(A,V)=\log\det\big(I+W_t(A)^{-1/2}W_t(V)W_t(A)^{-1/2}\big).
$$
Here $W_t(A)$ in frequency denotes the form $\int A|u|^2$ on $\mathcal P_t$. In our uses $A$ is positive almost everywhere, $A-1$ integrable and $W_t(A)$ strictly positive.

\newpage

We use $t$ within $O(1/\epsilon)$ of $T$. For all the denominator weights used below $W_t(A)\ge c_1 T^{-4}I$, by Section 2 or the pointwise bound $e^{-4a}\ge c_1 T^{-4}$. The nonnegative eigenvalues entering $J_t$ have min-max quotients
$$
 \frac{\int V |u|^2}{\int A|u|^2},\qquad u\in\mathcal P_t .
 \tag{11}
$$
For $0\le V\le1$ supported on an interval of length $2\epsilon$ these eigenvalues $\lambda_j$ satisfy
$$
 \sum \frac{\lambda_j}{1+\lambda_j}=O(L).
 \tag{12}
$$
Indeed approximate the Fourier kernel from time to this interval by Taylor expansion about the frequency midpoint. For rank $m=\lceil C_2 L\rceil$ the uniform error is at most $(t\epsilon)^m/m!$ by the real-phase Taylor remainder. Choosing $C_2$ large makes it $O(T^{-10})$. Multiplying by $\sqrt V$ and the inverse square root of the denominator gives Hilbert–Schmidt error $O(T^2\sqrt{t\epsilon}\,T^{-10})$. Hence the sum of squared singular values beyond rank $m$ is negligible, giving (12). In particular reducing $V$ by any fixed positive factor costs $O(L)$ in $J_t$, by summing the scalar logarithmic differences.

This also justifies our outer cutoff. Take $A=e^f$ and $V=e^{f^o}-e^f$. On its support $V\le C\sqrt\epsilon A$, so all the quotients are bounded, and (12) gives
$$
 d_T(f^o)-d_T(f)=O(L).
$$
The corresponding bulk change is $O(T\epsilon^{3/2})$. We may use $f^o$ in place of $f$ at the desired accuracy.

\newpage

## A bound on an interior evaluation

For the right edge of either log symbol, $A$ will be the unsmoothed weight and $B=A+V$ the weight smoothed at zero. Thus $B=1$ on $[-\epsilon,\epsilon]$ and $W_t(B)\ge c_1T^{-4} I$. We need
$$
 |u(x)|^2\le C T\int B|u|^2,\qquad
 |x|\le\epsilon/2,\quad u\in\mathcal P_t .
 \tag{13}
$$
For a reproducing kernel start with $\sin(2Tz)/(\pi z)$ and multiply by $\operatorname{sinc}(4z/\epsilon)^m$, where $\operatorname{sinc}(z)=\sin(z)/z$ with the removable value one. Here $m=\lceil 10 L\rceil$. The extra factor has Fourier support of radius $4m/\epsilon<T/2$ if $C_0$ is sufficiently large, by convolution of uniform distributions. The product therefore still reproduces $\mathcal P_t$ by convolution, since its multiplier is one on $[-t/2,t/2]$. Its $L^2$ norm is at most $C\sqrt T$, and the norm on $|z|\ge\epsilon/2$ is at most $C\sqrt T\,2^{-m}$. In evaluating the convolution use $B=1$ in the inner part and $\|u\|_2\le C T^2\|\sqrt B u\|_2$ in the outer part. This gives (13).

## Allowing attenuation in the comparison

Put $w(x)=\min(1,(|x|/\epsilon)^4)$. For the preceding jump increments, supported on $[-2\epsilon,0]$, we claim
$$
 J_t(A,wV)\ge J_t(A,V)-O(L).
 \tag{14}
$$
Indeed the loss equals minus the log determinant of the compression of the ratio $(A+wV)/B$ under the isometry
$$
 U=\sqrt B\,\iota W_t(B)^{-1/2}
$$
where $\iota$ includes $\mathcal P_t$ into $L^2(\mathbb R)$.

\newpage

Apply scalar Jensen in an eigenbasis of this compression, which is identity plus trace class and strictly positive. The loss is bounded by
$$
 \int -\log\!\left(\frac{A+wV}{B}\right) B(x)
       \sum_j |(\iota W_t(B)^{-1/2}e_j)(x)|^2\,dx
$$
for any orthonormal basis $e_j$ of the compressed space, by Parseval for evaluation. For $|x|<\epsilon/2$ the sum is at most $CT$ by (13), while the negative log is at most $4\log(\epsilon/|x|)$. This part costs $O(T\epsilon)=O(L)$. Elsewhere the negative log is at most $C V/B$ since $w\ge1/16$. The remaining integral is bounded by a constant times
$$
 \operatorname{tr}(W_t(B)^{-1}W_t(V))=\sum_j\lambda_j/(1+\lambda_j)
$$
by cyclicity. This proves (14).

# 7. Matching the right edges

Let $(A_f,V_f)=(e^{f^o},e^q-e^{f^o})$. For the step $g$ use two consecutive smoothings. First smooth at zero, then at $-1$. Reflect the latter comparison about $-1/2$ so the changing edge is again at zero. The two resulting step pairs $(A_g,V_g)$ have the same behavior on $[-2\epsilon,0]$. At the far edge the denominator may already be smoothed. Reflection and translation preserve the compressed determinants.

On the support of the increments, $V_f$ and $V_g$ are comparable with constants independent of $T$. For $|x|\le\epsilon$ on the negative side both equal one minus a vanishingly small weight. In $\epsilon\le |x|\le2\epsilon$ write either increment as
$$
 e^{-b\theta(-x/\epsilon)}\left(1-e^{-b(1-\theta(-x/\epsilon))}\right)
$$
with $b=-f(x)$ or $4a$. Here these two values of $b$ differ by $O(1)$ and their ratio tends uniformly to one. The formula proves comparability even as the increments vanish.

\newpage

Use the two multipliers
$$
 m_1(x)=(x/\epsilon)^2\operatorname{sinc}^6(x/(4\epsilon)),
 \qquad m_2(x)=\operatorname{sinc}^6(x/(4\epsilon)).
$$
They map $\mathcal P_t$ injectively into $\mathcal P_{t+\eta}$ with $\eta=3/\epsilon$. Indeed the Fourier supports have radius $6/(4\epsilon)$, unchanged by polynomial multiplication. Equivalently differentiate the sixfold convolution of the corresponding uniform densities up to twice, giving integrable compactly supported functions. The multipliers are nonzero almost everywhere.

For either step pair we have
$$
 |m_1|^2 A_g\le C A_f,\quad |m_1|^2 V_g\ge c_2 wV_f,\qquad
 |m_2|^2 A_f\le C A_g,\quad |m_2|^2 V_f\ge c_2 wV_g.
$$
For the denominator bounds near zero on the negative side, $A_f\asymp |x|^4$ and $A_g=e^{-4a}\asymp\epsilon^4$. The multiplier $m_1$ vanishes quadratically, both multipliers are bounded, and $m_2$ decays as $O((\epsilon/|x|)^6)$ for $|x|>\epsilon$. These facts also handle the entire step interval, including the possibly smoothed far end, where $A_g\ge e^{-4a}$ and $A_f$ is bounded below. Outside that interval both weights are bounded below by constants. The numerator bounds follow from the preceding comparability and the lower bound on the sinc factor within $2\epsilon$.

Use (11) with $u\mapsto m_1u$ or $m_2u$ to compare the eigenvalues in the enlarged space. By (12) and (14), constants in the quotients and the factor $w$ cost at most $O(L)$ in the log determinant. Thus for each step pair
$$
 J_{T-\eta}(A_g,V_g)-O(L)\le J_T(A_f,V_f)
 \le J_{T+\eta}(A_g,V_g)+O(L).
$$

\newpage

Adding the two step contributions telescopes to $d_{T\pm\eta}(p)-d_{T\pm\eta}(g)$ at the corresponding length. The bulk terms cancel to our accuracy, since
$$
 T\int(q-f^o)=\tfrac12(T\pm\eta)\int(p-g)+O(L).
$$
In fact the two logarithmic heights on the right edge differ in magnitude by at most $C+4|\log(|x|/\epsilon)|$ in $[-2\epsilon,0]$. Their integrated difference costs $O(T\epsilon)$, and the length shift costs $O(\eta\epsilon L)$.

# 8. The constant jump

For $t=T,T\pm\eta$ the determinant with log symbol $g$ reduces by Fourier restriction to the sine-kernel determinant on $(-1,1)$ with kernel
$$
 \gamma\,\frac{\sin(s(x-y))}{\pi(x-y)},\qquad
 s=t/4,\quad v_0=2a,\quad \gamma=1-e^{-2v_0},
$$
subtracted from identity. Indeed the frequency interval has length one and the centered time integral gives $\sin(t(x-y)/2)/(\pi(x-y))$ before rescaling.

Use Bothner, Deift, Its and Krasovsky [5], Theorem 1.2. Its range $0\le v_0<s^{1/3}$ includes all three lengths since $v_0=O(\log s)$. The $O((v_0+v_0^3)/s)$ remainder is uniformly $o(1)$ here, also by their Section 2 estimate (2.11). With $r=v_0/\pi$ and the Barnes function $G$ this gives
$$
 {\cal F}_t(g)=2r^2\log t+2\log[G(1+ir)G(1-ir)]+o(1).
$$
The subtracted term $-4v_0s/\pi$ in the log determinant is precisely the bulk term. By the Barnes asymptotic [6],
$$
 \log[G(1+ir)G(1-ir)]=-r^2\log r+\tfrac32 r^2+O(\log r).
$$
In particular replacing $\log t$ by $L$ in the first formula costs $O(L)$ since $\eta/T=O(1/L)$.

\newpage

By the two comparisons of Section 7, (9) and the outer cutoff estimate, we conclude
$$
 {\cal F}_T(f)=D(q)-\tfrac12 D(p)+\tfrac12{\cal F}_T(g)+O(L).
 \tag{15}
$$
Here $D$ is independent of the compression length at fixed symbols. Using (9) at the two shifted lengths therefore changes the estimate by at most the stated error.

# 9. Computing the quadratic difference

For either smoothed symbol supported in a finite interval, split (7) into the pairs on the interval and the pairs crossing its boundary. Set $u=-E$ with intervals $(0,2)$ for $q$ and $(0,1)$ for $p$.

## Pairs inside the interval

Their contributions to $D(q)-D(p)/2$ are $O(L)$. Here is a detailed check. In the unnormalized double integral put
$$
 J=\iint_{(0,\infty)^2}
       \frac{(\theta(x)-\theta(y))^2}{(x-y)^2}\,dx\,dy<\infty .
$$
Each step end contributes $(4a)^2 J$ to the interior integral for $p$ up to $O(a^2\epsilon)$. Indeed the two transition profiles are disjoint deviations from the constant plateau, each supported within $2\epsilon$ of one endpoint. Scale by $\epsilon$ and extend to the half-line, losing $O(\epsilon)$ in the unit profile integral. The interaction between the two deviations costs $O(\epsilon^2)$ there by separation.

For $q$ subtract the profile $-4a\,\theta(u/\epsilon)$ on $(0,2)$, giving a remainder $r_0$. Its interior double integral is $O(L)$. In fact it vanishes on $(0,\epsilon)$ and satisfies
$$
 |r_0'(u)|\le C/u+C/\sqrt{2-u}
$$
on the interval. At the inner transition the difference of log heights is $O(1)$, and at the other cutoff the original symbol is $O(\sqrt\epsilon)$, giving the bound there as well.

\newpage

For $\epsilon\le u<v<2$ bound the difference by $C\log(v/u)+C(\sqrt{2-u}-\sqrt{2-v})$. The logarithmic term costs $O(L)$ in the squared integral by substituting $v=tu$ and using integrability of $\log^2 t/(t-1)^2$ on $(1,\infty)$. The square-root term costs $O(1)$ by rationalization. When $u<\epsilon$ use the same bounds with $u$ replaced by $\epsilon$ in the numerator, or use the derivative estimate for $v<2\epsilon$ and integrate the tail for $v\ge2\epsilon$.

The mixed integral with the **unit** profile $\theta(u/\epsilon)$ is $O(1)$ in absolute value. Only pairs with at least one coordinate below $2\epsilon$ contribute. Up to $4\epsilon$ both factors have derivative $O(1/\epsilon)$ or vanish. For the other coordinate $v>4\epsilon$ use a difference bound $C(1+\log(v/\epsilon))$ for $r_0$ and integrate $C\epsilon(1+\log(v/\epsilon))/v^2$. Thus the profile factor $4a$ costs $O(L)$ in the mixed term. The leading interior contribution for $q$ is $(4a)^2 J$, which cancels half the one for $p$.

## Pairs across the boundary

For the interval $(0,b)$ the contribution to (7) is
$$
 \frac1{4\pi^2}\int_0^b q(-u)^2\left(\frac1u+\frac1{b-u}\right)du
$$
using the corresponding symbol. For $q$ the far endpoint term is bounded by the square-root behavior and integrability of $\log^2 u$. For $p$ the two endpoint integrals agree by symmetry. Subtracting half therefore leaves
$$
 D(q)-\tfrac12 D(p)=
 \frac4{\pi^2}\int_\epsilon^1
 \big[(\log(4/u))^2-a^2\big]\,\frac{du}{u}+O(L).
$$
Indeed the difference of squared heights on the transition $[\epsilon,2\epsilon]$ is $O(L)$, so one may drop its cutoff after subtraction. The opposite step cutoff costs $O(a^2\epsilon)$. Replacing $-f(-u)/4$ by $\log(4/u)$ for $u<1$ costs a bounded amount due to the $O(u^2)$ error.

\newpage

# 10. Combining the terms

The lower integration limit can be changed from $\epsilon=C_0L/T$ to $L/T$, since throughout that ratio of scales the difference of squares is $O(L)$. This gives
$$
 D(q)-\tfrac12 D(p)=
 \frac4{\pi^2}\left[\frac{a^3}3-a^2(L-l)\right]+O(L).
$$
Combining (15) with Section 8 gives
$$
 {\cal F}_T(f)=\frac4{\pi^2}\left[
  \frac{a^3}3+a^2\left(l-\log a+\tfrac32-\log(2/\pi)\right)
 \right]+O(L).
$$
Substitute $a=L-l+\log4$. The term $a^2(l-\log a)$ equals $L l+O(L)$, and the constant multiplying $a^2$ combines with $\log4$ to give $3/2+\log(2\pi)$ in the coefficient of $L^2$. The coefficient of $L l$ inside brackets is $1-2(3/2+\log(2\pi))$. Using (4) and the bulk integral proves (1).

## Scope

This argument treats the initial half-filled projection followed by no-click evolution at the specified loss. It gives the same five displayed correction terms for the stationary determinant (3). Their ratio has a finite positive limit by (4). The transfer of the smoothed edge to a reference step has errors of order $L$. The sharp logarithmic coefficient does not follow from these estimates.

The location of the Fermi edge is important. The stationary symbol tends to one immediately on the unoccupied side and to zero from the occupied side. A zero with the same power on both sides would have a different local logarithm.

\newpage

# 11. Finite-time verification

The initial projection has entries $\sin(\pi(j-k)/2)/(\pi(j-k))$ with diagonal $1/2$. Let $Y$ map the lattice to $(0,T)$ with time row $2\langle0|e^{tA}P$. We have $\|Y\|\le1$ by norm loss and $S(T)=\det(I-YY^*)$.

Replace the exponential by its Taylor polynomial through order $N$, giving $Y_N$. Contractivity and $\|A\|\le4$ bound the Hilbert–Schmidt error by
$$
 \Delta=2\sqrt T\,(4T)^{N+1}/(N+1)! .
$$
Since $\|Y\|_{\rm HS}\le2\sqrt T$, the trace norm error in the positive products is at most $\Delta(4\sqrt T+\Delta)$. This bounds the determinant error when $\Delta<1/4$. Indeed $\|Y_N\|\le1+\Delta$, so along the line segment joining the products every eigenvalue lies in $[0,2]$. In finite dimension the derivative of the determinant of identity minus such a matrix in any direction is bounded by the trace norm of the direction, by diagonalization and the cofactor formula. Pass to finite compressions and use trace-norm convergence.

The checker *verify.py* forms the coefficient rows $V_j=\langle0|(TA)^j/j!$ for $0\le j\le N$. Locality confines their support to $[-N,N]$. The resulting determinant equals $\det(I-VPV^* M)$ with $M_{ij}=4T/(i+j+1)$ by cycling and integrating the monomials in $t/T$. Ball arithmetic with the preceding error gives strict bounds for $10^{12} S(T)$.

| $T$ | $N$ | Lower | Upper |
|---:|---:|---:|---:|
| 1 | 40 | 352096918796 | 352096918797 |
| 2 | 56 | 124623425113 | 124623425114 |
| 4 | 84 | 16327856475 | 16327856476 |

The independent *audit.py* uses matrix exponentials on boxes, checks the bulk and step normalizations and tests the retained logarithmic powers against the Barnes expression. These tests concern finite times and cannot resolve the remaining asymptotic coefficient.

\newpage

# References

1. V. Alba and F. Carollo, [Noninteracting fermionic systems with localized losses. Exact results in the hydrodynamic limit](https://arxiv.org/abs/2103.05671v2). See the single-particle evolution and the Laplace transform at the loss site.
2. M. Stefanini and J. Marino, [Orthogonality catastrophe beyond bosonization from post-selection](https://arxiv.org/abs/2310.00039v2). The supplement discusses the probability of successful post-selection and localized particle loss.
3. G. Haack, M. Albert and C. Flindt, [Distributions of electron waiting times in quantum-coherent conductors](https://arxiv.org/abs/1408.6100v2). See the idle-time determinant for stationary scattering.
4. E. L. Basor and Y. Chen, [A note on Wiener-Hopf determinants and the Borodin-Okounkov identity](https://arxiv.org/abs/math/0202062v1), Section 1.
5. T. Bothner, P. Deift, A. Its and I. Krasovsky, [On the asymptotic behavior of a log gas in the bulk scaling limit in the presence of a varying external potential II](https://arxiv.org/abs/1512.02883v1), Theorem 1.2 and Section 2.
6. NIST Digital Library of Mathematical Functions, [Section 5.17](https://dlmf.nist.gov/5.17), equation (5.17.5) and Stirling's expansion.
