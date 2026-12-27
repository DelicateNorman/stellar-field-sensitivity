# The weakest stellar magnetic signal

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. A question on spectropolarimetry, with results for review.

## 1. A resolution law for cumulative Stokes V

Consider a rigidly rotating unit sphere of uniform projected brightness in the weak-field approximation. The observer looks along $e_z$ from positive $z$. The spin axis is $k=(0,\sin i,\cos i)$ with $0<i<\pi/2$. In units of projected equatorial speed take the Doppler coordinate to be $x$ (up to a sign). Use the exterior potential
$$
 \Phi(R\omega)=\sum_{\ell=1}^L a_\ell R^{-\ell-1}P_\ell(k\cdot\omega),
 \qquad B=-\nabla\Phi,\qquad R\ge1.
$$
Here $P_\ell$ is Legendre with $P_\ell(1)=1$, and the real coefficients give surface mean square field one:
$$
 \frac1{4\pi}\int_{S^2}|B|^2\,d\omega=\sum_{\ell=1}^L(\ell+1)a_\ell^2=1.
$$
With $r=\sqrt{1-x^2}$ put
$$
 g(x)=\int_{-r}^r B_z(x,y,\sqrt{r^2-y^2})\,dy \quad(|x|<1),
$$
zero elsewhere. Let $G_\sigma$ be the normal density of standard deviation $\sigma$, with $G_0$ the identity for convolution. Define
$$
 s_L(i,\sigma)=\min_a\|G_\sigma*g\|_{L^2(\mathbb R)} .
$$

**Question.** At $i=\pi/3$, for each fixed $\tau>0$, does the following limit exist? Determine the function where it exists and prove any failures:
$$
 \lim_{L\to\infty}-\frac1L\log s_L(i,\tau/\sqrt L).
 \tag{1}
$$
All logarithms are natural. We give an equivalent scalar problem below.

\newpage

## 2. What is and is not known here

Put $\rho=3+\sqrt8$. We prove the following results for review:

* At every fixed $0<i<\pi/2$ the finite problem has no invisible nonzero field. Without broadening,
$$
 -\log s_L(i,0)=L\log\rho+O_i(\log(L+1)).
$$
* At fixed positive width the leading loss is much faster:
$$
 -\log s_L(i,\sigma)=L\log L+O_{i,\sigma}(L).
$$
* In (1) write $D_-(\tau)$ and $D_+(\tau)$ for the lower and upper limits. Both are independent of the fixed inclination in this open range. For every $\tau>0$,
$$
 \log\rho<D_-(\tau)\le D_+(\tau)<\infty .
$$
Both tend to $\log\rho$ as $\tau\downarrow0$, and both are $2\log\tau+O(1)$ as $\tau\to\infty$. These statements do not prove that they agree at a given positive $\tau$.

The rate in (1) measures the worst visibility of a band-limited, unit-strength field. At the specified width the line gets narrower with increasing degree, but the additional loss remains exponential. The question concerns noise sensitivity even when the noiseless forward map is injective.

Sections 3–8 treat the strip map. Sections 9–14 give a scalar comparison, coarse bounds and the unbroadened law. Sections 15–21 address changing widths and constraints, including the strict extra loss. The last sections discuss computation and prior work.

The idealization is deliberate. There is no limb darkening, no toroidal freedom, no uncertainty in local line shape, and no surface brightness structure to fit simultaneously. None of the conclusions asserts uniqueness for general stellar magnetic maps.

\newpage

## 3. The observable and field normalization

In weak-field circular polarimetry the local Stokes V signal is proportional to the line-of-sight field times a velocity derivative of the local intensity profile. Integrate once from the blue end of the line and remove fixed physical factors, including the equivalent width. For a common local Gaussian residual profile the resulting ideal observable is $G_\sigma*g$. See Kochukhov [1, Section 2.1] for cumulative Stokes V and [2] for Gaussian weak-field modeling. We specify the norm on this cumulative profile directly. It need not coincide with a statistical model for noise in the original pixels.

Coordinates $x,y$ use projected area, so there is no further projection factor inside $g$. Axisymmetry makes a full rotation give the same profile repeatedly. The potential vanishes at infinity and excludes magnetic monopoles. It fixes the relative tangential and radial components. On the sphere the degree $\ell$ field per unit coefficient is
$$
 (\ell+1)\omega P_\ell(t)-(k-t\omega) P'_\ell(t),
 \qquad t=k\cdot\omega.
$$
The radial components are mutually orthogonal by Legendre orthogonality. The same holds for the surface gradients by integration by parts and the spherical Laplacian eigenvalues $\ell(\ell+1)$. The squared mean for this field is
$$
 \big[(\ell+1)^2+\ell(\ell+1)\big]/(2\ell+1)=\ell+1 ,
$$
proving the normalization in Section 1.

Write $c=\cos i$, $s=\sin i$ and $\mu=\omega_z$. The identity $P'_{\ell+1}=(\ell+1)P_\ell+tP'_\ell$ gives
$$
 B_z=\mu A(t)-cD(t),\qquad
 A=\sum_{\ell=1}^L a_\ell C_\ell,\quad D=\sum_{\ell=1}^L a_\ell C_{\ell-1},
$$
where $C_j=P'_{j+1}$ are Gegenbauer polynomials of parameter $3/2$.

\newpage

## 4. A polynomial on half an interval

Let $y=r\sin\theta$, $\mu=r\cos\theta$, $-\pi/2\le\theta\le\pi/2$, and $w=\cos(\theta-i)$, so $t=rw$. Define multipliers, integrating over this angular interval,
$$
 U_j=\int\cos^2\theta\,w^j\,d\theta,\qquad
 V_j=c\int\cos\theta\,w^j\,d\theta .
$$
Using subscripts on $A,D$ for **monomial** coefficients,
$$
 g(x)=rQ(r),\qquad
 Q(r)=\sum_j U_j A_j r^{j+1}-\sum_j V_j D_j r^j .
 \tag{2}
$$
The visible argument $r$ belongs to $[0,1]$. However the normalization of the field will also provide bounds for this polynomial at negative arguments.

For all $j\ge0$ both multipliers are positive. Expand $w=c\cos\theta+s\sin\theta$; only even sine powers survive. Also
$$
 U_j-V_{j+1}
 =\frac{s}{j+1}\int\sin\theta\, w^{j+1}\,d\theta\ge0
$$
by $\cos\theta=cw+s w'$ and integration by parts, again using the sine powers. At fixed inclination $U_j\ge c_i/\sqrt{j+1}$ with some $c_i>0$: a window of width comparable to $1/\sqrt{j+1}$ near $\theta=i$ contributes at least this order. The part with $w<0$ has $|w|\le\sin i<1$ and is exponentially small. Adjust the constant for small indices by positivity.

The highest degree $\ell$ present produces degree $\ell+1$ in $Q$, so (2) is injective with range of codimension two in degrees through $L+1$. Gaussian convolution is injective by Fourier transformation. At $i=\pi/2$ odd $\ell$ would be invisible by reflection, an excluded case.

\newpage

## 5. A lowering map with positive columns

We will control inversion of (2) without introducing an exponential factor. Write $\mathcal B C_j=C_{j-1}$ for $j\ge1$ and $\mathcal B C_0=0$. Thus $D=\mathcal B A$. We claim that every column $\mathcal B t^m$ has nonnegative monomial coefficients of sum at most one.

On the polynomial space define $N C_j=j C_j$ and
$$
 \mathcal D=(t^2-1)\partial_t^2+4t\partial_t=N(N+3).
$$
The equality follows by differentiating the Legendre equation. The usual derivative recurrence, or the same equation with the Legendre recurrence, gives
$$
 \mathcal B=[(1-t^2)\partial_t+tN](N+2)^{-1}.
 \tag{3}
$$
Indeed the numerator sends $C_j$ to $(j+2)C_{j-1}$, with zero at $j=0$.

The inverse has the representation
$$
 (N+2)^{-1}=\frac1\pi\int_0^\infty
 \frac{\sqrt u}{u+1/4}\,(\mathcal D+9/4+u)^{-1}\,du .
 \tag{4}
$$
On each eigenvector this is elementary: for $a,b>0$ the integral of $\sqrt u/[(u+a^2)(u+b^2)]$ is $\pi/(a+b)$ by $u=v^2$ and partial fractions. Use $a=1/2,b=j+3/2$. Only finite-dimensional polynomial spaces are involved.

The constant $9/4$ will matter. For $z\ge9/4$, write $f=(\mathcal D+z)^{-1}t^m$. Its coefficients vanish outside the parity of $m$, the top one is $1/(m(m+3)+z)$, and descending gives
$$
 \frac{f_{k-2}}{f_k}=\frac{k(k-1)}{(k-2)(k+1)+z}<1
$$
for $k=m,m-2,\ldots$ with $k\ge2$.

\newpage

## 6. No large growth from triangular inversion

Put $v=(N+2)^{-1}t^m$. By (4), $v_k\ge v_{k-2}\ge0$ for the indicated parity, with negative indices read as zero. Since $Nv=t^m-2v$, (3) shows that at degree $k-1$, $1\le k\le m$,
$$
 [t^{k-1}]\mathcal B t^m=k(v_k-v_{k-2})\ge0
$$
for matching parity. There are no terms of degree $m$ or higher by the definition on the $C_j$ basis.

The expansion of $t^m$ in the $C_j$ basis is also nonnegative by iterating
$$
 t C_j=\frac{j+1}{2j+3} C_{j+1}
        +\frac{j+2}{2j+3}C_{j-1},
$$
with $C_{-1}=0$. Since $C_j(1)=(j+1)(j+2)/2$ increases, evaluating after lowering gives at most one. This proves the column claim.

Write $|Q|_1$ for the sum of absolute monomial coefficients, not a function norm. Divide the coefficient of degree $j+1$ in (2) by $U_j$:
$$
 A_j=Q_{j+1}/U_j+(V_{j+1}/U_j)(\mathcal B A)_{j+1}.
$$
The last term as a map of coefficient vectors has induced one-norm at most one and lowers degree by at least two. The inverse for this recursion is a terminating geometric series of norm at most $L+1$. Consequently
$$
 |A|_1\le C_i(L+1)^{3/2}|Q|_1 .
$$
By orthogonality of the $C_j$ in weight $1-t^2$ and their squared norms $2(j+1)(j+2)/(2j+3)$, the field norm of Section 1 is at most a fixed multiple of $|A|_1$.

\newpage

## 7. Norms on the extended interval

Write $B_*$ for the surface root mean square of the field, now allowing arbitrary amplitudes. Throughout, “polynomial factor” means bounded by $C(L+1)^C$ with constants independent of degree. From Section 6 and (2),
$$
 B_*\le C_i(L+1)^{3/2}|Q|_1,\qquad
 \max_{[-1,1]}|Q|\le C(L+1)^C B_* .
 \tag{5}
$$
For the second bound use the angular integral before expanding monomials:
$$
 Q(r)=\int\cos\theta\,[r\cos\theta\, A(rw)-cD(rw)]\,d\theta .
$$
For $|r|\le1$, $|rw|\le1$. The Legendre bound $|P_j|\le1$ on this interval and Markov's derivative inequality bound $C_j$ by $(j+1)^2$. Summing with Cauchy–Schwarz proves (5). No interpretation of negative $r$ as another observed chord is intended.

For any real polynomial $Q$ of degree at most $n$ define
$$
 f_Q(x)=rQ(r)\ \ (|x|<1),\qquad f_Q(x)=0\ \ (|x|\ge1),
 \qquad m_n(\sigma)=\min_{|Q|_1=1}\|G_\sigma*f_Q\|_2 .
$$
The first inequality of (5) implies
$$
 s_L(i,\sigma)\ge m_{L+1}(\sigma)/[C_i(L+1)^{3/2}].
 \tag{6}
$$
Using the opposite direction requires care. The range has two linear constraints and (5) involves two different polynomial norms. We will exploit the sign pattern of the minimizing coefficients and spend four degrees to match the constraints.

All minima here are positive by injectivity on finite-dimensional spaces. This does not give a rate by itself.

\newpage

## 8. A positive Gram structure

For $\sigma>0$ the scalar squared norm is a quadratic form in the coefficients of $Q$. Its Gram matrix $H=H_n(\sigma)$ indexed from $0$ through $n$ satisfies
$$
 \begin{aligned}
 H_{ij}&=\sum_{k=0}^\infty w_k M_{ki}M_{kj},\\
 w_k&=\frac{(2\sigma^2)^{-2k}}{2\sqrt\pi\sigma(2k)!},\\
 M_{kj}&=\int_{-1}^1 e^{-x^2/(4\sigma^2)}
                          x^{2k}(1-x^2)^{(j+1)/2}\,dx .
 \end{aligned}
 \tag{7}
$$
Indeed the inner product kernel is $G_{\sqrt2\sigma}(x-y)$. Expand $\exp(xy/(2\sigma^2))$ and use evenness. The expansion is absolutely convergent on the compact square.

Every minor of $M$ of order $d$ in increasing row and column indices has sign $(-1)^{d(d-1)/2}$, strictly. To see this, change to $x\in(0,1)$ and put the common factor $2r e^{-x^2/(4\sigma^2)}$ in the measure. Expand the determinant and symmetrize the integration variables. The result is the integral over ordered points of the product of the two alternants in $x^2$ and $r$. For increasing nonnegative integer powers an alternant at increasing positive points is positive: the ordinary Vandermonde is multiplied by a Schur polynomial with nonnegative coefficients. The $r$ values here are decreasing.

By Cauchy–Binet, every minor of $H$ with increasing indices is positive. This holds also for truncations retaining at least $n+1$ terms. Passing to the infinite sum cannot lose strictness since every summand in the minor expansion is positive. Thus $H^{-1}$ has strictly alternating signs $(-1)^{i+j}$ by cofactors.

\newpage

## 9. Scalar extremizers and the unbroadened norm

Let $e_j=(-1)^j$ be the entries of a column $e$. If $b$ is the coefficient vector of $Q$, then $|Q|_1$ is the largest pairing of $b$ with a sign vector. Maximizing its square over $b^\top H b\le1$ gives
$$
 m_n(\sigma)^{-2}=\max_{\delta_j=\pm1}\delta^\top H^{-1}\delta
                 =e^\top H^{-1}e.
 \tag{8}
$$
The checkerboard signs justify the last equality. A minimizing polynomial has coefficients proportional to $H^{-1}e$ and thus, after normalization,
$$
 Q(-1)=|Q|_1=1,\qquad \max_{[-1,1]}|Q|=1.
 \tag{9}
$$
At zero width the Gram entries are moments of $r^{i+j}$ for the positive measure $2r^3\,dr/\sqrt{1-r^2}$. The same alternant argument with both orders increasing gives (8)–(9).

For the unbroadened signal, let $U=\max_{[0,1]}|Q|$. Then
$$
 U\le C(n+1)^4\|f_Q\|_2.
$$
Indeed Markov's inequality gives a subinterval of length at least $c/(n+1)^2$ with $|Q|\ge U/2$, on which one integrates against the above weight. Its mass is bounded below by a constant times the fourth power of the length.

The Chebyshev extremal inequality for extrapolation from $[0,1]$ bounds $|Q(-1)|\le |T_n(-3)| U$, with $T_n(\cos t)=\cos(nt)$. Since $|T_n(-3)|=(\rho^n+\rho^{-n})/2$, (9) gives
$$
 m_n(0)\ge c(n+1)^{-4}\rho^{-n}.
$$
Conversely $T_n(2r-1)$ has visible maximum one and coefficient norm at least its modulus at $-1$. This gives the matching upper bound up to polynomial factors.

\newpage

## 10. A moment cannot be too small

Here and below $C$ can increase between estimates. We give a crude exponential lower bound for one of the moments
$$
 m_k[Q]=\int_{-1}^1 e^{-x^2/(4\sigma^2)} x^{2k} f_Q(x)\,dx,
 \qquad 0\le k\le n,
$$
for any polynomial with $|Q|_1=1$. This notation with square brackets denotes a moment, not the minimum in Section 7.

List the sign-changing zeros $u_j$ of $Q$ in $(0,1)$ and set $P(r)=\prod_j(r^2-u_j^2)$, or one for an empty list. Then $PQ$ has one sign on $[0,1]$. As a polynomial in $x^2=1-r^2$, $P$ has coefficient norm at most $2^n$.

On $I=[1/4,3/4]$ we have
$$
 \int_I\log|PQ|\,dr\ge-C(n+1).
$$
Indeed for $Q=b\prod(r-z_j)$ the normalization implies $|b|\prod(1+|z_j|)\ge1$. The integrals of $\log(|r-z|/(1+|z|))$ are uniformly bounded below: outside $|z|\le2$ the ratio is bounded away from zero, and inside one uses the integrable negative part of $\log|r-\Re z|$. The monic polynomial $P$ has the same lower estimate. Jensen's inequality gives $\int_I|PQ|\ge e^{-C(n+1)}$.

Integrate the signed product in the moment measure. On $I$ the Jacobian times the factor $r$ is bounded below, and the Gaussian weight is at least $e^{-1/(4\sigma^2)}$. There is no cancellation elsewhere. Expanding $P$ in $x^2$ yields
$$
 \max_{0\le k\le n}|m_k[Q]|
       \ge \exp[-C(n+1)-1/(4\sigma^2)] .
 \tag{10}
$$

\newpage

## 11. Fixed width and the wide end of the transition

Equations (7) and (10) give
$$
 m_n(\sigma)\ge e^{-C(n+1)-1/(4\sigma^2)}
                  \min_{0\le k\le n}\sqrt{w_k}.
 \tag{11}
$$
The minimum occurs at an endpoint since the ratios $w_{k+1}/w_k$ decrease. In the other direction, in the $L$-dimensional physical space choose a nonzero vector killing the first $L-1$ moments (indices $0$ through $L-2$). After field normalization all moments have at most polynomial size by (5). Therefore
$$
 s_L(i,\sigma)\le C(L+1)^C
                  \left(\sum_{k\ge L-1}w_k\right)^{1/2}.
 \tag{12}
$$
This is a dimension argument, without any sign condition on the field.

For fixed $\sigma>0$, the sum is bounded by twice its first term eventually, and
$$
 \log\sqrt{w_n}=-n\log n+O_\sigma(n)
$$
by Stirling's formula. Use (6) and (11) with $n=L+1$ and compare with (12). This proves the fixed-width result.

For $\sigma=\tau/\sqrt L$ at any fixed $\tau>0$, (11) with $n=L+O(1)$ gives a lower bound $e^{-C_\tau L}$ for the scalar norm. Thus the rates in (1) are bounded above. For $\tau\ge1$ the sum in (12) is again controlled by a constant times the first term for large $L$. In this range
$$
 \frac{\log\sqrt{w_{L+O(1)}}}{L}
       \longrightarrow 1-\log(4\tau^2).
$$
The additional term $1/(4\sigma^2)$ in (11) costs $1/(4\tau^2)$ in rate. Together these bounds give the $2\log\tau+O(1)$ assertion of Section 2, with the degree limit taken first.

\newpage

## 12. Spending four degrees on the constraints

Given the extremizer $Q$ of degree at most $n=L-3$ in (9), choose
$$
 P(r)=b_0+b_1r^2+b_2r^4,\qquad \max |b_j|=1
$$
so $P Q$ lies in the physical range of degree through $L+1$. Such a real polynomial exists because of the two constraints of Section 4. The field producing it has root mean square bounded below by an inverse polynomial in $L$.

Indeed $|Q|\ge1/2$ on an interval at $-1$ of length $c/(n+1)^2$ by the derivative bound on $[-1,1]$. A polynomial of degree at most four with the indicated normalization has maximum modulus at least a constant times the fourth power of this length there. This follows by interpolation at five equally spaced points and the bound on the inverse products of their spacings. Now use the second inequality of (5).

For $\sigma=0$ we have $\|f_{PQ}\|_2\le3\|f_Q\|_2$, proving
$$
 s_L(i,0)\le C(L+1)^C m_{L-3}(0).
$$
Combined with (6) and Section 9 this proves the sharp unbroadened rate.

With broadening, pointwise multiplication before convolution cannot be estimated this way. Multiplication by $P$ might undo cancellations that made the convolution small. However $P(r)$ is a fixed-degree polynomial in $x$ with bounded coefficients. The corresponding operation **after** smoothing is a differential operator. We next show that it costs at most polynomial factors at the transition scale.

All degree shifts in this argument are fixed. The minimum with negative subscript is never needed: asymptotic comparisons involving $L-3$ are for large $L$ only.

\newpage

## 13. Multiplication before smoothing

Take $n=L+O(1)$, $\sigma=\tau/\sqrt L$, $\tau>0$ fixed, $|Q|_1=1$ and $v=G_\sigma*f_Q$. Then $\|v\|_2\ge e^{-C_\tau L}$ by (11), while $|f_Q|\le1$ on its support. For each fixed $a,b\ge0$ integral,
$$
 \|y^a v^{(b)}(y)\|_2\le C_{\tau,a,b}(L+1)^C\|v\|_2 .
 \tag{13}
$$
For the derivative, split the Fourier integral at $|\xi|=K L$ in the convention $e^{-ix\xi}$. The low part costs $(K L)^b$. The multiplier on the high part is $|\xi|^b e^{-\tau^2\xi^2/(2L)}$. For fixed sufficiently large $K$ its supremum is at most $e^{-(C_\tau+1)L}$ for large $L$, and $\|f_Q\|_2\le\sqrt2$. This proves (13) for $a=0$.

On $|y|\le L$ the additional cost is at most $L^a$. On $|y|>L$, use the derivative of the Gaussian directly in the convolution, bounding it by $C_b\sigma^{-b-1}\exp[-(|y|-1)^2/(4\sigma^2)]$. Even after multiplication by $y^a$ the tail is negligible compared to the lower bound on $\|v\|_2$.

Since $G_\sigma*(x f)=(y+\sigma^2\partial_y)(G_\sigma*f)$, iteration and (13) show that multiplication by $P$ in Section 12 costs at most a polynomial factor. This proves
$$
 s_L(i,\tau/\sqrt L)\le C_\tau(L+1)^C m_{L-3}(\tau/\sqrt L).
 \tag{14}
$$
The field normalization is included using the lower bound on field strength in Section 12.

\newpage

## 14. Inclination drops out of the rate bounds

Define the scalar rates
$$
 d_n(\tau)=-n^{-1}\log m_n(\tau/\sqrt n).
$$
For $n=L+O(1)$ changing the width from $\tau/\sqrt L$ to $\tau/\sqrt n$ changes the minimum by at most a bounded factor depending on $\tau$ and the allowed shift. In fact on $|\xi|\le K L$ the two Fourier multipliers have ratio between fixed positive constants since $|1/n-1/L|=O(L^{-2})$. Both high-frequency norms are negligible by the estimate of Section 13, uniformly for $|Q|_1=1$. Compare the two norms on the same $Q$, then minimize.

It follows from (6), (14) and the boundedness of the rates that
$$
 \begin{aligned}
 D_-(\tau)&=\liminf_{n\to\infty} d_n(\tau),\\
 D_+(\tau)&=\limsup_{n\to\infty} d_n(\tau).
 \end{aligned}
 \tag{15}
$$
Indeed the two bounding sequences use $L+1$ and $L-3$, each of which runs through all sufficiently large integers. This does not presume that consecutive scalar rates differ by $o(1)$. Thus both limits in the extended sense of lower and upper limits are independent of fixed inclination.

The same low-frequency comparison shows that on any compact positive interval of $\tau$, the two limiting functions are locally Lipschitz. Choose $K$ uniformly using (11). Changing $\tau$ to $\tau'$ on the low part costs at most a factor $\exp(K^2 n|\tau^2-\tau'^2|/2)$ in either direction. High parts change the logarithms by $o(1)$ since their norms are uniformly negligible. Divide by $n$ and pass to the lower or upper limit. Both functions are also nondecreasing by the Fourier multipliers.

Equation (15) reduces the question to one scalar sequence with the explicit Gram formula (8). Its dependence on $n$ remains in both the size and the entries of the matrix.

\newpage

## 15. A low-frequency test for narrow lines

We prove that for every $\eta>0$ there is a finite $K_\eta$ such that for all large $n$ and all real polynomials of degree at most $n$,
$$
 \|\mathbf1_{|\xi|\le K_\eta n}\widehat{f_Q}\|_2
      \ge e^{-\eta n}\|f_Q\|_2 ,
 \tag{16}
$$
with unitary Fourier normalization. We do not need a fixed fraction of the norm. Some signals can concentrate close to the projected limb where the change of variable $r=\sqrt{1-x^2}$ is singular.

Normalize $|Q|_1=1$. Take $0<d<1/2$ and $U_d=\max_{[d,1]}|Q|$. Extrapolation from $[d,1]$ gives
$$
 U\le e^{\alpha_d n} U_d,\qquad
 \alpha_d=\operatorname{arcosh}\frac{1+d}{1-d}\to0
$$
for $U=\max_{[0,1]}|Q|$. The same Markov argument as in Section 9 bounds the squared mass of $f_Q$ on $r\ge d$ from below by $c_d(n+1)^{-C} U_d^2$. Also $\|f_Q\|_2\le\sqrt2 U$.

For an integer $m=\lceil\epsilon n\rceil$ with $0<\epsilon<1$, take
$$
 h=(1-x^2)^m f_Q
$$
on the support, zero elsewhere. Then $\|h\|_2\le\|f_Q\|_2$, and $\langle h,f_Q\rangle$ is at least
$$
 c_d(n+1)^{-C}e^{-2n\alpha_d} d^{2m}\|f_Q\|_2^2 .
$$
Choosing $d$ small first and $\epsilon$ sufficiently small second makes this at least $e^{-\eta n/2}\|f_Q\|_2^2$ for large $n$. The extra powers at the endpoints allow many integrations by parts.

\newpage

## 16. Frequency cutoff with exponential accuracy

The summands of $h$ before weighting by coefficients are
$$
 (1-x)^\nu(1+x)^\nu,\qquad \nu=m+(j+1)/2,\quad 0\le j\le n,
$$
on $[-1,1]$. Their derivatives up to order $m-1$ vanish at the endpoints, and all remaining exponents after $m$ derivatives are positive. The product rule, bounding each falling factor by $3n$ for large $n$, gives
$$
 \|h^{(m)}\|_2\le e^{C n}(6n)^m .
$$
This uses $|Q|_1=1$ and bounds the powers of $1\pm x$ by powers of two. Extension by zero gives the same weak derivative without boundary masses. Therefore
$$
 \|\mathbf1_{|\xi|>Kn}\widehat h\|_2\le e^{Cn}(6/K)^m.
$$
By the lower estimate on $m_n(0)$ from Section 9 we can choose $K=K_\eta$ large enough that the last expression is at most $\tfrac12 e^{-\eta n/2}\|f_Q\|_2$. Plancherel and Cauchy–Schwarz applied to the pairing of Section 15 give (16) for large $n$.

With width $\tau/\sqrt n$ the retained band loses at most a factor $e^{-K_\eta^2\tau^2 n/2}$ in norm. Hence
$$
 \log\rho\le D_-(\tau)\le D_+(\tau)
       \le\log\rho+\eta+K_\eta^2\tau^2/2 .
$$
Here the first inequality uses contractivity of smoothing, and the last uses (15). Taking $\tau$ to zero and then $\eta$ to zero proves both endpoint limits. By monotonicity the unbroadened rate also holds whenever $\sigma_L\sqrt L\to0$.

This test is deliberately coarse. It does not identify the leading size of the rate change for small positive $\tau$.

\newpage

## 17. Hiding a signal at low frequencies

For the strict inequality take $0<\delta<1/4$, to be chosen, and
$$
 k=\lceil\delta n\rceil,\quad m=n-k,\qquad
 Q(r)=r^k T_m(2r-1).
$$
Before normalizing coefficients, $|Q|\le1$ on $[0,1]$ and $|Q|_1\ge|Q(-1)|\ge\rho^m/2$. The factor $r^k$ is important: without it the edge terms of the following contour argument need not be small enough.

Use $-\pi\le t\le\pi$ with
$$
 R(t)=\cos^2(t/2),\qquad
 X(t)=\sin(t/2)\sqrt{1+\cos^2(t/2)} .
$$
Then $X$ increases from $-1$ to $1$, $R=\sqrt{1-X^2}$ on this interval and $2R-1=\cos t$. Up to the Fourier normalization,
$$
 \widehat{f_Q}(\xi)
 =\int_{-\pi}^\pi e^{-i\xi X(t)} R(t)^{k+1}
                      X'(t)\cos(mt)\,dt .
 \tag{17}
$$
All factors are holomorphic in a fixed neighborhood of the real interval, choosing the positive real branch of the square root there. Choose a sufficiently narrow closed strip rectangle of half-height $b>0$ so this holds and
$$
 d=\sinh^2(b/2)<1/\rho .
$$
In this rectangle let $C\ge1$ bound $|X'|$, so $|\Im X(t+iy)|\le C|y|$ for real $t$. The maximum of $|R|$ is at most $U_b=\cosh^2(b/2)$, and $|R(\pm\pi+iy)|\le d$ on the two vertical sides.

These bounds permit a single frequency fraction independent of $\delta$ and $\tau$.

\newpage

## 18. Strict loss for every positive transition width

Split the cosine in (17) into its exponentials. Shift the path for $e^{imt}$ upward by $ib$ and that for $e^{-imt}$ downward by the same distance. If $|\xi|\le\lambda n$ with $\lambda=1/(4C)$, then for large $n$ along these shifts
$$
 |e^{\pm im(t+iy)} e^{-i\xi X(t+iy)}|
     \le e^{-n|y|/3}
$$
on the respective sides, since $m\ge3n/4-1$. Choose $\delta$ small enough that $\delta\log U_b<b/12$. The horizontal contributions are $O(e^{-bn/4})$. The vertical sides contribute $O(d^k)$. This proves the uniform low-frequency bound
$$
 |\widehat{f_Q}(\xi)|\le C_b(e^{-bn/4}+d^k).
$$
At higher frequencies the Gaussian multiplier is at most $e^{-\lambda^2\tau^2 n/2}$ and the unsmoothed norm is bounded. Thus
$$
 m_n(\tau/\sqrt n)\le C_b\sqrt n\,\rho^{-m}
   (e^{-bn/4}+d^k+e^{-\lambda^2\tau^2 n/2}).
$$
By (15),
$$
 D_-(\tau)\ge (1-\delta)\log\rho+
 \min\{b/4,\delta\log(1/d),\lambda^2\tau^2/2\}.
 \tag{18}
$$
For any fixed positive $\tau$, choose $\delta>0$ small enough that both $b/4$ and $\lambda^2\tau^2/2$ exceed $\delta\log\rho$. The middle term exceeds it by the choice of $d$. This proves the strict increase over the unbroadened rate. Choosing $\delta$ as a sufficiently small fixed multiple of $\min(1,\tau^2)$ gives a gain at least $c_0\min(1,\tau^2)$ for an absolute $c_0>0$.

This completes the assertions of Section 2. None of the trial polynomials is asserted optimal.

\newpage

## 19. Changing the observable

For the physical field of Section 1 suppose that at the transition width one measures the original Stokes V signal in the unweighted norm of the full line. After removing fixed factors this is $\partial_y v$ for $v=G_\sigma*f_Q$. The rate bounds are the same. Indeed (13) applies to any polynomial of degree through $L+1$ after a scalar rescaling. It gives
$$
 \|v'\|_2\le C_\tau(L+1)^C\|v\|_2 .
$$
In reverse, integrate by parts on the full real line:
$$
 \|v\|_2^2=-2\int y v(y)v'(y)\,dy
 \le2\|yv\|_2\|v'\|_2.
$$
There are no boundary terms by Gaussian decay. Apply (13) again. Thus taking a single derivative changes the minimum by at most polynomial factors at any fixed positive $\tau$. This comparison concerns the specified norms, not equality of noise covariance matrices.

Likewise the rates are unchanged for any width sequence $\sigma_L$ with $\sqrt L\sigma_L\to\tau>0$. Sandwich between two nearby fixed parameters and use continuity from Section 14. If $\sqrt L\sigma_L\to\infty$, the rate diverges by comparison with arbitrarily large fixed parameters and Section 11.

These results locate the transition, but the main problem is to compute its shape. At present (16) controls an arbitrarily small exponential leakage into a wide low-frequency band. The hiding construction uses a particular compromise between the degree spent at the limb and that spent on oscillations. These two estimates have no reason to be sharp at the same parameter.

\newpage

## 20. A determinant formulation

For $\sigma=\tau/\sqrt n$ and $H=H_n(\sigma)$ let $\widetilde H$ be the Gram matrix at the same width for the $n$ polynomials
$$
 (1+r)r^j,\qquad 0\le j<n .
$$
Then
$$
 m_n(\sigma)^2=\frac{\det H}{\det\widetilde H}.
 \tag{19}
$$
To verify this, (8) says that fixing $Q(-1)=1$ and minimizing the output norm gives the same optimum as fixing the coefficient one-norm. The affine space is $1+(1+r)\mathbb R_{n-1}[r]$. In the ordered basis $1,1+r,r(1+r),\ldots,r^{n-1}(1+r)$ the change-of-basis determinant is one. Orthogonal projection off the last $n$ basis vectors gives the Schur complement (19).

Equivalently one needs the limit of
$$
 (2n)^{-1}\left(\log\det\widetilde H-\log\det H\right).
$$
This form involves an adjacent dimension and an insertion factor, both at the same width. For example the elementary Gram integral follows by expanding determinants and integrating products of columns: the full Gram determinant is the integral of the squared evaluation determinant of the $n+1$ convolved basis functions on the output line, divided by $(n+1)!$. The same formula applies in dimension $n$ for $\widetilde H$.

A leading asymptotic for each log determinant with an error $o(n^2)$ would not by itself give the needed precision in the difference. The sign structure leading to (8) is useful here. It removes optimization over coefficient signs exactly and leaves just evaluation at a single point outside the visible interval.

\newpage

## 21. Enclosing finite rates

In **enclose.py** we keep $0\le k<K$ in (7), with $K\ge n+1$. The moments of order zero are
$$
 M_{0j}=\mathrm B(1/2,b)\,
 {}_1F_1(1/2;b+1/2;-1/(4\sigma^2)),\qquad b=(j+3)/2 ,
$$
by the beta integral with variable $x^2$. Since $x^2=1-r^2$, use $M_{k+1,j}=M_{kj}-M_{k,j+2}$. This recurrence needs guard digits. Ball arithmetic tracks the cancellations.

The discarded form is positive semidefinite. For coefficient norm one the error is at most
$$
 T=4w_K/(1-w_{K+1}/w_K)
$$
provided the ratio is below one, by the uniform bound two on the absolute moments. Thus (8) applied to the truncated matrix gives a lower bound on $m_n^2$, and adding $T$ gives an upper bound.

For physical fields construct the matrix $M$ of (2) on coefficients scaled by $\sqrt{\ell+1}$ to give Euclidean field norm. The angular integrals reduce by expansion to
$$
 \int_{-\pi/2}^{\pi/2}\sin^{2j}\theta\cos^k\theta\,d\theta
 =\mathrm B(j+1/2,(k+1)/2).
$$
For the truncated physical Gram matrix $H_*=M^\top H_{\rm trunc} M$, the least eigenvalue is between $Z^{-1/h}$ and $(L/Z)^{1/h}$ where $Z=\operatorname{tr}(H_*^{-h})$, $h=256$. This follows by retaining one or all of the positive inverse eigenvalue powers. For the full least eigenvalue add $(L+2)T\|M\|_F^2$ to the upper bound only: evaluate the tail at a minimizing unit eigenvector $b$ of the truncated form and use $\|M b\|_1^2\le(L+2)\|M\|_F^2$.

\newpage

## 22. An independent expansion and finite results

For $\tau=1$, $i=\pi/3$, the following finite rates are enclosed by the indicated open intervals. Column two is physical, column three is scalar with $n=L$.
$$
 \begin{array}{c|c|c}
 L&-L^{-1}\log s_L&d_L(1)\\ \hline
 2&(1.4878513,1.4878514)&\text{--}\\
 4&(2.1744329,2.1744330)&(4.20416,4.20417)\\
 8&(2.8754939,2.8754940)&(4.02294,4.02295)\\
 16&(3.28414,3.28449)&(3.92756,3.92757)\\
 32&(3.51979,3.52001)&(3.87850,3.87851)\\
 64&\text{--}&(3.85360,3.85361)
 \end{array}
$$
The first three physical intervals use **alternate.py**. Expand $\exp[-L(x-y)^2/4]$ directly through degree 127 in the exponent. The uniform remainder is at most $L^{128}/128!$ by the Taylor bound on the negative real axis. The binomial expansion leaves only even integrals of the form $\mathrm B(k+1/2,(j+3)/2)$. The code retains the prefactor $\sqrt L/(2\sqrt\pi)$, and converts the kernel error to a physical form error as in Section 21. To test a lower eigenvalue threshold, shift up that threshold by the error and verify positive leading principal minors after subtraction. For an upper threshold, reduce it by the error and check that the shifted determinant is negative. These are sufficient tests by symmetry and eigenvalue perturbation.

As a separate diagnostic **disk.py** integrates the field directly on the projected disk and then convolves at velocity nodes. Its floating-point values agree to displayed working precision at low degree, but cannot resolve large degrees reliably. **lowering.py** checks angular identities through degree 18. No finite table decides convergence in (1).

\newpage

## 23. What would resolve the problem?

The empirical approach of the two columns in Section 22 is not a proof of a common limit. Even the sign of their finite difference is not required in (15). The possible discrepancy in lower and upper limits is the open part.

An affirmative result should identify the function of $\tau$. One option would be an explicit variational formula with matching upper and lower rates. Another would be a sequence of computable enclosures with proven convergence to the rate, controlling all sufficiently large degrees. Such a result should reproduce the unbroadened endpoint and the large-$\tau$ growth of Section 2. If convergence fails at some parameter, separating two subsequences of the true rates there would suffice to show that failure. The problem asks for all fixed positive parameters.

The scalar problems (7)–(8) and (19) can be used in place of the physical minimum by (15). Local Lipschitz control on positive parameter intervals can help transfer convergence from a dense subset. In using a family of finite matrices it is necessary to control the degree-dependent weight; fixed-width asymptotics alone do not do this.

A different inverse problem would arise for arbitrary vector fields, stellar spots or discrete sampling. In particular no finite set of pixels can injectively measure a family of arbitrarily large linear dimension. The question here uses a continuous full-line profile with no noise model. It asks about the worst signal relative to physical field strength in that idealization. The observable has been chosen to keep rotational smearing and finite spectral width explicit while avoiding unknown nuisance maps.

The proof of the preceding rate bounds, the reduction of the constraints and the finite enclosures are submitted for review.

\newpage

## 24. Sources and status

[1] O. Kochukhov, [Diagnostic of stellar magnetic fields with cumulative circular polarisation profiles](https://arxiv.org/abs/1505.07266v1), Section 2.1, in particular Eqs. (9)–(16). We specialize to uniform brightness and a common local profile.

[2] J. R. Andersson et al., [Probabilistic Zeeman-Doppler imaging of stellar magnetic fields. I. Analysis of tau Scorpii in the weak-field limit](https://arxiv.org/abs/2505.04437v1). This gives a weak-field linear model with Gaussian line shape and discusses the role of priors.

[3] O. Kochukhov and G. A. Wade, [Magnetic field topology of tau Sco. The uniqueness problem of Stokes V ZDI inversions](https://arxiv.org/abs/1511.07881v1), especially Section 2.2.3. The relation between field components is physically significant. We use a decaying exterior potential and only axisymmetric terms.

[4] R. Luger et al., [Mapping stellar surfaces III: An Efficient, Scalable, and Open-Source Doppler Imaging Model](https://arxiv.org/abs/2110.06271v1), Section 3.2 and Appendix A. Polynomial strip integration has prior use for brightness mapping.

[5] M. J. Martínez González and A. Asensio Ramos, [Analytical calculation of Stokes profiles of rotating stellar magnetic dipole](https://arxiv.org/abs/1206.2502v1). Related analytical forward modeling for a dipole.

[6] O. Kochukhov, A. Al Kanale and J. Braithwaite, [Zeeman–Doppler imaging of early-type stars](https://arxiv.org/abs/2611.12390v1). Tests with simulated fields address reconstruction fidelity in a broader model.

We did not locate a statement or determination of (1) in the searches checked through 27 December 2026. We submit it as a new question, without claiming an exhaustive priority search.
