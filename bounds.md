# A finite bandwidth correction for reversing JFO bearings

## Statement

For the primary $K=6$ class in [PC-90025](https://github.com/OpenRSI-Foundation/physics-commons/issues/617), the proposed bounds on every weak solution at the stated operating point are

$$
 W_{\rm net}\le \frac{78715761401849028759}{50000000000000000000}<1.574316,
 \qquad
 W_{\rm net}-\frac{500}{183}F
 \le -\frac{19820660762454831}{25000000000000000000}<0.
$$

Thus $\mu_{\rm eff}>0.366$ when $W_{\rm net}>0$. These are computer-assisted claims for expert review. The proof uses the horizontal bandwidth and both reflection symmetries. No claim is made for arbitrary measurable textures.

The starting point is Denis Titov's [paired-pressure argument](https://github.com/DTitovAI/physics-commons-research/blob/e1684b39e88221bb4db85f6ae3e29f8fd3dc95be/pc-90025-mirror-pressures/proof.md) in [#671](https://github.com/OpenRSI-Foundation/physics-commons/issues/671). The additional restriction is that a slice spanning two thickness levels must spend a calculable length in each intermediate thickness interval. We charge the resulting deficit in the pressure envelope. On slices that avoid one of the levels, we choose different test coefficients.

## 1. A floor on the transported mass

Let $a=h^3$, $P=p/120$, $c=p_a/120=1/600$, $m=h\theta$. On $\mathbb T^1\times(0,1)$,

$$
\int a\nabla P\cdot\nabla\phi=\int m\phi_x,\qquad
P\ge0,\quad 0\le m\le h,\quad P(h-m)=0.
$$

Tests are periodic with zero trace on the two supply edges, where the trace of $P$ equals $c$. We use the slice form of [Walter Lehn's mass argument](https://github.com/xallace/physics-commons-tribo-jfo-2d/blob/cbcd88a09fa7d10aea36646f5bf3a21971c58f83/log.md), also detailed in #671. Specifically $m(x,y)\ge\min_s h(s,y)$ almost everywhere.

Indeed $J=\int_{\mathbb T^1}aP_y\,dx$ is constant in $y$. The absolutely continuous $G(y)=\int_{\mathbb T^1}aP\,dx$ has positive boundary values and $|G'-J|\le\|a_y/a\|_\infty G$. Integrating from the lower edge when $J\ge0$ and from the upper edge otherwise shows $G>0$. Thus almost every horizontal slice has a positive-measure set where $P>0$.

For nonnegative smooth interior $\phi$ use the test $\phi(1-\eta)$ with $\eta=\min(P/\epsilon,1)$. The term involving $-\eta'(P)|\nabla P|^2$ is nonpositive. The remaining diffusion term tends to zero by Sobolev locality. The right side equals $\int m\phi_x+\int h_x\phi\eta$ by complementarity and integration by parts. We obtain $\partial_xm\ge\mathbf 1_{\{P>0\}}h_x$ in distributions. Testing by products and using a countable dense family of horizontal tests gives this inequality on almost every slice. Subtracting a primitive of the right side gives a nondecreasing representative on each lifted interval. At a dry Lebesgue point, integrate forward from wet Lebesgue points approaching the last essential wet point in the preceding period. The integral of $\mathbf 1_{\{P>0\}}h_x$ on the remaining arc tends to zero. At the starting points $m=h$, proving the slice floor.

## 2. Paired pressure envelope

Here we recall the reduction of #671, allowing a common lower bound $l$ for the two masses on each horizontal slice. Write $Q(x,y)=P(-x,y)$, $n(x,y)=m(-x,y)$ and

$$
S=(P+Q)/2,\quad O=(P-Q)/2,\quad r=|O|,\quad
M=(m+n)/2,\quad\delta=(m-n)/2.
$$

The weak equations for $S,O$ have horizontal fluxes $\delta,M$. Testing with $S-c,O$, respectively, and testing the $S$ equation with $S-r-c=\min(P,Q)-c$ gives

$$
\int (a|\nabla S|^2-\delta S_x)=0,\quad
\int (a|\nabla O|^2-MO_x)=0,\quad
\int a\nabla S\cdot(\nabla S-\nabla r)=0.
$$

The last right side vanishes because $\delta=0$ where both pressures are positive and $\nabla\min(P,Q)=0$ almost everywhere on its zero set. Put $d=1/2-y$. By integration by parts and reflection,

$$
W_{\rm net}/120=\int d S_y,\qquad F=\int[M/h^2+3a(|\nabla S|^2+|\nabla O|^2)].
$$

One can subtract $g(d)a S_y+b(d)O_x$ under the integral for any bounded odd $g$ and bounded $b$. Indeed the horizontal integral of $aS_y$ is constant and that of $O_x$ is zero.

On each half-period in $x$ let $\xi$ be its midpoint minus $x$, and $w=|\xi|$. The traces of $r$ vanish at $x=0,1/2,1$ and on both supply edges. For odd continuous piecewise affine $T(d)$ with $t=T'\ge0$ we have $\int T r_y=\int tr=\int t\xi r_x\le\int tw|O_x|$. This $T$ is common to all slice types below.

To bound $W_{\rm net}/120-\lambda F$, subtract the two zero-mean terms above, add $-T r_y+tw|O_x|$, and subtract the three zero-integral expressions with respective constant multipliers $\alpha,\beta,e$. Set

$$
 A=\alpha+e+3\lambda,\quad B=\beta+3\lambda,\quad D=AB-e^2/4,\quad
 C=A+B-e,\quad X=d-ga.
$$

The resulting integrand is

$$
 X S_y-T r_y+\alpha\delta S_x+(\beta M-b)O_x+tw|O_x|
 -a(A|\nabla S|^2+B|\nabla O|^2-e\nabla S\cdot\nabla r)-\lambda M/h^2.
$$

The verifier checks $A,D,C>0$. It suffices to take the largest of the following expressions with both signs tested.

$$
\begin{aligned}
E_1 &=\frac{BX^2-eXT+AT^2+A(\beta h-b\pm wt)^2}{4aD}-\lambda/h,\\
E_2 &=\frac{(X-T)^2+(\alpha(h-l)/2+\beta(h+l)/2-b\pm wt)^2}{4aC}
      -\lambda(h+l)/(2h^2),\\
E_3 &=-\lambda l/h^2 .
\end{aligned}
$$

For two full masses, complete the square separately in both derivative directions using $\nabla r=\pm\nabla O$, giving $E_1$. With one pressure positive and the other mass deficient, $\nabla r=\nabla S$ and $\nabla O=\pm\nabla S$ with the same sign as the mass difference. The integrand is affine in the deficient mass. Taking its upper endpoint gives the full-mass case. At the lower endpoint $l$, maximizing over $\nabla S$ gives $E_2$. When both pressures vanish their gradients vanish almost everywhere on that set, giving $E_3$.

## 3. Slices that cross a thickness interval

Fix $y$. The real trigonometric polynomial $h(\cdot,y)$ has degree at most six on the unit circle and takes values in $[1,5/2]$. The pointwise Bernstein inequality gives

$$
 |h_x|\le12\pi\sqrt{(h-1)(5/2-h)}.
$$

For a proof, normalize $f=(h-7/4)/(3/4)$. If $|f'|>12\pi\sqrt{1-f^2}$ somewhere, match its value and derivative sign there by a cosine of frequency six and amplitude slightly above one, with smaller derivative magnitude. At the twelve extrema of the cosine the difference alternates strictly in sign. In the interval containing the match the crossing is in the wrong direction, forcing two additional zeros there. This exceeds the twelve zeros possible for a nonzero trigonometric polynomial of degree at most six.

Suppose $\min_x h\le11/10$ and $\max_x h\ge23/10$. Divide $[11/10,23/10]$ into 48 intervals of length $1/40$. On each of the two arcs between a minimum and a maximum the thickness must traverse each interval $I$. Hence the length spent in $I$ is at least

$$
\frac{|I|}{6\pi\,\max_{h\in I}\sqrt{(h-1)(5/2-h)}}.
$$

This follows by applying the derivative bound to a traversal staying in $I$ on each arc. A nonconstant trigonometric polynomial spends zero length at the endpoints, so the lengths may be added. The checker upper-bounds each radical maximum at the projection of $7/4$ onto $I$, using an integer square root rounded up in units of $10^{-6}$. It uses $\pi<22/7$ and rounds the length down in units of $10^{-10}$. Call the resulting lower bound $L_I$.

## 4. Choices per slice

Use the [unchanged table](multipliers.json) of [Denis Titov](https://github.com/DTitovAI/physics-commons-research/blob/e1684b39e88221bb4db85f6ae3e29f8fd3dc95be/pc-90025-mirror-pressures/multipliers.json), with all integers divided by $10^7$. The data are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as specified in [#671](https://github.com/OpenRSI-Foundation/physics-commons/issues/671). Use the load table for $\lambda=0$ and the friction table for $\lambda=1/(120\cdot0.366)$. Take the global triple and the 50 successive slopes $t$ directly. Start at $T(0)=0$ and integrate those slopes on slabs of width $1/100$. Let $g_0,b_0$ denote the tabulated node values.

At the nodes $d=i/100$ on the positive half use these choices. Interpolate the chosen **node values** linearly within each slab, extend $g$ oddly and $b$ evenly. In the table $\epsilon=0$ for load and $1/300$ for friction.

| Slice | Allowed heights | $l$ | $g$ | $b$ |
| --- | --- | --- | --- | --- |
| Crosses both levels | $[1,5/2]$ | $1$ | $g_0$ | $b_0$ |
| Maximum at most $23/10$ | $[1,23/10]$ | $1$ | $g_0+d/45$ | $b_0-\epsilon$ |
| Minimum at least $11/10$ | $[11/10,5/2]$ | $11/10$ | $\max(d/16,g_0-d/32)$ | $b_0+1/40$ |

Choose the first applicable row for each actual slice. This selection is measurable and symmetric in $y$ by the prescribed centerline symmetry of $h$. Discontinuities in $g,b$ between slice types cause no derivative terms. The two zero integrals in section 2 still hold. The lower mass in the last row follows from section 1.

## 5. Exact envelope and integration

For each slice type separately, work on the 50 slabs in $|d|$ and 20 equal subintervals of $w\in[0,1/4]$. For fixed $h$ each branch in section 2 is a positive quadratic form in affine functions of $(d,w)$ plus a constant, or a constant alone. Thus the bilinear interpolant of corner upper bounds dominates throughout a rectangle.

At a corner, on a thickness interval $[L,R]$, each branch equals $P(h)/h^3$ with powers $0,1,2,3,6$ in $P$. Substitute $h=(L+Rz)/(1+z)$, $z\ge0$, and multiply numerator and denominator by $(1+z)^6$. All coefficients of the denominator are positive. The largest ratio of corresponding coefficients bounds the function, including at $R$ by continuity. Round up to units of $10^{-10}$ and maximize over branches and signs.

For the crossing type compute corner upper bounds $H_j$ on the full range and $H_{j,I}$ on each bin, with $j=0,\ldots,20$ the $w$ node at that slab endpoint. Put

$$
 \Delta_I=\max(0,\min_j(H_j-H_{j,I})).
$$

On bin $I$ one can subtract $\Delta_I$ from every $H_j$ at this endpoint while retaining a valid bound. Bilinear interpolation gives the same deduction interpolated in $d$, uniformly in $w$. The integral over $x$ of the unadjusted envelope is its trapezoidal average in $w$, since $w$ is uniform on $[0,1/4]$. Subtract $\sum_I L_I\Delta_I$ from that average. The deduction uses the minimum over all $w$ nodes, so it assumes no independence between $w$ and $h$.

For the other two slice types use the trapezoidal average over their own height range without a deduction. Take the largest of the three resulting values at each slab endpoint. Linear interpolation of these maxima dominates the upper estimate for every actual slice, even if its type changes inside a slab. Average both endpoints of all 50 slabs with equal weights, using each slab's own slope, and multiply by 120.

Running `python3 -I bounds.py` produces the two rational numbers in the statement. At positive load the second bound implies $F/W_{\rm net}>183/500$. All arithmetic in this last stage uses integers and fractions. The analytical reduction still requires review. The texture scores in part (a) are independent of this argument.
