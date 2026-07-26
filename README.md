# Exact qutrit counterexample to the CQC conjecture

> **Verification status.** The construction and its strict inequality are
> checked by two exact-arithmetic scripts, one of which is an independent
> reconstruction. This repository is public for scrutiny; the result has not
> yet undergone external peer review.

## Claim and literature status

Schneeloch, Broadbent, and Howell proposed that, for an arbitrary
finite-dimensional bipartite state and two local pairs of mutually unbiased
projective measurement bases \(Z,X\),

\[
 I(Z^A:Z^B)+I(X^A:X^B)\leq I(A:B).
\]

All logarithms are base 2.  See Eq. (1) and the paragraph immediately below
it in [Phys. Rev. A 90, 062119
(2014)](https://doi.org/10.1103/PhysRevA.90.062119), also available as
[arXiv:1404.6496](https://arxiv.org/abs/1404.6496).  The original statement
says that the first observable on each side is arbitrary and imposes only
local mutual unbiasedness on the second observable.

A paper published on 10 July 2026 still calls the conjecture open and restates
it for an arbitrary bipartite state in Sec. 3:
[Iqbal, Quantum Information Processing 25, 250
(2026)](https://doi.org/10.1007/s11128-026-05258-2).

The state below has local dimension 3 and violates the proposed inequality
exactly.

## Exact state

Let \(\omega=\exp(2\pi i/3)\), and define isometries from a qubit to a qutrit
by

\[
 V_A=
 \begin{pmatrix}
 1/\sqrt2&0\\
 0&1\\
 \omega/\sqrt2&0
 \end{pmatrix},
 \qquad
 V_B=
 \begin{pmatrix}
 1/\sqrt2&0\\
 1/\sqrt2&0\\
 0&1
 \end{pmatrix}.
\]

Use Pauli order \((\sigma_x,\sigma_y,\sigma_z)\), and set

\[
 T=
 \begin{pmatrix}
 -7/24&-3\sqrt3/16&-\sqrt2/24\\
 -7\sqrt3/24&3/16&-\sqrt6/24\\
 \sqrt2/12&0&2/3
 \end{pmatrix}.
\]

Define the two-qubit state

\[
 \tau=\frac14\left(I_4+
 \sum_{i,j=1}^3T_{ij}\sigma_i\otimes\sigma_j\right)
\]

and the qutrit-qutrit state

\[
 \rho=(V_A\otimes V_B)\tau(V_A\otimes V_B)^\dagger.
\]

This is an exact algebraic density matrix.  Its positivity does not rely on
numerical diagonalization.  Factor

\[
 T=U\,\operatorname{diag}(3/4,1/2,-3/8)\,R,
\]

where

\[
 U=
 \begin{pmatrix}
 -1/(2\sqrt3)&-1/\sqrt6&\sqrt3/2\\
 -1/2&-1/\sqrt2&-1/2\\
 \sqrt{2/3}&-1/\sqrt3&0
 \end{pmatrix},
\qquad
 R=
 \begin{pmatrix}
 1/\sqrt3&0&\sqrt{2/3}\\
 \sqrt{2/3}&0&-1/\sqrt3\\
 0&1&0
 \end{pmatrix}.
\]

Both \(U\) and \(R\) lie in \(SO(3)\).  Equivalently, direct exact
factorization of the characteristic polynomial gives

\[
 \operatorname{spec}(\tau)=
 \left\{\frac{21}{32},\frac7{32},\frac3{32},\frac1{32}\right\}.
\]

The isometric embedding adds five zero eigenvalues.  Both reduced states are
maximally mixed on their two-dimensional supports, so

\[
 S(A)=S(B)=1,\qquad
 S(AB)=h_2(7/8)+h_2(3/4),
\]

and hence

\[
 I(A:B)=2-h_2(7/8)-h_2(3/4),
\]

where \(h_2(p)=-p\log_2p-(1-p)\log_2(1-p)\).

## Two mutually unbiased qutrit measurements

On each qutrit, use the computational basis \(Z\) and the Fourier basis

\[
 |x_k\rangle=\frac1{\sqrt3}\sum_{r=0}^2\omega^{rk}|r\rangle,
 \qquad k=0,1,2.
\]

They are mutually unbiased because every squared overlap is \(1/3\).  Direct
exact multiplication gives the joint outcome tables

\[
 P_Z=
 \begin{pmatrix}
 5/48&5/48&1/24\\
 1/24&1/24&5/12\\
 5/48&5/48&1/24
 \end{pmatrix},
\qquad
 P_X=
 \begin{pmatrix}
 1/24&5/48&5/48\\
 1/24&5/48&5/48\\
 5/12&1/24&1/24
 \end{pmatrix}.
\]

For \(P_Z\), the row marginal is \((1/4,1/2,1/4)\) and the column
marginal is \((1/4,1/4,1/2)\); for \(P_X\), these are permuted.  In either
table, the likelihood ratio \(p_{ab}/(p_ap_b)\) equals \(5/3\) on total
probability \(5/6\) and \(1/3\) on total probability \(1/6\).  Therefore,
exactly,

\[
 I(Z^A:Z^B)=I(X^A:X^B)
 =\frac56\log_2\frac53+\frac16\log_2\frac13
 =1-h_2(5/6).
\]

## Exact violation certificate

The amount by which the conjectured upper bound is exceeded is

\[
 \begin{aligned}
 \Delta
 &=I(Z^A:Z^B)+I(X^A:X^B)-I(A:B)\\
 &=h_2(7/8)+h_2(3/4)-2h_2(5/6)\\
 &=0.0547977243620208201\ldots\ {\rm bits}.
 \end{aligned}
\]

Its sign requires no floating-point entropy calculation.  Clearing the
rational entropy weights gives

\[
 2^{24\Delta}=\frac{2^{72}5^{40}}{3^{66}7^{21}}.
\]

The exact numerator-minus-denominator is

\[
 2^{72}5^{40}-3^{66}7^{21}
 =25688843892453342407808699258034891180534398139297>0.
\]

Thus \(\Delta>0\) exactly.  One such state is enough to disprove the
universally quantified CQC conjecture as stated.

## Full-rank robustness check

Rank deficiency is allowed by the original conjecture.  Nevertheless, it can
be removed.  The state

\[
 \rho_{\rm full}=\frac9{10}\rho+\frac1{10}\frac{I_9}{9}
\]

is strictly positive and still violates the inequality:

\[
 \Delta_{\rm full}=0.002060775231415\ldots\ {\rm bits}>0.
\]

This second sign is also machine-certified using only integer arithmetic by
`verify_cqc_counterexample.py`.  In factorized form,

\[
 2^{2880\Delta_{\rm full}}=
 \frac{
 2^{10912}5^{3450}7^{1120}139^{2224}151^{2416}
 }{
 11^{275}31^{5952}113^{113}599^{599}1733^{1733}
 }>1.
\]

## Reproduction and independent audit

Run

```text
python -m pip install -r requirements.txt
python verify_cqc_counterexample.py
python independent_exact_audit.py
```

The first script checks the construction and both the rank-deficient and
full-rank exact sign certificates.  The second script is an independently
written reconstruction that imports no search or verifier code.  Its
line-by-line audit is recorded in `INDEPENDENT_AUDIT.md`.

