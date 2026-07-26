# Independent audit of the qutrit CQC counterexample

This audit reconstructs the candidate from its closed-form data. It does not
use the numerical optimizer that found the candidate. The executable exact
check is `independent_exact_audit.py`.

## Statement being tested

The complementary-quantum-correlation (CQC) conjecture states

\[
 I(Z^A:Z^B)+I(X^A:X^B)\leq I(A:B)
\]

when \(Z^A,X^A\) are mutually unbiased on \(A\), and \(Z^B,X^B\)
are mutually unbiased on \(B\). All logarithms are base 2.

Primary sources:

- Schneeloch, Broadbent, Howell (2014):
  <https://arxiv.org/abs/1404.6496>
- Iqbal (published 10 July 2026), which still describes the conjecture as
  open: <https://doi.org/10.1007/s11128-026-05258-2>

The original statement requires local mutual unbiasedness. It does not require
Bob's Fourier basis to be the complex conjugate of Alice's.

## Exact candidate

Let \(\omega=e^{2\pi i/3}\), and define the isometries

\[
 V_A=\begin{pmatrix}
 1/\sqrt2&0\\0&1\\\omega/\sqrt2&0
 \end{pmatrix},\qquad
 V_B=\begin{pmatrix}
 1/\sqrt2&0\\1/\sqrt2&0\\0&1
 \end{pmatrix}.
\]

In Pauli order \((\sigma_x,\sigma_y,\sigma_z)\), set

\[
 U=\begin{pmatrix}
 -1/(2\sqrt3)&-1/\sqrt6&\sqrt3/2\\
 -1/2&-1/\sqrt2&-1/2\\
 \sqrt{2/3}&-1/\sqrt3&0
 \end{pmatrix},
\]

\[
 R=\begin{pmatrix}
 1/\sqrt3&0&\sqrt{2/3}\\
 \sqrt{2/3}&0&-1/\sqrt3\\
 0&1&0
 \end{pmatrix}.
\]

Both matrices lie in \(SO(3)\). With the multiplication orientation exactly
as written,

\[
 T=U\,\operatorname{diag}(3/4,1/2,-3/8)\,R
 =\begin{pmatrix}
 -7/24&-3\sqrt3/16&-\sqrt2/24\\
 -7\sqrt3/24&3/16&-\sqrt6/24\\
 \sqrt2/12&0&2/3
 \end{pmatrix}.
\]

Define

\[
 \tau=\frac14\left(I_2\otimes I_2+
 \sum_{i,j=1}^3T_{ij}\sigma_i\otimes\sigma_j\right),\qquad
 \rho=(V_A\otimes V_B)\tau(V_A\otimes V_B)^\dagger.
\]

## State validity

Direct exact calculation gives

\[
 \operatorname{spec}(\tau)=
 \left\{\frac1{32},\frac3{32},\frac7{32},\frac{21}{32}\right\}.
\]

Thus \(\tau\) is positive semidefinite and has trace 1. Since
\((V_A\otimes V_B)^\dagger(V_A\otimes V_B)=I_4\), the qutrit state
\(\rho\) is positive semidefinite, has trace 1, and has spectrum

\[
 \operatorname{spec}(\rho)=
 \left\{0,0,0,0,0,\frac1{32},\frac3{32},\frac7{32},\frac{21}{32}\right\}.
\]

Both reduced states have spectrum \(\{0,1/2,1/2\}\). The four nonzero
eigenvalues of \(\rho\) factor as

\[
 \left(\frac78,\frac18\right)\otimes
 \left(\frac34,\frac14\right).
\]

Consequently,

\[
 I(A:B)=2-h_2(7/8)-h_2(3/4).
\]

## Exact measurement distributions

Use the computational basis \(Z\) and the Fourier basis

\[
 |x_k\rangle=\frac1{\sqrt3}\sum_{r=0}^2\omega^{rk}|r\rangle
\]

on both qutrits. Direct application of the Born rule gives

\[
 P_Z=\begin{pmatrix}
 5/48&5/48&1/24\\
 1/24&1/24&5/12\\
 5/48&5/48&1/24
 \end{pmatrix},
\]

\[
 P_X=\begin{pmatrix}
 1/24&5/48&5/48\\
 1/24&5/48&5/48\\
 5/12&1/24&1/24
 \end{pmatrix}.
\]

Each table sums to 1. Their row and column marginals are permutations of
\((1/4,1/4,1/2)\), and exact entropy simplification yields

\[
 I(Z^A:Z^B)=I(X^A:X^B)=1-h_2(5/6).
\]

The Fourier convention \(e^{-2\pi i rk/3}\) only permutes rows of the
second table; it leaves the mutual information unchanged.

## Strict violation and exact sign

The amount by which the candidate violates the conjectured inequality is

\[
 \Delta=h_2(7/8)+h_2(3/4)-2h_2(5/6)
 =0.0547977243620208201\ldots\ {\rm bits}.
\]

Its sign is exact. Expanding the binary entropies gives

\[
 2^{24\Delta}=
 \frac{2^{72}5^{40}}{3^{66}7^{21}}.
\]

Moreover,

\[
 2^{72}5^{40}-3^{66}7^{21}
 =25688843892453342407808699258034891180534398139297>0.
\]

Therefore \(\Delta>0\), so this state and these two local mutually unbiased
measurement pairs are an exact counterexample to the universal CQC
conjecture.

