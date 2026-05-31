# Bad-Reduction-of-Genus-Two-Curves-with-CM
Supporting SageMath and Magma code for numerical verification in the paper by Jan Hendrik Bruinier, Tonghai Yang and Peng Yu

These programs implement numerical verification for the theoretical results presented in the paper *Bad reduction of genus two curves with complex multiplication* by Jan Hendrik Bruinier, Tonghai Yang, and Peng Yu. Several functions in this repository are inspired by the Magma code accompanying the paper [GHR] *Principally polarized squares of elliptic curves with field of moduli equal to Q* by Alexander Gelin, Everett W. Howe, and Christophe Ritzenthaler, particularly the routines implemented in `polarization_matrix_reduction.ipynb`.

A detailed description of each program is provided below.

## bad_reduction_intersection_number_principal.ipynb & bad_reduction_intersection_number_nonprincipal.ipynb

These notebooks compute the intersection number $I^2$ reported in the tables of our paper. The two files target different orders with distinct computational features:

- **Principal order version**: Handles only the principal order $\mathfrak{a}$. It supports fully automatic computations for all negative odd fundamental discriminants $d>-200$, iterating over each indecomposable polarization class individually.
- **Non-principal order version**: Extends the computation to non-principal orders. For a prescribed negative odd fundamental discriminant, it enumerates all admissible polarizations for calculation. A manual bound (currently set to 5) for $|c_1|, |c_2|$ is required to constrain the search range of the linear combination $c_1\omega_2 + c_2a$. The indecomposable polarization class also needs to be identified manually.

## polarization_matrix_reduction.ipynb

This notebook follows Algorithm 3.6 and Algorithm 3.9 from the [GHR] paper to generate a complete list of polarization matrices that represent distinct congruence classes.

## genus_two_curve_generator.m

This script is written for Magma, as SageMath lacks a general built-in function for high-precision computation of Rosenhain lambda invariants. Due to limited access to the full Magma software suite, this program is designed for the online Magma Calculator, which requires manual input of polarization matrix information for execution. A local full Magma installation allows streamlined all-in-one computation.

It outputs a complete set of computational results, including: the minimal polynomials of Rosenhain lambda invariants, the automorphism group $\mathrm{Aut}(C)$, the genus-two curve $C$, the definition field of the three Rosenhain lambda invariants, the Cardona–Quer invariants $g_1,g_2,g_3$, and the coefficients of the polynomial $f(x)$ in the curve model $y^2=f(x)$ (when applicable).

## Methodological Improvement over [GHR]

The original [GHR] code adopts Magma’s `BestApproximation` function to recover exact values of $g_1,g_2,g_3$. This approach only works for rational invariants and is extremely sensitive to numerical precision.

In contrast, our framework first applies the LLL algorithm to compute the minimal polynomials of the three Rosenhain lambda invariants (under the assumption that the degree is bounded by $6h_d$). All subsequent computations rely on these rigorously derived exact algebraic values. This strategy significantly reduces precision sensitivity and enables the construction of far more genus-two curves defined over general algebraic number fields beyond $\mathbb{Q}$.
