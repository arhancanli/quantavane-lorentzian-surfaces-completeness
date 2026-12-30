# Completeness of closed Lorentzian surfaces and their wave operators

**Arhan Canli** (Quantavane). Preprint, version 1.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## Two questions
**Geodesics.** On a closed Lorentzian manifold a geodesic may run off in finite time. **Alfonso Romero** and **Miguel Sánchez** (J. Math. Phys. 34 (1993) 3768–3774) raised the question whether it is enough to look at the lightlike geodesics. It is the open question (Q1) in the survey of **Anna Maria Candela** and Miguel Sánchez ([arXiv:math/0610144](https://arxiv.org/abs/math/0610144), Remark 3.45): “A lightlike complete compact indefinite manifold is complete.” In two reviews and in a later paper the statement is also called a conjecture.

**Operators.** A formally self-adjoint differential operator of degree 2 on a closed manifold, for example the wave operator, has a classical side, the flow of its symbol, and a quantum side: it may be essentially self-adjoint or not. **Yves Colin de Verdière** and **Corentin Le Bihan** ([arXiv:2004.06937](https://arxiv.org/abs/2004.06937), Ann. Fac. Sci. Toulouse 31 (2022) 1287–1302, [doi:10.5802/afst.1719](https://doi.org/10.5802/afst.1719)) stated, as a possible answer, the conjecture that completeness of the flow and essential self-adjointness are equivalent.

## The results
Let X be a closed surface with a smooth Lorentzian metric. On a finite cover the lightlike lines form two foliations. Consider the condition

> **(L)** Each of the two lightlike foliations has either no closed leaf or only closed leaves.

- **Theorem 1.** The following are equivalent: all geodesics are complete; all lightlike geodesics are complete; all timelike geodesics are complete; all spacelike geodesics are complete; condition (L).
- **Theorem 2.** Let P be a formally self-adjoint operator of degree 2 on X whose principal symbol is Lorentzian, with arbitrary lower order terms. The following are equivalent: the Hamiltonian flow of its symbol is complete; P is essentially self-adjoint; condition (L). Otherwise both deficiency indices are infinite.
- **Theorem 3.** On the circle the conjecture of Colin de Verdière and Le Bihan holds for all operators of degree 2, also if the leading coefficient a has zeros of infinite order. With P = D a D − i b D − (i/2) b′ + c the condition is: a′ = 0 on Z = {a = 0}, and b = 0 on the boundary of Z.
- **Theorem 4.** For degenerate principal symbols on surfaces, essentially self-adjoint does not imply complete. There is an example on the 2-torus, and a real one on the sphere whose symbol degenerates at two points only: P = ∂_z z ∂_z + its complex conjugate.

The main tool is Denjoy's inequality for circle diffeomorphisms.

**Together with the companion paper** [Classical and quantum completeness on closed manifolds: neither implies the other](https://github.com/arhancanli/quantavane-classical-quantum-completeness): for wave operators the conjecture of Colin de Verdière and Le Bihan is true in dimensions one and two and false, in both directions, in every dimension from three on.

**Dimension three and higher for geodesics:** there are closed Lorentzian manifolds of every dimension n ≥ 3 that are lightlike complete and not complete, see [Lightlike completeness does not imply completeness of closed Lorentzian manifolds](https://github.com/arhancanli/quantavane-lightlike-completeness). So the answer to (Q1), for Lorentzian metrics, is yes exactly for n = 2.

## What was known
- Lightlike completeness is equivalent to condition (L): Y. Carrière, L. Rozoy (1994) and P. Mounoud (2004). They proved this in the language of linearisable foliations. Carrière and Rozoy also proved completeness when one foliation is by circles and the other one is the suspension of a circle diffeomorphism that is C¹-conjugate to a rotation; according to the review this makes the statement that lightlike completeness implies completeness “generically true” for tori.
- The equivalence in Theorem 2 for generic and for conformally flat metrics on 2-tori, and Theorem 3 when all zeros of a have finite order: Y. Colin de Verdière, C. Le Bihan (2022). For operators of real principal type on the circle: K. Taira ([arXiv:2004.07547](https://arxiv.org/abs/2004.07547)).
- For surfaces with a complete Killing field and bounded curvature, lightlike completeness implies completeness: L. Mehidi ([arXiv:2001.03149](https://arxiv.org/abs/2001.03149)).

The original texts of Romero and Sánchez, Carrière and Rozoy, and Mounoud were not available to us; we follow the reviews in zbMATH. The search for earlier work was limited; Section 1.3 of the paper says what was looked at. We make no claim of priority.

## What is not shown
- Whether complete implies essentially self-adjoint for degenerate symbols on surfaces.
- Theorem 1 is about surfaces only; in dimension three and higher the corresponding statement is false.
- A description of the self-adjoint extensions when condition (L) fails.

Closed Lorentzian surfaces contain closed timelike curves. They are not models of physical spacetimes.

## Program
The proofs are by hand and do not use a computer. `programs/identities.py` checks the algebraic identities of the paper with exact symbolic computation (Python 3.9 or newer, sympy; a few seconds) and contains controls, wrong versions that it has to reject. The estimates are not checked by a program.

    cd programs
    pip install sympy==1.14.0
    ./run_and_check.sh python3 identities.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Changes
- 1.1 (30 December 2026): the question on lightlike geodesics is quoted in the words of the survey of Candela and Sánchez; version 1.0 said that Romero and Sánchez had conjectured the statement. The paper on dimension three and higher is cited. No theorem and no proof has changed.
- 1.0 (26 December 2026).

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
