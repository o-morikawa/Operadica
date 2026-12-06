# Discrepancies

This file records the places where a formula in a paper and the computation in
Operadica do not agree, or where a paper does not agree with itself. It is a
working record and is written in a neutral way: an entry says what is printed,
what was computed here, and how the difference is classified at present. An
entry is not a claim that the paper is wrong.

Each entry is put in one of the following classes.

| Class | Meaning |
|---|---|
| misprint | the paper does not agree with itself at this place, and the other places fix the reading |
| implicit condition | the statement holds only under a condition that is not stated at that place |
| convention | signs, orientations or the conventions of the cup products differ; the correspondence is written down |
| our misreading | the difference came from our reading of the paper; kept for the record |
| error | none of the above; used only after the authors of the paper have confirmed it |

The steps are: check the text of the paper, make the smallest example that
shows the difference, check it by hand, and ask the authors of the paper if
needed. The status of an entry says how far this has gone.

How the checks here are labelled (strength and independence) is described in
Section 4 of [DESIGN.ja.md](DESIGN.ja.md).

## 1. The sign of omega in Eq. (3.7) of arXiv:2410.11034

- Paper: Z.-A. Xu and J.-Y. Chen, "Lattice Chern-Simons-Maxwell Theory and its
  Chirality", arXiv:2410.11034, JHEP 08 (2025) 062.
- Versions checked: the journal version (the PDF of the publisher, published
  on 7 August 2025), the PDF of arXiv v3 (15 Aug 2025), printed pages 16-19,
  and the HTML of arXiv v2 (5 Mar 2025). The three have the same text at this
  place.
- Class: misprint.
- Status: found on 2026-12-01 and checked against the text of the paper; the
  journal version was checked on 2026-12-06. Not yet reported to the authors.

What is printed. Section 3 defines the momentum as `q_mu = (-omega, q_x, q_y)`.
The denominator of the propagator in Eq. (3.7) has the term

    m^2 c^4 (1 + cos(q_x + q_y + omega)) / 2

The sentence right after Eq. (3.7) refers to the factor
`(1 + cos(q_x + q_y - omega)) / 2` that multiplies the mass term. On the next
two pages the text also has `q_x + q_y - omega`: `det' M(q)` is proportional
to `1 + cos(q_x + q_y - omega)`, its zeros are at `q_x + q_y - omega = pi`, and
the mass term is written `m^2 c^4 (1 + cos(q_x + q_y - omega)) / 2`. The kernel
in Eq. (3.5) has the phase `exp(i (omega - q_x - q_y))`.

Reading. The definition of `q_mu`, Eq. (3.5) and the text around Eq. (3.7)
agree with each other: the three components of `q_mu` enter through their sum,
which is `q_x + q_y - omega`. Only the displayed Eq. (3.7) has `+ omega`. We
read Eq. (3.7) with `- omega`.

What is computed here. In Euclidean signature and with the same lattice
spacing in the three directions, the product of the two non-zero eigenvalues
of the kernel is `beta^2 lambda(q) G(q)` with

    G(q) = lambda(q) + m^2 (1 + cos(q_1 + q_2 + q_3)) / 2

where `lambda(q)` is the sum of `2 - 2 cos(q_mu)` over the three directions and
`m = k / (2 pi beta)` (`ChernSimonsMaxwellInversePropagator`, the test
`Villain-chern-simons-maxwell-bulk`, `reference/csbulk_reference.py`). The
cosine has the sum of the three components of the momentum, as in the reading
above. The formula in Lorentzian signature, and the case of different lattice
spacings in time and space, have not been reproduced here.

Effect. The two forms are exchanged by `omega -> -omega`, which is the same as
`(q_x, q_y) -> (-q_x, -q_y)`. The comparisons recorded so far use the
Euclidean form above and do not depend on Eq. (3.7) as printed.
