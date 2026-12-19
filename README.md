# Boyd's Mahler measure identity at conductor 120

**Huimin Zheng** · Proof draft v1.0 · 19 December 2026

[Read the paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Verification scripts](checks/) · [RFC 3161 time and verification](timestamp/verification.txt)

## Result

For the elliptic curve $E$ given by $Y^2=X(X^2+28X+16)$ the draft proves

$$
m(6+x+x^{-1}+y+y^{-1})=\frac{15}{\pi^2}L(E,2)=\frac{1}{2}L'(E,0).
$$

This is the $k=6$ row of [David W. Boyd's Table 1, p. 53 (1998)](https://emis.de/ft/51918#page=17). The curve is [LMFDB 120.b5](https://www.lmfdb.org/EllipticCurve/Q/120/b/5) (Cremona 120a1) and the weight-two newform is [120.2.a.b](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/120/2/a/b/).

## How the proof works

A degree-eight map from $X_0(120)$ to $E$ relates a pair of modular units to the original coordinates. The correction by a constant symbol accounts for the boundary. A symmetry at 2 then reduces the Rankin integral to a calculation in which the eight intermediate cusps can be treated explicitly. The resulting Euler factors fix the coefficient 15.

Section 6 gives another calculation of the real period. For simple random walk $S_n$ starting at the origin on the square lattice, the same measure equals

$$
\log 2+\sum_{n\ge1}\frac{(2/3)^n}{n}\Pr(S_n\ne 0).
$$

The walk leads to a double cover and an explicit integral for the real regulator. Both arguments share the modular parametrization and the Rankin calculation.

## Reproduce the checks

The main certificate uses only the Python standard library. It checks the eta-quotient conditions, all 16 cusp orders, the modular equations, the first 81 newform coefficients, the symmetry and the intermediate cusp terms. The next two programs recompute finite parts of the proof by separate calculations.

```sh
python -B checks/boyd6_certificate.py
python -B checks/boyd6_audit_identity.py
python -B checks/boyd6_audit_target.py
```

For the supplementary checks of the random-walk and spectral calculations, use a virtual environment. The tested setup was Python 3.12 with the following packages.

```sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0
python -B checks/boyd6_walk_retry.py
python -B checks/boyd6_spectrum_retry.py
```

The programs also run with Python's `-O` option. Numerical agreement is a check on normalization. The mathematical arguments are in the paper. To rebuild the paper, run `pdflatex -no-shell-escape paper.tex` twice with a full TeX Live installation.

## Version and verification

The [SHA-256 manifest](MANIFEST.sha256) covers the paper, source, this page and the five programs. DigiCert issued a timestamp for the manifest digest. The detached Ed25519 signature uses a release-specific key. See [the verification record](timestamp/verification.txt) for the signed time, certificate chain and OpenSSL commands. The timestamp establishes existence of the digest by that time. It does not establish authorship, mathematical correctness or priority.

OpenAI's Codex was used extensively to develop the mathematical arguments, draft the paper and prepare and run the checks. This work has not undergone external peer review. No priority claim is made.

**Keywords**  Mahler measure, Boyd conjectures, conductor 120, elliptic curves, modular units, eta quotients, Milnor K-theory, regulators, Rankin–Selberg method, square-lattice random walk.
