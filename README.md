# Exact Kloosterman–Bessel expansions for a Rogers–Ramanujan modular unit and its reciprocal

**Author:** Sumit Kumar Jha (Independent Researcher, Greater Noida, India) — sumitkumarjha75@gmail.com

Let R(q) be the Rogers–Ramanujan continued fraction. This repository contains
a paper and its verification code. The paper gives exact convergent formulas
for the integer coefficients of

$$F=\frac{R(q)^5}{R(q^5)}=\sum C(n)q^n\quad(\text{OEIS A285630}),\qquad G=\frac1F=\sum D(n)q^n .$$

**Main result.** For n ≥ 1,

$$C(n)=\frac{2\pi}{5\sqrt n}\sum_{5\nmid m}\frac{\beta_n(m)}{m}\,S(-n\overline{25},1;m)\,I_1\Big(\frac{4\pi\sqrt n}{5m}\Big),$$

and D(n) has the same series with weights β*_n(m). Here S is the classical
Kloosterman sum, and the weights depend only on n and m mod 5. When 5 | n the
two sets of weights coincide, which explains D(5n) = C(5n) term by term.

The paper also gives:
- integer recurrences;
- an explicit tail bound;
- asymptotic formulas;
- a short proof of the known sign patterns of C(n) and D(n), as an
  application.

## Contents

| Path | What it is |
|---|---|
| `paper/rogers_ramanujan_kloosterman_bessel.tex`, `.pdf` | Revised manuscript |
| `paper/original/` | The referee-incorporated draft, kept for reference |
| `AUDIT.md` | What was checked and changed, and why |
| `verification/` | Verification scripts |

## Running the checks

```bash
pip install -r requirements.txt
cd verification
python3 run_all.py        # about 15 s
```

| Script | Checks |
|---|---|
| `check_coefficients.py` | Recurrences, OEIS values, D(5n) = C(5n), sign patterns, the modular equation and polynomial identities |
| `check_transformations.py` | Duke's laws, the group H, Lemmas 4.1–4.2, principal parts, pole and zero locations, all matrix identities |
| `check_kloosterman.py` | Double-coset tables, Lemma 7.1, and the four-cusp weights collapsing to β and β* |
| `check_rademacher.py` | Theorem 1.1 numerically (reproduces the Section 10 table), Prop. 9.1 in 80-digit arithmetic, asymptotics |
| `check_constants.py` | Constants in the proof of Theorem 1.4, and the exact range n ≤ 80 |

To build the PDF, run `cd paper && latexmk -pdf rogers_ramanujan_kloosterman_bessel.tex`.
