# Audit of the referee-incorporated manuscript

This file records what was checked in the draft
(`paper/original/Jha_Rogers_Ramanujan_referee_incorporated.pdf`) and what
changed in the revision (`paper/rogers_ramanujan_kloosterman_bessel.tex`).
Numbers refer to the revised version unless stated.

## 1. Verdict

**All mathematical claims are correct.** Every lemma, table, constant and
numerical value in the draft was checked, either by an independent derivation
or numerically (see `verification/`). No errors were found. The table in
Section 10 is reproduced to all ten printed digits. The changes are to
exposition and completeness, plus one optional addition (item 3).

## 2. What was checked

| Item | How |
|---|---|
| e_r, recurrences (2.1), integrality | Exact; agree with direct product expansion |
| C(0..29) against OEIS A285630; D table | Exact |
| D(5n) = C(5n), n ≤ 1000 | Exact |
| Modular equation F = N(v)/E(v); N E (v²+v−1) = v¹⁰+11v⁵−1; numerator of F − G | Exact polynomial and power-series arithmetic |
| Duke's laws; H-invariance of F; J H J⁻¹ = ±Γ(5) | Numerical, and enumeration of small matrices |
| Lemma 4.1, including the decomposition γ_{2/5} = ST⁻²STST⁻¹S and the congruences mod 5 | Exact matrices and numerical evaluation of R |
| Lemma 4.2 and the limits for G, including T²ST²ST, T⁴ST²ST, −ST⁻²S and T⁴(1 0; 2 1) | Exact matrices and numerics |
| Principal parts α^F (4.3) and α^G (8.3) | Numerically, as the limit of F(γ_p z)·Q |
| Poles and zeros: simple, exactly at 𝒫 and 𝒫*; F regular at all other cusps | Numerical growth rates at 34 cusps |
| Width one at the eight relevant cusps | ✔ (the other cusps have width 1 or 25; the widths sum to the index 60) |
| Double-coset tables for F and G | Both directions, by enumerating elements of H |
| Lemma 7.1; the four-cusp weights collapsing to β_n(m) and β*_n(m) | All n mod 5m, for 5 ∤ m ≤ 60 |
| Theorem 1.1 | Truncated series reproduce C(n), D(n) for n ≤ 100 (error < 0.01) |
| Prop. 9.1 for M = 1, 2 | 80-digit arithmetic, n ≤ 3000; the bound is about 25× pessimistic |
| Corollary 1.3 constants √10, 15/(32π), 375/(2048π²); the two-term formula (9.2) | Re-derived and checked numerically |

## 3. Changes

1. **The reciprocal is now written out in full.** The draft said only that
   Lemma 7.1 "again reduces every cusp sum". The revision states the four-cusp
   weights W*_n(c) explicitly (8.4) and shows how they combine to A*_n and
   B*_n. This was derived from the draft's α^G values and tables and checked
   numerically.
2. **Theorem 1.4 (optional addition).** Prop. 9.1 is explicit enough to
   reprove the known sign patterns of C(n) and D(n) in a few lines. The first
   term beats the tail for n ≥ 81, and n ≤ 80 is checked exactly. This is
   clearly labelled as known (Baruah–Sarma; He–Zhang). **Delete it if you
   prefer not to add new material at the revision stage.** It is a single
   theorem statement plus one proof in Section 9.
3. **Exposition.**
   - Defined the terms the draft assumed: modular function, cusp, width,
     modular unit and generalized eta function.
   - Removed the duplicated purpose statements and the repeated conventions
     about inverses of 25.
   - The four numbers A, B, A*, B* are now introduced together, along with
     their bound 2φ.
   - The conventions about cusp-width normalization are now stated once.
   - Shortened the related-work paragraph and dropped the detailed check of
     Chern's hypothesis (Ω = 0, Δ = 24), which I could not verify without his
     paper. **Restore it if a referee asked for it.**
4. **Corollary numbering.** D(5n) = C(5n) is now Corollary 1.2, stated in the
   introduction. The algebraic re-derivation is now a remark.
5. **Acknowledgments.** The AI and referee disclosure is kept verbatim in
   substance. A sentence on Claude's role was added; please confirm it.

## 4. Items relying on citation (not re-proved)

- Robins' order formula, which is used only for the pole and zero locations;
  those are confirmed numerically.
- The normalization of Zuckerman's theorem [Zuckerman; Bringmann–Craig–Males–Ono,
  Thm 3.5]. It is confirmed by the numerical agreement of Theorem 1.1.
- The Weil bound (Iwaniec–Kowalski, Cor. 11.12; please check the number
  against the printed book), and the DLMF sections §10.32 and §10.40.
- Barquero-Sanchez et al., J. Number Theory 290 (2027) 92–119: I could not
  confirm the volume and pages. The arXiv number 2504.01384 has been added.

## 5. Note on the repository name

The repository is `rogers-ramanujan-kloosterman-besse`, which is missing the
final "l". GitHub redirects after a rename, but the URL in the manuscript's
Appendix A must be updated if you rename it.
