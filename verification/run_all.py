"""Run every verification script with its default parameters.

Usage: python3 run_all.py
"""

import time

import check_coefficients
import check_constants
import check_kloosterman
import check_rademacher
import check_transformations

STEPS = [
    ("Exact coefficients, D(5n) = C(5n), sign patterns, modular equation (Sections 2, 8)",
     lambda: check_coefficients.main(5000)),
    ("Modular transformations, cusps and principal parts (Sections 3, 4, 8)",
     check_transformations.main),
    ("Double cosets and Kloosterman reductions (Sections 6-8)",
     lambda: check_kloosterman.main(60)),
    ("Exact formulas, tail bound and asymptotics (Thm 1.1, Prop 9.1, Cor 1.3)",
     lambda: (check_rademacher.part_a(100, 2000), check_rademacher.part_b(3000))),
    ("Constants of the sign theorem (Thm 1.4)", check_constants.main),
]

if __name__ == "__main__":
    t0 = time.time()
    for title, fn in STEPS:
        print(f"\n=== {title}")
        fn()
    print(f"\nAll checks passed in {time.time() - t0:.1f} s.")
