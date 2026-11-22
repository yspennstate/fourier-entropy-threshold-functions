"""Check the majority 'any pair' step of Section 7.2 of paper/main.tex, both signs of nu_i nu_j.

Claim: for a_i, a_j in [0,1), with c = nu_i nu_j = +-a_i a_j,
  (1-c)(1+c)^2 / ((1-a_i^2)(1-a_j^2)) >= 1 + a_i a_j.
Route in the tex: (1-c)(1+c)^2 >= (1+p)(1-p)^2 with p = a_i a_j, and
(1-p)^2 - (1-a_i^2)(1-a_j^2) = (a_i-a_j)^2.
"""
import random
import sympy as sp

ai, aj = sp.symbols("a_i a_j", nonnegative=True)
p = ai * aj
f = lambda c: (1 - c) * (1 + c) ** 2
ok = True
# step 1: f(p) - f(-p) = 2p(1-p^2) >= 0 on [0,1]
d = sp.expand(f(p) - f(-p) - 2 * p * (1 - p ** 2))
print("f(p)-f(-p) identity:", d == 0); ok &= d == 0
# step 2: (1-p)^2 - sigma^2 sigma^2 = (a_i-a_j)^2
d2 = sp.expand((1 - p) ** 2 - (1 - ai ** 2) * (1 - aj ** 2) - (ai - aj) ** 2)
print("square identity:", d2 == 0); ok &= d2 == 0
# step 3: the (1,2) refinement identity
lhs = (1 - p) * (1 + p) ** 2 / ((1 - ai ** 2) * (1 - aj ** 2))
rhs = (1 + ai ** 2 / (1 - ai ** 2) + aj ** 2 / (1 - aj ** 2)) * (1 + p)
d3 = sp.simplify(lhs - rhs)
print("pair (1,2) identity:", d3 == 0); ok &= d3 == 0
# numeric, both signs, and a negative control (claim with 1 + 2 a_i a_j must fail somewhere)
random.seed(1)
worst, neg = 1e9, False
for _ in range(200000):
    x, y = random.random() * 0.999, random.random() * 0.999
    for s in (1, -1):
        c = s * x * y
        v = f(c) / ((1 - x * x) * (1 - y * y))
        worst = min(worst, v - (1 + x * y))
        if v < 1 + 2 * x * y:
            neg = True
print("min margin both signs:", worst, ">= 0:", worst >= -1e-12); ok &= worst >= -1e-12
print("NEG control (1+2a_ia_j) fails somewhere:", neg); ok &= neg
print("ALL PASS" if ok else "FAIL")
