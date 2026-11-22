# Checks every displayed formula of Section 7.2 (Proposition 7.8) of paper/main.tex for classes 22, 23, 25 FROM THE TRUTH
# TABLE, in the notation of the paper: x_i = +1 w.p. q_i, nu_i = 2q_i-1, sigma_i^2 = 1-nu_i^2,
# phi_i = (x_i-nu_i)/sigma_i, P(S) = (E f phi_S)^2, U(S) = sum_{T>=S} P(T); rho_i = 1-q_i = Pr[x_i=-1].
# Gate code c: output -1 at input s iff bit s of c is set; x_j = -1 iff bit j of s is set.
# Exact arithmetic in the rational function field QQ(q1,q2,q3,a,b,...): equality there proves the identity.
import itertools
from sympy import QQ, field, Poly, symbols

K, q1, q2, q3, a, b, a1, a2, a3, X, Y, Z = field("q1,q2,q3,a,b,a1,a2,a3,X,Y,Z", QQ)
one = K.one
zero = 0 * one
SUB = list(itertools.chain.from_iterable(itertools.combinations(range(3), k) for k in range(1, 4)))


def P_of(code, q):
    nu = [2 * x - 1 for x in q]
    s2 = [1 - v * v for v in nu]
    P = {}
    for T in SUB:
        acc = zero
        for s in range(8):
            x = [-1 if s >> j & 1 else 1 for j in range(3)]
            pr = one
            for j in range(3):
                pr = pr * (q[j] if x[j] == 1 else 1 - q[j])
            f = -1 if code >> s & 1 else 1
            m = one
            for j in T:
                m = m * (x[j] - nu[j])
            acc = acc + pr * f * m
        den = one
        for j in T:
            den = den * s2[j]
        P[T] = acc * acc / den
    U = {S: sum((P[T] for T in SUB if set(S) <= set(T)), zero) for S in SUB}
    return P, U, nu, s2


res = []


def chk(name, ok):
    res.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name, flush=True)


Q = [q1, q2, q3]

for code in (22, 23, 25):
    P, U, nu, s2 = P_of(code, Q)
    W2 = sum((P[S] for S in SUB if len(S) == 2), zero)
    W3 = P[(0, 1, 2)]
    D = W2 + 2 * W3
    chk("code %d: sum_{1<=|S|<=2}(U-P) = 2 Delta + 2 W3" % code,
        sum((U[S] - P[S] for S in SUB if len(S) <= 2), zero) == 2 * D + 2 * W3)
    for S in SUB:
        if len(S) == 2:
            chk("code %d: U-P = W3 on %s" % (code, S), U[S] - P[S] == W3)


def ones(s):
    return sum(s >> j & 1 for j in range(3))


def enc(x):
    return sum((1 if x[j] == -1 else 0) << j for j in range(3))


chk("code 22 is -1 exactly when one input is -1", all(((22 >> s) & 1) == (ones(s) == 1) for s in range(8)))
chk("code 25 is -1 exactly at (1,1,1), (-1,-1,1), (1,1,-1)",
    {s for s in range(8) if 25 >> s & 1} == {enc((1, 1, 1)), enc((-1, -1, 1)), enc((1, 1, -1))})

# majority (23)
P, U, nu, s2 = P_of(23, Q)
W3 = P[(0, 1, 2)]
D = sum((P[S] for S in SUB if len(S) == 2), zero) + 2 * W3
sA = (1 - nu[1] * nu[2]) / 2
chk("Maj: code 23 is -Maj3 (-1 iff at most one input is -1; same P(S) as Maj3)", all(((23 >> s) & 1) == (ones(s) <= 1) for s in range(8)))
chk("Maj: W3 = s1 s2 s3/4", W3 == s2[0] * s2[1] * s2[2] / 4)
chk("Maj: 4 Delta formula", 4 * D == s2[0] * s2[1] + s2[0] * s2[2] + s2[1] * s2[2] - s2[0] * s2[1] * s2[2])
chk("Maj: U({1,2}) = s1 s2/4", U[(0, 1)] == s2[0] * s2[1] / 4)
chk("Maj: P({1,2}) = s1 s2 nu3^2/4", P[(0, 1)] == s2[0] * s2[1] * nu[2] ** 2 / 4)
chk("Maj: U({1}) = s1 * s", U[(0,)] == s2[0] * sA)
chk("Maj: P({1}) = s1 * s^2", P[(0,)] == s2[0] * sA ** 2)
chk("Maj: 4s(1-s) = s2+s3-s2s3", 4 * sA * (1 - sA) == s2[1] + s2[2] - s2[1] * s2[2])
chk("Maj: 8s(1-s)^2 = (1-n2n3)(1+n2n3)^2", 8 * sA * (1 - sA) ** 2 == (1 - nu[1] * nu[2]) * (1 + nu[1] * nu[2]) ** 2)
chk("Maj: (1+-xy)^2-(1-x^2)(1-y^2) = (x+-y)^2",
    (1 + X * Y) ** 2 - (1 - X ** 2) * (1 - Y ** 2) == (X + Y) ** 2 and (1 - X * Y) ** 2 - (1 - X ** 2) * (1 - Y ** 2) == (X - Y) ** 2)
chk("Maj: pair (1,2) rewrite", (1 - a1 * a2) * (1 + a1 * a2) ** 2 / ((1 - a1 ** 2) * (1 - a2 ** 2))
    == (1 + a1 ** 2 / (1 - a1 ** 2) + a2 ** 2 / (1 - a2 ** 2)) * (1 + a1 * a2))


def exf(t3):
    return (1 + a1 ** 2 + a2 ** 2) * (1 + a1 * a2) + (1 + a1 * t3) + (1 + a2 * t3) - 4 * (a1 + a2 + t3 - 1)


chk("Maj: excess expansion", exf(a3) == (a1 ** 2 + a2 ** 2) * (1 + a1 * a2) + a1 * a2 + (a1 + a2 - 4) * a3 + 7 - 4 * a1 - 4 * a2)
chk("Maj: value at a3=1 as SOS", exf(one) == (1 - a1) ** 2 + (1 - a2) ** 2 + (1 - a1) * (1 - a2) + a1 * a2 * (a1 ** 2 + a2 ** 2))
# it suffices: (sum of the six B-bounds) - 2 Delta = (s1 s2 s3/4) (sum |nu| - 1 - cyc/4), with |nu_k| as free a_k
bsum = s2[0] * s2[1] * s2[2] / 4 * (a1 + a2 + a3)
for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
    sk = (1 - nu[j] * nu[k]) / 2
    bsum = bsum + s2[i] * (sk * (1 - sk) - sk * (1 - sk) ** 2 / 2)
cyc = sum(((1 - nu[j] * nu[k]) * (1 + nu[j] * nu[k]) ** 2 / (s2[j] * s2[k]) for j, k in ((1, 2), (0, 2), (0, 1))), zero)
chk("Maj: B-bounds - 2Delta = (s1s2s3/4)(sum a - 1 - cyc/4)", bsum - 2 * D == s2[0] * s2[1] * s2[2] / 4 * (a1 + a2 + a3 - 1 - cyc / 4))

# class 22
P, U, nu, s2 = P_of(22, Q)
W3 = P[(0, 1, 2)]
r = [1 - x for x in Q]


def Psi(t):
    return 9 * t * (1 - t) / (4 - 3 * t)


def Phi(u, v):
    return ((1 - u * v) - (1 - 2 * u - 2 * v + 3 * u * v) ** 2) ** 2 / (9 * u * (1 - u) * v * (1 - v) * (1 - u * v))


chk("22: W3 = 36 prod rho(1-rho)", W3 == 36 * r[0] * (1 - r[0]) * r[1] * (1 - r[1]) * r[2] * (1 - r[2]))
for (i, j), k in (((0, 1), 2), ((0, 2), 1), ((1, 2), 0)):
    chk("22: W3/U({%d,%d}) = Psi(rho_%d)" % (i + 1, j + 1, k + 1), W3 / U[(i, j)] == Psi(r[k]))
chk("22: (U-P)^2/(U W3) on {1} = Phi(rho2,rho3)", (U[(0,)] - P[(0,)]) ** 2 / (U[(0,)] * W3) == Phi(r[1], r[2]))
lhsfull = sum(((U[S] - P[S]) ** 2 / U[S] for S in SUB if len(S) <= 2), zero) / W3 - 4
chk("22: reduction = sum_cyc [Phi + Psi/2 + Psi/2 - 4/3]",
    lhsfull == sum((Phi(r[j], r[k]) + Psi(r[j]) / 2 + Psi(r[k]) / 2 - QQ(4, 3) for j, k in ((1, 2), (0, 2), (0, 1))), zero))
R22 = (512*a**5*b**3 + 96*a**5*b**2 + 640*a**4*b**4 + 100*a**4*b**3 + 100*a**4*b**2 + 512*a**3*b**5 + 100*a**3*b**4 + 634*a**3*b**3
       + 355*a**3*b**2 + 25*a**3*b + 96*a**2*b**5 + 100*a**2*b**4 + 355*a**2*b**3 + 28*a**2*b**2 + 4*a**2*b + 2*a**2 + 25*a*b**3
       + 4*a*b**2 + 4*a*b + 2*b**2)
ra, rbb = 1 / (1 + a), 1 / (1 + b)
lhs22 = Phi(ra, rbb) + Psi(ra) / 2 + Psi(rbb) / 2 - QQ(4, 3)
den22 = 18 * a * b * (a + 1) * (4 * a + 1) * (b + 1) * (4 * b + 1) * (a * b + a + b)
chk("22: rational identity with R22", lhs22 == (8 * (a ** 3 + b ** 3) * (2 * a * b - 1) ** 2 + R22) / den22)
chk("NEG 22: R22 with 634 -> 633 breaks it", lhs22 != (8 * (a ** 3 + b ** 3) * (2 * a * b - 1) ** 2 + R22 - a ** 3 * b ** 3) / den22)
sa, sb = symbols('a b')


def coeffs(e):
    return Poly(e.as_expr(), sa, sb).coeffs()


c22 = coeffs(R22)
chk("22: R22 has 20 positive coefficients", len(c22) == 20 and all(c > 0 for c in c22))

# class 25
P, U, nu, s2 = P_of(25, Q)
W3 = P[(0, 1, 2)]
r = [1 - x for x in Q]
rb = [1 - t for t in r]
chk("25: W3 = 4 prod rho rhobar", W3 == 4 * r[0] * rb[0] * r[1] * rb[1] * r[2] * rb[2])
t = {S: W3 / U[S] for S in SUB if len(S) == 2}
chk("25: t_{13} = rhobar2", t[(0, 2)] == rb[1])
chk("25: t_{23} = rhobar1", t[(1, 2)] == rb[0])
chk("25: t_{12} = rho3 rhobar3/(4-3 rho3)", t[(0, 1)] == r[2] * rb[2] / (4 - 3 * r[2]))
chk("25: t_{3} = 1 - rho1 rho2", 1 - P[(2,)] / U[(2,)] == 1 - r[0] * r[1])
chk("25: (U-P)^2/(U W3) on {3} = t3^2/(rhobar1 rhobar2)",
    (U[(2,)] - P[(2,)]) ** 2 / (U[(2,)] * W3) == (1 - r[0] * r[1]) ** 2 / (rb[0] * rb[1]))


def Vf(u, v):
    return ((1 - u * v) - (1 - 2 * u + u * v) ** 2) ** 2 / ((1 - u * v) * u * (1 - u) * v * (1 - v))


chk("25: term {1}/W3 = V(rho2,rho3)", (U[(0,)] - P[(0,)]) ** 2 / (U[(0,)] * W3) == Vf(r[1], r[2]))
chk("25: term {2}/W3 = V(rho1,rho3)", (U[(1,)] - P[(1,)]) ** 2 / (U[(1,)] * W3) == Vf(r[0], r[2]))


def T3f(r1, r2):
    return (1 - r1 * r2) ** 2 * (1 + (1 - r1 * r2) / 3) / ((1 - r1) * (1 - r2))


sosA = (3 * a * b * (a - b) ** 2 + (a + b) * (3 * (a - b) ** 2 + a ** 2 + b ** 2) + QQ(5, 2) * (a - b) ** 2
        + QQ(3, 2) * (a ** 2 + b ** 2)) / (3 * (1 + a) ** 2 * (1 + b) ** 2)
# rhobar1 = 1/(1+a) means rho1 = a/(1+a)
chk("25: Step A identity", T3f(a / (1 + a), b / (1 + b)) - (4 - QQ(4, 3) / (1 + a) - QQ(4, 3) / (1 + b)) == sosA)
chk("25: 2 - 4/3 z + z(1+z/3) = 2 - (1-z)z/3", 2 - QQ(4, 3) * Z + Z * (1 + Z / 3) == 2 - (1 - Z) * Z / 3)
R25 = (3*a**4*b**3 + 3*a**4*b**2 + 384*a**3*b**5 + 1048*a**3*b**4 + 1023*a**3*b**3 + 432*a**3*b**2 + 82*a**3*b + 6*a**3
       + 384*a**2*b**5 + 1240*a**2*b**4 + 1319*a**2*b**3 + 547*a**2*b**2 + 96*a**2*b + 6*a**2 + 192*a*b**4 + 315*a*b**3
       + 114*a*b**2 + 12*a*b + 24*b**3 + 6*b**2)


def t12f(r3):
    return r3 * (1 - r3) / (4 - 3 * r3)


lhsB = Vf(ra, rbb) + t12f(rbb) / 2 - ra * (1 - ra) / 3
denB = 6 * a * b * (a + 1) ** 2 * (b + 1) * (4 * b + 1) * (a * b + a + b)
chk("25: Step B identity with R25", lhsB == R25 / denB)
chk("NEG 25: 1319 -> 1318 breaks Step B", lhsB != (R25 - a ** 2 * b ** 3) / denB)
c25 = coeffs(R25)
chk("25: R25 has 20 positive coefficients", len(c25) == 20 and all(c > 0 for c in c25))
w = {S: (1 + (1 - P[S] / U[S]) / 3 if S in ((2,), (0, 2), (1, 2)) else one) for S in SUB if len(S) <= 2}
full = sum(((U[S] - P[S]) ** 2 / U[S] * w[S] for S in SUB if len(S) <= 2), zero) / W3
decomp = (T3f(r[0], r[1]) - (4 - QQ(4, 3) * rb[0] - QQ(4, 3) * rb[1])) \
    + (Vf(r[1], r[2]) + t[(0, 1)] / 2 - r[1] * rb[1] / 3) + (Vf(r[0], r[2]) + t[(0, 1)] / 2 - r[0] * rb[0] / 3) + 4
chk("25: full divided sum = Step A part + two Step B parts + 4", full == decomp)

print("ALL PASS" if all(ok for _, ok in res) else "SOME FAIL", len(res), "checks")
