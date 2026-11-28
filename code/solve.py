"""Kernel-method solution of the functional equations (see PROOF.md, Sec. 4)
and comparison with the conjectured generating function of OEIS A224292."""
import sympy as sp

x, s = sp.symbols('x s')
R = sp.sqrt(1 - 6*x + x**2)

# --- Schroeder part:  B(s) K(s) = 2x^2 s^3 (1-s) + x s^3 B1,  K = 1 - s - x s + 2 x s^2
K = 1 - s - x*s + 2*x*s**2
s0 = (1 + x - R) / (4*x)                      # the power-series root of K
assert sp.simplify(K.subs(s, s0)) == 0
B1 = -2*x*(1 - s0)                             # B(1)
Bs = (2*x**2*s**3*(1 - s) + x*s**3*B1) / K     # B(s)

# --- P(s) = A_1(s,1):  P(s)(1 - s + x s) = x^2 s^3 (1-s) + x s (1-s) B(s) + x s^3 P1
s1 = 1 / (1 - x)                               # root of 1 - s + x s
P1 = sp.simplify(-(x**2*s1**3*(1 - s1) + x*s1*(1 - s1)*Bs.subs(s, s1)) / (x*s1**3))
c = -x - B1 + P1/x                             # c = P'(1) - 2 P(1)

# --- layer 1:  H(s) K(s) = (1-s) S(s) + x s^3 H1,  S(s) = x^2 s^3 c / (1 - 2 x s)
H1 = -x*(1 - s0)*c / (1 - 2*x*s0)

conj = (1 - 10*x + 29*x**2 - 24*x**3 + 4*x**4 - (1 - 7*x + 12*x**2 - 4*x**3)*R) / (8*x**2)

diff = sp.radsimp(sp.simplify(H1 - conj))
print("H(1) - conjectured g.f. simplifies to:", sp.simplify(sp.expand(diff)))
print("H(1) =", sp.simplify(H1))
print("series:", sp.series(H1, x, 0, 12))
print("conj  :", sp.series(conj, x, 0, 12))
print("B(1)  :", sp.series(B1, x, 0, 8))

# ---------------------------------------------------------------------------
# Consequences: the two conjectured recurrences and the asymptotic formula.
# For a recurrence sum_i p_i(n) a(n-i) = 0 (n >= n0), the series
#   L(G) = sum_i x^i p_i(theta + i) G,   theta = x d/dx,
# has [x^n] L(G) = sum_i p_i(n) a(n-i); so it suffices that L(G) is a
# polynomial with no monomials x^n for n >= n0  (a(n)=0 for n<=0 by convention,
# matching the OEIS offset 1 and a(1)=a(2)=a(3)=0).
n = sp.symbols('n')
G = sp.simplify(H1)
def apply_rec(polys):
    tot = 0
    for i, p in enumerate(polys):
        # x^i p(theta+i) G : expand p(theta+i) as polynomial in theta
        q = sp.Poly(sp.expand(p.subs(n, n + i)), n)
        term, Gk = 0, G
        for deg in range(q.degree() + 1):
            term += q.coeff_monomial(n**deg) * Gk
            Gk = sp.simplify(x*sp.diff(Gk, x))
        tot += x**i * term
    return sp.simplify(sp.radsimp(sp.simplify(tot)))

# Pereira: 3(n+2)(n-4)a(n) - (17n^2-58n+75)a(n-1) - 3(n^2-8n+18)a(n-2) + (n-3)(n-5)a(n-3) = 0
r1 = apply_rec([3*(n+2)*(n-4), -(17*n**2-58*n+75), -3*(n**2-8*n+18), (n-3)*(n-5)])
print("Pereira recurrence, L(G) =", sp.expand(r1))
# Kotesovec: (n-4)(n+2)(14n-37)a(n) - 6(14n^3-86n^2+185n-140)a(n-1) + (n-4)(n-2)(14n-23)a(n-2) = 0
r2 = apply_rec([(n-4)*(n+2)*(14*n-37), -6*(14*n**3-86*n**2+185*n-140), (n-4)*(n-2)*(14*n-23)])
print("Kotesovec recurrence, L(G) =", sp.expand(r2))

# Asymptotics: rho = 3 - 2 sqrt 2;  1-6x+x^2 = (1 - x/rho)(1 - rho x).
rho = 3 - 2*sp.sqrt(2)
Qx = 1 - 7*x + 12*x**2 - 4*x**3
# G = (poly - Qx * sqrt(1-rho^2... )) ;  sqrt(1-6x+x^2) = sqrt(1-rho x) sqrt(1 - x/rho)
# [x^n] sqrt(1 - x/rho) ~ -rho^(-n) n^(-3/2) / (2 sqrt(pi))   (Flajolet-Odlyzko transfer)
const = (Qx*sp.sqrt(1 - rho*x)/(8*x**2)).subs(x, rho) / (2*sp.sqrt(sp.pi))
kot = (3 - sp.sqrt(2)) / ((1 + sp.sqrt(2)) * sp.sqrt(sp.pi) * 2**sp.Rational(5, 4))
print("asymptotic constant (ours) =", sp.N(const, 30))
print("Kotesovec's constant       =", sp.N(kot, 30))
print("equal:", sp.simplify(sp.radsimp(const**4 - kot**4)) == 0 and sp.N(const) > 0 and sp.N(kot) > 0)
print("check rho^-1 = (1+sqrt2)^2:", sp.simplify(1/rho - (1 + sp.sqrt(2))**2) == 0)
