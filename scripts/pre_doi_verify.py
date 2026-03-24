"""
Pre-DOI verification: Does the degree-8 minimal polynomial of delta(30) 
factor correctly as the composition of:
  (a) the degree-4 CharPoly of D_odd(30): x^4 + 28x^3 + 144x^2 + 224x + 96
  (b) the substitution delta = L + 1/sqrt(2), i.e. L = delta - 1/sqrt(2)

If P(L) = L^4 + 28L^3 + 144L^2 + 224L + 96 = 0,
then substituting L = delta - 1/sqrt(2) gives a polynomial in delta and sqrt(2).
Taking the norm over Q(sqrt(2))/Q gives the degree-8 minimal poly over Q.

Also verify: the degree-8 PSLQ result [223, -327824, ...] matches this computation.
"""
from sympy import *

x, d, s = symbols('x d s')

# CharPoly of D_odd(30)
P = x**4 + 28*x**3 + 144*x**2 + 224*x + 96

print("=== CharPoly of D_odd(30) ===")
print(f"P(x) = {P}")
print(f"Factored over Q: {factor(P, domain=QQ)}")
print(f"Irreducible over Q: {Poly(P, x, domain=QQ).is_irreducible}")

# Substitute L = d - 1/sqrt(2) = d - s where s^2 = 1/2
# i.e. L = d - s, s^2 = 1/2
Q_expr = P.subs(x, d - s)
Q_expanded = expand(Q_expr)
print(f"\n=== P(d - s) expanded ===")
print(f"{Q_expanded}")

# Collect in terms of s
Q_collected = Poly(Q_expanded, s)
print(f"\nAs polynomial in s: {Q_collected}")

# Now substitute s^2 = 1/2 to reduce to linear in s:
# Write Q = A(d) + B(d)*s  where we've used s^2=1/2, s^3=s/2, s^4=1/4
# Reduce all powers of s using s^2 = 1/2
def reduce_sqrt2(expr, s_sym):
    """Reduce polynomial in s using s^2 = 1/2, return (A, B) where expr = A + B*s."""
    poly = Poly(expr, s_sym)
    A = Rational(0)
    B = Rational(0)
    for monom, coeff in poly.as_dict().items():
        power = monom[0]
        # s^(2k) = (1/2)^k, s^(2k+1) = (1/2)^k * s
        k = power // 2
        r = power % 2
        factor = Rational(1, 2)**k
        if r == 0:
            A += coeff * factor
        else:
            B += coeff * factor
    return A, B

A, B = reduce_sqrt2(Q_expanded, s)
print(f"\n=== After reducing s^2 = 1/2 ===")
print(f"P(d - s) = A(d) + B(d)*s where s = 1/sqrt(2)")
print(f"A(d) = {expand(A)}")
print(f"B(d) = {expand(B)}")

# The minimal poly of delta over Q is: A(d)^2 - (1/2)*B(d)^2 = 0
# (norm over Q(sqrt(2))/Q: (A + Bs)(A - Bs) = A^2 - s^2*B^2 = A^2 - B^2/2)
MinPoly = expand(A**2 - Rational(1, 2) * B**2)
print(f"\n=== Minimal polynomial of delta(30) over Q ===")
print(f"MinPoly(d) = A^2 - (1/2)B^2")

# Get as Poly and extract coefficients
MP = Poly(MinPoly, d)
print(f"\nDegree: {MP.degree()}")
coeffs_sympy = MP.all_coeffs()  # highest degree first
print(f"Coefficients (highest to lowest): {coeffs_sympy}")

# Reverse for comparison with PSLQ (lowest to highest)
coeffs_low_to_high = list(reversed(coeffs_sympy))
print(f"Coefficients (lowest to highest): {coeffs_low_to_high}")

# The PSLQ found: [223, -327824, -930872, -997024, -514456, -134848, -17120, -896, -16]
pslq_coeffs = [223, -327824, -930872, -997024, -514456, -134848, -17120, -896, -16]
print(f"\nPSLQ coefficients: {pslq_coeffs}")

# Check if they're proportional
if coeffs_low_to_high[0] != 0 and pslq_coeffs[0] != 0:
    ratio = Rational(pslq_coeffs[0], coeffs_low_to_high[0])
    print(f"\nRatio PSLQ/Sympy at degree 0: {ratio}")
    match = all(
        Rational(pslq_coeffs[i], coeffs_low_to_high[i]) == ratio 
        for i in range(len(pslq_coeffs)) if coeffs_low_to_high[i] != 0
    )
    print(f"All ratios match: {match}")
    if match:
        print(f"==> PSLQ result is {ratio} × SymPy result")
        print(f"==> INTERNAL CONSISTENCY CONFIRMED")

# Also verify numerically
import mpmath
mpmath.mp.dps = 200

# Recompute delta(30) at 200 digits
from math import gcd as math_gcd
res30 = sorted(r for r in range(1, 30) if math_gcd(r, 30) == 1)
first = sorted(r for r in res30 if r < 15)
second = [30 - r for r in first]

from mpmath import matrix as mp_matrix
half = len(first)
D_odd = mp_matrix(half, half)
for i in range(half):
    for j in range(half):
        ri, rj = first[i], first[j]
        a_ij = min(abs(ri - rj), 30 - abs(ri - rj))
        si, sj = first[i], second[j]
        b_ij = min(abs(si - sj), 30 - abs(si - sj))
        D_odd[i, j] = a_ij - b_ij

eigs, _ = mpmath.eigsy(D_odd)
inv_s2 = -1/mpmath.sqrt(2)
L30 = min(eigs, key=lambda e: abs(e - inv_s2))
delta30 = L30 - inv_s2

print(f"\n=== Numerical verification (200 digits) ===")
print(f"delta(30) = {mpmath.nstr(delta30, 40)}")

# Evaluate PSLQ poly
pslq_val = sum(c * delta30**k for k, c in enumerate(pslq_coeffs))
print(f"PSLQ poly at delta(30): {mpmath.nstr(pslq_val, 10)}")

# Evaluate SymPy-derived poly
sympy_val = sum(mpmath.mpf(str(c)) * delta30**k for k, c in enumerate(coeffs_low_to_high))
print(f"SymPy poly at delta(30): {mpmath.nstr(sympy_val, 10)}")

# Factor check: is the degree-8 irreducible over Q?
print(f"\n=== Irreducibility check ===")
MP_Q = Poly(MinPoly, d, domain=QQ)
print(f"Irreducible over Q: {MP_Q.is_irreducible}")

# Factor over Q(sqrt(2))
from sympy import QQ as QQ_sym
# The degree-8 should factor into two degree-4 factors over Q(sqrt(2))
# namely P(d - 1/sqrt(2)) and P(d + 1/sqrt(2))
P_plus = P.subs(x, d + sqrt(2)/2)
P_minus = P.subs(x, d - sqrt(2)/2)
product = expand(P_plus * P_minus)

# Check if product equals MinPoly (up to constant)
diff = expand(product - MinPoly)
print(f"\nP(d+1/sqrt(2)) * P(d-1/sqrt(2)) - MinPoly = {diff}")
if diff == 0:
    print("==> Degree-8 = P(d+1/√2) × P(d-1/√2) CONFIRMED")
    print("==> Factorization is EXACTLY as expected from Galois theory")
