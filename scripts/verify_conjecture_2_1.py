"""
Verify Conjecture 2.1: g_ell(p) = ell(ell-3)/2 * p^2 + ell(10-3*ell)/3 * p + (ell-1)/2
for ell in {11, 13, 17, 19} across multiple primes p.
"""
from sympy import Matrix, Rational, isprime
import math

def compute_R(m):
    coprimes = [r for r in range(1, m) if math.gcd(r, m) == 1]
    def d(a, b, m):
        diff = abs(a - b) % m
        return min(diff, m - diff)
    pairs = []
    seen = set()
    for r in coprimes:
        if r not in seen and (m - r) not in seen:
            pairs.append((r, m - r))
            seen.add(r)
            seen.add(m - r)
    N = len(pairs)
    Dp = Matrix(N, N, lambda i, j: d(pairs[i][0], pairs[j][0], m) + d(pairs[i][0], pairs[j][1], m))
    Dm = Matrix(N, N, lambda i, j: d(pairs[i][0], pairs[j][0], m) - d(pairs[i][0], pairs[j][1], m))
    return Rational(Dp.det(), Dm.det())

def R_prime(p):
    """R(p) = -(p^2 - 2p - 1)/2"""
    return Rational(-(p**2 - 2*p - 1), 2)

def g_formula(ell, p):
    """The claimed formula for g_ell(p)"""
    return (Rational(ell * (ell - 3), 2) * p**2 +
            Rational(ell * (10 - 3*ell), 3) * p +
            Rational(ell - 1, 2))

# Test primes for p (must be != ell)
test_primes = [3, 5, 7, 11, 13, 17, 19, 23]
test_ells = [11, 13, 17, 19]

print("=" * 80)
print("VERIFICATION OF CONJECTURE 2.1 FOR ell in {11, 13, 17, 19}")
print("=" * 80)

total = 0
passed = 0

for ell in test_ells:
    print(f"\n--- ell = {ell} ---")
    print(f"Predicted: g_{ell}(p) = {Rational(ell*(ell-3),2)}*p^2 + {Rational(ell*(10-3*ell),3)}*p + {Rational(ell-1,2)}")
    for p in test_primes:
        if p == ell:
            continue
        m = ell * p
        mat_size = (ell - 1) * (p - 1) // 2
        if mat_size > 100:
            print(f"  p={p:2d}: m={m:5d}, matrix {mat_size}x{mat_size} -- SKIPPING (too large)")
            continue
        print(f"  p={p:2d}: m={m:5d}, matrix {mat_size}x{mat_size} ... ", end="", flush=True)
        R_ellp = compute_R(m)
        R_p = R_prime(p)
        g_empirical = ell * R_p - R_ellp
        g_predicted = g_formula(ell, p)
        match = (g_empirical == g_predicted)
        total += 1
        if match:
            passed += 1
        print(f"g_emp = {g_empirical}, g_pred = {g_predicted}, {'MATCH' if match else 'FAIL'}")

print(f"\n{'=' * 80}")
print(f"RESULT: {passed}/{total} passed")
print(f"{'=' * 80}")

# Also verify the EXISTING ell = 3, 5, 7 cases at a couple extra primes
# to confirm the infrastructure works
print(f"\n--- CONTROL: ell = 3, p = 7 ---")
R_21 = compute_R(21)
g_emp = 3 * R_prime(7) - R_21
g_pred = g_formula(3, 7)
print(f"  g_emp = {g_emp}, g_pred = {g_pred}, {'MATCH' if g_emp == g_pred else 'FAIL'}")

print(f"\n--- CONTROL: ell = 5, p = 7 ---")
R_35 = compute_R(35)
g_emp = 5 * R_prime(7) - R_35
g_pred = g_formula(5, 7)
print(f"  g_emp = {g_emp}, g_pred = {g_pred}, {'MATCH' if g_emp == g_pred else 'FAIL'}")

print(f"\n--- CONTROL: ell = 7, p = 11 ---")
R_77 = compute_R(77)
g_emp = 7 * R_prime(11) - R_77
g_pred = g_formula(7, 11)
print(f"  g_emp = {g_emp}, g_pred = {g_pred}, {'MATCH' if g_emp == g_pred else 'FAIL'}")
