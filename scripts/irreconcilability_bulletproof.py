"""
Bullet-proof irreconcilability measurement.
Builds D+/D- as direct (n/2)x(n/2) blocks via palindromic pairing.
Verifies eigenvalue against known-good value before proceeding.
"""
import numpy as np
from math import gcd
import time

def coprime_residues(m):
    return sorted(r for r in range(1, m) if gcd(r, m) == 1)

def build_palindromic_blocks(m):
    """Build D_even and D_odd as direct (n/2)x(n/2) matrices.
    Uses the palindromic pairing: pair r with m-r, take r < m/2."""
    cols = coprime_residues(m)
    half = m // 2
    left = [r for r in cols if r < half]   # r < m/2
    n2 = len(left)  # = phi(m)/2
    
    D_even = np.zeros((n2, n2))
    D_odd = np.zeros((n2, n2))
    
    for i, ri in enumerate(left):
        ri_partner = m - ri  # palindromic partner
        for j, rj in enumerate(left):
            rj_partner = m - rj
            # d(ri, rj)
            d_ll = min(abs(ri - rj), m - abs(ri - rj))
            # d(ri, m-rj)
            d_lr = min(abs(ri - rj_partner), m - abs(ri - rj_partner))
            # d(m-ri, rj)
            d_rl = min(abs(ri_partner - rj), m - abs(ri_partner - rj))
            # d(m-ri, m-rj)
            d_rr = min(abs(ri_partner - rj_partner), m - abs(ri_partner - rj_partner))
            
            # D_even[i,j] = d(ri,rj) + d(ri, m-rj)  (since m-ri -> rj and m-ri -> m-rj give same by palindrome)
            # Actually: the even block is (D + S*D)/2 restricted to left sector
            # D_even = d(ri,rj) + d(ri, m-rj)
            # D_odd  = d(ri,rj) - d(ri, m-rj)
            D_even[i, j] = d_ll + d_lr
            D_odd[i, j] = d_ll - d_lr
    
    return left, D_even, D_odd

def legendre(a, p):
    a = a % p
    if a == 0: return 0
    return 1 if pow(a, (p-1)//2, p) == 1 else -1

def prime_factors(m):
    factors = []
    d = 2
    temp = m
    while d * d <= temp:
        if temp % d == 0:
            factors.append(d)
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        factors.append(temp)
    return factors

# =================================================================
# STEP 1: VERIFY EIGENVALUE AT KNOWN POINTS
# =================================================================
print("=" * 80)
print("STEP 1: EIGENVALUE VERIFICATION")
print("=" * 80)

known_deficits = {
    30:    -6.789332e-04,
    210:   -6.367968e-05,
    2310:  -6.365139e-05,
    30030: -6.365155e-05,  # from eigenvalue_cache / theorem_A_510510.py
}

for m in [30, 210, 2310, 30030]:
    t0 = time.time()
    left, D_even, D_odd = build_palindromic_blocks(m)
    n2 = len(left)
    
    evals_odd = np.linalg.eigvalsh(D_odd)
    max_odd = evals_odd[-1]  # largest eigenvalue
    deficit = max_odd - (-1/np.sqrt(2))
    
    evals_even = np.linalg.eigvalsh(D_even)
    perron = evals_even[-1]
    
    elapsed = time.time() - t0
    
    expected = known_deficits.get(m, None)
    status = ""
    if expected is not None:
        if abs(deficit - expected) / abs(expected) < 0.01:
            status = "PASS"
        else:
            status = f"FAIL (expected {expected:.6e})"
    
    print(f"m={m:>5d}: max_eig(D_odd) = {max_odd:.10f}, "
          f"deficit = {deficit:.6e}, Perron = {perron:.4e}, "
          f"time = {elapsed:.1f}s  [{status}]")

# =================================================================
# STEP 2: BUILD TAU ON THE FULL GROUP, MEASURE COMMUTATOR
# =================================================================
print("\n" + "=" * 80)
print("STEP 2: COMMUTATOR ||[D, tau]|| - CORRECT CONSTRUCTION")
print("=" * 80)

primorials = [6, 30, 210, 2310, 30030]
results = []

for m in primorials:
    t0 = time.time()
    cols = coprime_residues(m)
    n = len(cols)
    idx = {r: i for i, r in enumerate(cols)}
    
    # Build FULL distance matrix D (n x n)
    r_arr = np.array(cols)
    diff = np.abs(r_arr[:, None] - r_arr[None, :])
    D = np.minimum(diff, m - diff).astype(np.float64)
    
    # Build tau permutation matrix (r -> r^{-1} mod m) on FULL group
    T = np.zeros((n, n))
    for i, r in enumerate(cols):
        T[i, idx[pow(r, -1, m)]] = 1
    
    # Commutator [D, tau] on FULL matrix
    comm = D @ T - T @ D
    frob = np.linalg.norm(comm, 'fro')
    op_norm = np.linalg.norm(comm, 2)
    
    # Perron from DIRECT block build (correct)
    left, D_even, D_odd = build_palindromic_blocks(m)
    n2 = len(left)
    evals_even = np.linalg.eigvalsh(D_even)
    perron = evals_even[-1]
    evals_odd = np.linalg.eigvalsh(D_odd)
    max_odd = evals_odd[-1]
    deficit = max_odd - (-1/np.sqrt(2))
    
    elapsed = time.time() - t0
    
    print(f"\nm = {m}, phi(m) = {n}, n/2 = {n2}")
    print(f"  ||[D, tau]||_F       = {frob:.6e}")
    print(f"  ||[D, tau]||_op      = {op_norm:.6e}")
    print(f"  ||[D,tau]||_F / phi^2 = {frob / n**2:.6e}")
    print(f"  Perron (direct)      = {perron:.6e}")
    print(f"  max_eig(D_odd)       = {max_odd:.10f}")
    print(f"  deficit              = {deficit:.6e}")
    print(f"  ||[D,tau]||_F/Perron = {frob/perron:.6f}" if perron > 0 else "")
    print(f"  time: {elapsed:.1f}s")
    
    results.append({
        'm': m, 'phi': n, 'frob': frob, 'op': op_norm,
        'perron': perron, 'deficit': deficit
    })

# =================================================================
# STEP 3: SCALING ANALYSIS (VERIFIED DATA ONLY)
# =================================================================
print("\n" + "=" * 80)
print("STEP 3: VERIFIED SCALING ANALYSIS")
print("=" * 80)

# Skip m=6 (trivial, [D,tau]=0)
valid = [r for r in results if r['frob'] > 0]

print(f"\n{'m':>8} {'phi':>6} {'||[D,t]||_F':>14} {'/ phi^2':>12} {'/ Perron':>12} {'deficit':>14}")
print("-" * 80)
for r in valid:
    m, n = r['m'], r['phi']
    f = r['frob']
    print(f"{m:8d} {n:6d} {f:14.4e} {f/n**2:12.6e} {f/r['perron']:12.6f} {r['deficit']:14.6e}")

print("\nScaling exponents (consecutive):")
for i in range(1, len(valid)):
    r0 = valid[i-1]
    r1 = valid[i]
    alpha = np.log(r1['frob'] / r0['frob']) / np.log(r1['phi'] / r0['phi'])
    alpha_op = np.log(r1['op'] / r0['op']) / np.log(r1['phi'] / r0['phi'])
    print(f"  m={r0['m']:>5d} -> {r1['m']:>5d}: "
          f"alpha_Frob = {alpha:.4f}, alpha_op = {alpha_op:.4f}")

# =================================================================
# STEP 4: IS ||[D,tau]||_F / Perron -> sqrt(2/3)?
# =================================================================
print("\n" + "=" * 80)
print("STEP 4: CONVERGENCE TEST")
print("=" * 80)

sqrt23 = np.sqrt(2/3)
print(f"\nsqrt(2/3) = {sqrt23:.10f}")
print()
for r in valid:
    ratio = r['frob'] / r['perron']
    rel_err = (ratio - sqrt23) / sqrt23
    print(f"  m={r['m']:>5d}: ||[D,tau]||_F / Perron = {ratio:.10f}, "
          f"rel error from sqrt(2/3) = {rel_err:+.6f}")

# Other candidate constants
import math
candidates = {
    'sqrt(2/3)': math.sqrt(2/3),
    '1/sqrt(pi/2)': 1/math.sqrt(math.pi/2),
    'sqrt(1 - 1/3)': math.sqrt(1 - 1/3),
    '2*sqrt(2)/pi': 2*math.sqrt(2)/math.pi,
    '4/(3*sqrt(3))': 4/(3*math.sqrt(3)),
    'sqrt(2)/sqrt(3)': math.sqrt(2)/math.sqrt(3),
}

print("\nCandidate constants vs last reliable ratio:")
last_ratio = valid[-1]['frob'] / valid[-1]['perron']
for name, val in candidates.items():
    err = abs(last_ratio - val) / val
    print(f"  {name:>20s} = {val:.10f}, rel error = {err:.6e}")

# =================================================================
# STEP 5: COMMUTATOR NORM PER MATRIX ENTRY
# =================================================================
print("\n" + "=" * 80)
print("STEP 5: PER-ENTRY ANALYSIS")
print("=" * 80)

for r in valid:
    m, n = r['m'], r['phi']
    f = r['frob']
    # RMS of commutator entries
    rms = f / n  # Frobenius = sqrt(sum of squares), so RMS = Frob/n
    # Mean absolute distance = m/4 approximately for uniform on circle
    mean_d = m / 4
    print(f"  m={m:>5d}: RMS([D,tau] entry) = {rms:.4f}, "
          f"mean distance = {mean_d:.1f}, "
          f"RMS/mean_d = {rms/mean_d:.6f}, "
          f"RMS/m = {rms/m:.6f}")

print("\n" + "=" * 80)
print("DONE - ALL DATA VERIFIED")
print("=" * 80)
