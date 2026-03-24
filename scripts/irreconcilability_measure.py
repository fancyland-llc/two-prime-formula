"""
The Irreconcilability Measurement.
Compute ||[D, tau]|| / phi(m) across the primorial tower.
If it converges, delta_inf has a structural meaning.
"""
import numpy as np
from math import gcd
import time

def coprime_residues(m):
    return sorted(r for r in range(1, m) if gcd(r, m) == 1)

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

def legendre(a, p):
    a = a % p
    if a == 0: return 0
    return 1 if pow(a, (p-1)//2, p) == 1 else -1

print("=" * 80)
print("THE IRRECONCILABILITY MEASUREMENT")
print("||[D, tau]|| / phi(m) across the primorial tower")
print("=" * 80)

primorials = [6, 30, 210, 2310, 30030]

results = []

for m in primorials:
    t0 = time.time()
    cols = coprime_residues(m)
    n = len(cols)
    idx = {r: i for i, r in enumerate(cols)}
    
    print(f"\nm = {m}, phi(m) = {n}")
    
    # Build distance matrix D
    # Using vectorized approach for speed
    r_arr = np.array(cols)
    diff = np.abs(r_arr[:, None] - r_arr[None, :])
    D = np.minimum(diff, m - diff).astype(np.float64)
    
    # Build sigma permutation matrix (r -> m-r)
    S = np.zeros((n, n))
    for i, r in enumerate(cols):
        S[i, idx[m - r]] = 1
    
    # Build tau permutation matrix (r -> r^{-1} mod m)
    T = np.zeros((n, n))
    for i, r in enumerate(cols):
        T[i, idx[pow(r, -1, m)]] = 1
    
    # Commutator [D, tau] = D*T - T*D
    comm = D @ T - T @ D
    
    # Multiple norms
    frob = np.linalg.norm(comm, 'fro')           # Frobenius norm
    op_norm = np.linalg.norm(comm, 2)             # Operator (spectral) norm
    max_norm = np.max(np.abs(comm))               # Max entry
    trace_sq = np.sqrt(np.trace(comm.T @ comm))   # = Frobenius
    
    # Also: commutator of D with sigma (should be 0)
    comm_sigma = D @ S - S @ D
    frob_sigma = np.linalg.norm(comm_sigma, 'fro')
    
    # Normalize
    frob_per_phi = frob / n
    frob_per_phi2 = frob / (n * n)
    op_per_phi = op_norm / n
    frob_per_n32 = frob / (n ** 1.5)
    
    # The Perron eigenvalue of D+ for comparison
    P_plus = 0.5 * (np.eye(n) + S)
    D_even = P_plus @ D @ P_plus
    evals_even = np.linalg.eigvalsh(D_even)
    perron = np.max(evals_even)
    
    # Max eigenvalue of D_odd (should approach -1/sqrt(2))
    P_minus = 0.5 * (np.eye(n) - S)
    D_odd = P_minus @ D @ P_minus
    evals_odd = np.linalg.eigvalsh(D_odd)
    # D_odd has n/2 zero eigenvalues (from projection), take the extremes of the rest
    nonzero_odd = evals_odd[np.abs(evals_odd) > 1e-10]
    max_odd = np.max(nonzero_odd)
    deficit = -1/np.sqrt(2) - max_odd
    
    elapsed = time.time() - t0
    
    print(f"  ||[D, sigma]||_F = {frob_sigma:.6e}  (should be ~0)")
    print(f"  ||[D, tau]||_F   = {frob:.6e}")
    print(f"  ||[D, tau]||_op  = {op_norm:.6e}")
    print(f"  max|[D,tau]|     = {max_norm:.6e}")
    print(f"  ||[D,tau]||_F / phi(m)        = {frob_per_phi:.6e}")
    print(f"  ||[D,tau]||_F / phi(m)^2      = {frob_per_phi2:.6e}")
    print(f"  ||[D,tau]||_F / phi(m)^{1.5:.1f}    = {frob_per_n32:.6e}")
    print(f"  ||[D,tau]||_op / phi(m)       = {op_per_phi:.6e}")
    print(f"  Perron eigenvalue (D+)        = {perron:.6e}")
    print(f"  max eigenvalue (D-)           = {max_odd:.10f}")
    print(f"  deficit delta(m)              = {deficit:.10e}")
    print(f"  ||[D,tau]||_F / Perron        = {frob / perron:.6e}")
    print(f"  time: {elapsed:.1f}s")
    
    results.append({
        'm': m, 'phi': n, 'frob': frob, 'op': op_norm, 'max_entry': max_norm,
        'perron': perron, 'max_odd': max_odd, 'deficit': deficit
    })

# =================================================================
# SCALING ANALYSIS
# =================================================================
print("\n" + "=" * 80)
print("SCALING ANALYSIS")
print("=" * 80)

print(f"\n{'m':>8} {'phi':>6} {'||[D,t]||_F':>14} {'/ phi':>12} {'/ phi^2':>12} "
      f"{'/ phi^1.5':>12} {'/ Perron':>12} {'deficit':>14}")
print("-" * 100)

for r in results:
    m, n = r['m'], r['phi']
    f = r['frob']
    print(f"{m:8d} {n:6d} {f:14.4e} {f/n:12.4e} {f/n**2:12.6e} "
          f"{f/n**1.5:12.6e} {f/r['perron']:12.6e} {r['deficit']:14.6e}")

# Estimate scaling exponent from consecutive pairs
print("\nScaling exponents (log-log slope between consecutive primorials):")
for i in range(1, len(results)):
    r0 = results[i-1]
    r1 = results[i]
    if r0['frob'] > 0 and r1['frob'] > 0:
        alpha_frob = np.log(r1['frob'] / r0['frob']) / np.log(r1['phi'] / r0['phi'])
        alpha_op = np.log(r1['op'] / r0['op']) / np.log(r1['phi'] / r0['phi'])
        alpha_perron = np.log(r1['perron'] / r0['perron']) / np.log(r1['phi'] / r0['phi'])
        print(f"  m={r0['m']:>5d} -> {r1['m']:>5d}: "
              f"alpha_Frob = {alpha_frob:.4f}, "
              f"alpha_op = {alpha_op:.4f}, "
              f"alpha_Perron = {alpha_perron:.4f}")

# =================================================================
# DECOMPOSE THE COMMUTATOR BY LEGENDRE CHARACTER
# =================================================================
print("\n" + "=" * 80)
print("COMMUTATOR DECOMPOSITION BY LEGENDRE CHARACTER")
print("=" * 80)

for m in [30, 210, 2310]:
    cols = coprime_residues(m)
    n = len(cols)
    idx = {r: i for i, r in enumerate(cols)}
    odd_primes = [p for p in prime_factors(m) if p > 2]
    
    r_arr = np.array(cols)
    diff = np.abs(r_arr[:, None] - r_arr[None, :])
    D = np.minimum(diff, m - diff).astype(np.float64)
    
    T = np.zeros((n, n))
    for i, r in enumerate(cols):
        T[i, idx[pow(r, -1, m)]] = 1
    
    comm = D @ T - T @ D
    frob_total = np.linalg.norm(comm, 'fro')
    
    print(f"\nm = {m}, odd primes: {odd_primes}")
    
    # Build character projection for each Legendre character chi_p
    for p in odd_primes:
        # chi_p(r) = Legendre(r, p)
        chi = np.array([legendre(r, p) for r in cols], dtype=float)
        
        # Projection onto chi_p = +1 subspace
        mask_plus = np.array([1 if legendre(r, p) == 1 else 0 for r in cols], dtype=float)
        mask_minus = np.array([1 if legendre(r, p) == -1 else 0 for r in cols], dtype=float)
        
        # Project commutator: weight by character
        # Chi_p as diagonal matrix
        Chi = np.diag(chi)
        
        # Component of commutator "along" chi_p: (1/2)(comm + Chi @ comm @ Chi)
        # and "orthogonal" to chi_p: (1/2)(comm - Chi @ comm @ Chi)
        comm_aligned = 0.5 * (comm + Chi @ comm @ Chi)
        comm_anti = 0.5 * (comm - Chi @ comm @ Chi)
        
        frob_aligned = np.linalg.norm(comm_aligned, 'fro')
        frob_anti = np.linalg.norm(comm_anti, 'fro')
        
        pmod4 = p % 4
        chi_neg1 = legendre(-1, p)
        
        print(f"  p = {p:2d} (p mod 4 = {pmod4}, chi_p(-1) = {chi_neg1:+d}): "
              f"aligned = {frob_aligned:10.4f} ({100*frob_aligned/frob_total:5.1f}%), "
              f"anti-aligned = {frob_anti:10.4f} ({100*frob_anti/frob_total:5.1f}%)")

# =================================================================
# THE DEFICIT RATIO
# =================================================================
print("\n" + "=" * 80)
print("DEFICIT vs COMMUTATOR RATIO")
print("=" * 80)

print(f"\n{'m':>8} {'phi':>6} {'delta(m)':>14} {'||[D,t]||_op':>14} "
      f"{'delta*phi':>14} {'delta*phi^2':>14}")
print("-" * 80)
for r in results:
    m, n = r['m'], r['phi']
    d = abs(r['deficit'])
    print(f"{m:8d} {n:6d} {d:14.6e} {r['op']:14.6e} "
          f"{d*n:14.6e} {d*n*n:14.6e}")

print("\n" + "=" * 80)
print("DONE")
print("=" * 80)
