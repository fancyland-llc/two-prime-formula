"""
THE REAL COOLING RATE: What controls Corr(d(r,τ(s)), d(τ(r),s)) → 0?

Kloosterman sums: DEAD (ratio diverges 1.8 → -6686).
Gemini's Euler product: DEAD (converges to constant 6/π², not zero).

So what IS the mechanism?

The alignment error A - 3/4 is proportional to the correlation between
d(r, τ(s)) and d(τ(r), s). As τ scrambles better, this correlation → 0.

The scrambling power of τ depends on how "random" the map r → r⁻¹ looks
on the circle Z/mZ. Let's measure the DISPLACEMENT r⁻¹ - r mod m and
its statistical properties.
"""
import numpy as np
from math import gcd
import time

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]

def primorial(k):
    m = 1
    for i in range(k):
        m *= PRIMES[i]
    return m

def circular_distance(r, s, m):
    d = abs(r - s)
    return min(d, m - d)

# ============================================================
# PART 1: Displacement statistics of τ
# ============================================================
print("=" * 80)
print("PART 1: Displacement r⁻¹ - r mod m (taken to [-m/2, m/2])")
print("=" * 80)
print()

for k in range(3, 8):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    
    displacements = []
    for r in resids:
        r_inv = pow(r, -1, m)
        delta = (r_inv - r) % m
        if delta > m // 2:
            delta -= m
        displacements.append(delta)
    
    arr = np.array(displacements, dtype=float)
    mean_disp = np.mean(arr)
    var_disp = np.var(arr)
    rms_disp = np.sqrt(np.mean(arr**2))
    
    # How many fixed points (r = r⁻¹)?
    fixed = sum(1 for r in resids if pow(r, -1, m) == r)
    # How many r with r⁻¹ = m-r (i.e. r² ≡ -1)?
    anti_fixed = sum(1 for r in resids if pow(r, -1, m) == m - r)
    
    print(f"m={m:>8d}  φ(m)={n:>6d}  fixed_pts={fixed:>4d}  anti_fixed={anti_fixed}")
    print(f"  mean(Δ)={mean_disp:.4f}  var(Δ)={var_disp:.4e}  "
          f"RMS(Δ)={rms_disp:.4f}  RMS/m = {rms_disp/m:.6f}")
    print(f"  var(Δ)/m² = {var_disp/m**2:.8f}  "
          f"target 1/12 (uniform) = {1/12:.8f}  "
          f"ratio = {var_disp/m**2 * 12:.8f}")
    print()

# ============================================================
# PART 2: Fourier spectrum of the displacement
# ============================================================
print("=" * 80)
print("PART 2: Fourier transform of 1_{(Z/mZ)*}(r) · e^{2πi·r⁻¹/m}")
print("This is the 'inversion character' — how random does τ look?")
print("=" * 80)
print()

for k in range(3, 6):  # m = 30, 210, 2310
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    
    # Build the indicator × phase function on Z/mZ
    f = np.zeros(m, dtype=complex)
    for r in resids:
        r_inv = pow(r, -1, m)
        f[r] = np.exp(2j * np.pi * r_inv / m)
    
    # DFT
    F = np.fft.fft(f)
    power = np.abs(F)**2
    
    # Top 10 modes by power
    top_idx = np.argsort(power)[::-1][:10]
    print(f"m = {m}, top 10 Fourier modes:")
    for idx in top_idx:
        print(f"  k={idx:>5d}  |F(k)|² = {power[idx]:.4f}")
    
    # Total power (Parseval)
    print(f"  Total power = {np.sum(power):.4f}  (should = m·φ(m) = {m*n})")
    print()

# ============================================================
# PART 3: The correlation as a function of the displacement spectrum
# ============================================================
print("=" * 80)
print("PART 3: Direct correlation decomposition")
print()
print("Corr = Σ_{r,s} [d(r,τ(s)) - E[d]] · [d(τ(r),s) - E[d]] / (n²·Var[d])")
print("     = Σ_{r,s} d_centered(r,τ(s)) · d_centered(τ(r),s) / (n²·Var[d])")
print("=" * 80)
print()

correlations = []
errors = []
n_fixed_list = []

for k in range(3, 7):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    inv_cache = {r: pow(r, -1, m) for r in resids}
    
    # Compute E[d] and Var[d]
    sum_d = 0
    sum_d2 = 0
    count = 0
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            d = circular_distance(resids[i], resids[j], m)
            sum_d += d
            sum_d2 += d*d
            count += 1
    E_d = sum_d / count
    E_d2 = sum_d2 / count
    Var_d = E_d2 - E_d**2
    
    # Compute covariance
    sum_cov = 0
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            if i == j:
                continue
            s = resids[j]
            ts = inv_cache[s]
            a = circular_distance(r, ts, m) - E_d
            b = circular_distance(tr, s, m) - E_d
            sum_cov += a * b
    
    cov = sum_cov / count
    corr = cov / Var_d
    
    # Alignment error
    sum_d2_all = 0
    sum_cross = 0
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            sum_d2_all += circular_distance(r, s, m)**2
            sum_cross += circular_distance(r, ts, m) * circular_distance(tr, s, m)
    A = sum_cross / sum_d2_all
    error = A - 0.75
    
    # Number of self-inverse residues
    n_fixed = sum(1 for r in resids if inv_cache[r] == r)
    
    correlations.append(corr)
    errors.append(error)
    n_fixed_list.append(n_fixed)
    
    print(f"m={m:>8d}  Corr = {corr:+.10f}  A-3/4 = {error:.10e}  "
          f"n_self_inv = {n_fixed}")
    # Check: error ≈ Corr × Var/E[d²]
    predicted = corr * Var_d / E_d2
    print(f"          Corr·Var/E[d²] = {predicted:.10e}  "
          f"ratio = {error/predicted:.6f}")

# ============================================================
# PART 4: Self-inverse residues as the mechanism?
# ============================================================
print()
print("=" * 80)
print("PART 4: Self-inverse residues r² ≡ 1 (mod m)")
print("These are the elements where τ(r) = r — they contribute PERFECTLY")
print("correlated terms to the cross-sum, biasing alignment upward.")
print("=" * 80)
print()

for k in range(3, 8):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    
    # Count solutions to r² ≡ 1 (mod m)
    # By CRT: r² ≡ 1 (mod p) has exactly 2 solutions for each odd prime p
    # and 1 solution for p=2. So number of self-inverse = 2^(k-1) for primorial(k).
    self_inv = [r for r in resids if pow(r, 2, m) == 1]
    n_si = len(self_inv)
    n_si_predicted = 2**(k-1)
    
    # Fraction of self-inverse elements
    frac = n_si / n
    
    print(f"m={m:>8d}  φ(m)={n:>6d}  self-inv={n_si:>6d}  "
          f"predicted 2^(k-1)={n_si_predicted:>6d}  "
          f"fraction={frac:.6f}  1/fraction={1/frac:.2f}")

# ============================================================
# PART 5: Contribution of self-inverse elements to alignment
# ============================================================
print()
print("=" * 80)
print("PART 5: Decompose alignment into self-inv and non-self-inv contributions")
print("=" * 80)
print()

for k in range(3, 7):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    inv_cache = {r: pow(r, -1, m) for r in resids}
    
    self_inv_set = {r for r in resids if inv_cache[r] == r}
    non_si_set = {r for r in resids if inv_cache[r] != r}
    
    # Decompose the cross-sum by whether r and/or s are self-inverse
    # Cross term: Σ d(r,τ(s))·d(τ(r),s) 
    # If BOTH r and s are self-inverse: τ(r)=r, τ(s)=s, so term = d(r,s)·d(r,s) = d²
    # If only r is self-inverse: τ(r)=r, so term = d(r,τ(s))·d(r,s)
    # If only s is self-inverse: τ(s)=s, so term = d(r,s)·d(τ(r),s)
    # If neither: term = d(r,τ(s))·d(τ(r),s)
    
    sum_both_si = 0     # r ∈ SI, s ∈ SI
    sum_r_si = 0        # r ∈ SI, s ∉ SI
    sum_s_si = 0        # r ∉ SI, s ∈ SI
    sum_neither = 0     # r ∉ SI, s ∉ SI
    sum_d2_total = 0
    
    n_both = 0
    n_r_si = 0
    n_s_si = 0
    n_neither = 0
    
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        r_is_si = r in self_inv_set
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            s_is_si = s in self_inv_set
            
            cross = circular_distance(r, ts, m) * circular_distance(tr, s, m)
            d2 = circular_distance(r, s, m)**2
            sum_d2_total += d2
            
            if r_is_si and s_is_si:
                sum_both_si += cross
                n_both += 1
            elif r_is_si:
                sum_r_si += cross
                n_r_si += 1
            elif s_is_si:
                sum_s_si += cross
                n_s_si += 1
            else:
                sum_neither += cross
                n_neither += 1
    
    total_cross = sum_both_si + sum_r_si + sum_s_si + sum_neither
    A = total_cross / sum_d2_total
    
    # The "both SI" term contributes d(r,s)² — exactly equal to sum_d2 for those pairs
    sum_d2_both_si = 0
    for r in self_inv_set:
        for s in self_inv_set:
            sum_d2_both_si += circular_distance(r, s, m)**2
    
    n_si = len(self_inv_set)
    n_nsi = len(non_si_set)
    
    # The alignment from ONLY the non-self-inverse pairs
    A_neither = sum_neither / sum_d2_total if sum_d2_total > 0 else 0
    A_both = sum_both_si / sum_d2_total
    A_mixed = (sum_r_si + sum_s_si) / sum_d2_total
    
    # The excess alignment from self-inverse element pairs
    # For both-SI pairs: cross = d² (perfect correlation)
    # The fraction of pairs that are both-SI: (n_si/n)²
    # Their contribution to A: (n_si/n)² × E[d²_{SI}]/E[d²]
    # Non-SI pairs at large m should give alignment 3/4
    # So excess ≈ (n_si/n)² × (1 - 3/4) = (n_si/n)² / 4
    
    frac_si = n_si / n
    predicted_excess = frac_si**2 / 4  # crude model
    
    print(f"m={m:>8d}  n_SI={n_si}  n_non={n_nsi}")
    print(f"  A_total = {A:.10f}  (error = {A-0.75:.6e})")
    print(f"  A_both_SI  = {A_both:.10f}  ({n_both:>10d} pairs, {n_both/n**2*100:.2f}%)")
    print(f"  A_mixed    = {A_mixed:.10f}  ({n_r_si+n_s_si:>10d} pairs)")
    print(f"  A_neither  = {A_neither:.10f}  ({n_neither:>10d} pairs)")
    print(f"  Both-SI cross = d²? {sum_both_si == sum_d2_both_si}")
    print(f"  frac_SI² / 4 = {predicted_excess:.6e}  actual excess = {A-0.75:.6e}")
    print(f"  ratio = {(A-0.75)/predicted_excess:.6f}" if predicted_excess > 0 else "")
    print()

# ============================================================
# PART 6: The fraction of self-inverse elements IS the mechanism!
# ============================================================
print("=" * 80)
print("PART 6: Self-inverse fraction scaling")
print("n_SI = 2^(k-1) for primorial with k primes")
print("φ(m) = Π(p-1) for primorial")
print("frac = 2^(k-1) / Π(p-1)")
print("=" * 80)
print()

fracs = []
errs = []
for k in range(3, 8):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    n_si = 2**(k-1)
    frac = n_si / n
    
    primes = PRIMES[:k]
    phi = 1
    for p in primes:
        phi *= (p - 1)
    
    print(f"m={m:>8d}  k={k}  2^(k-1)={n_si:>6d}  φ(m)={phi:>6d}  "
          f"frac={frac:.8f}  frac²={frac**2:.8e}")
    fracs.append(frac)

print()
print("Alignment error vs frac_SI²:")
for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    frac = 2**(k-1) / n
    err = [0.1103448276, 0.006712279506, 0.0005842851015, 0.00008811769785][k-3]
    print(f"  m={m:>8d}  error={err:.6e}  frac²={frac**2:.6e}  "
          f"error/frac²={err/frac**2:.6f}  4·error/frac²={4*err/frac**2:.6f}")

print()
print("If error ≈ C · frac_SI², then C should be constant:")
print("This would mean the cooling rate is governed by 2^(2k) / φ(m)²")
print("= 4^k / Π(p_i - 1)² — a product over primes!")
