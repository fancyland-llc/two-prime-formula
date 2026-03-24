"""
KLOOSTERMAN SUM TEST: Is K(1,-1;m) the mechanism behind the alignment convergence?

Claude's analytical prediction:
  A(m) - 3/4 ≈ K(1,-1;m) * (3/4) / φ(m)²

where K(1,-1;m) = Σ_{r ∈ (Z/mZ)*} e^{2πi(r - r⁻¹)/m}

If this matches the observed alignment errors (0.1103, 0.00671, 0.000584, 0.0000881),
the Kloosterman sum IS the mechanism and the cooling rate is controlled by Weil bounds.
"""
import numpy as np
from math import gcd

def kloosterman(a, b, m):
    """K(a,b;m) = Σ_{r ∈ (Z/mZ)*} e^{2πi(ar + br⁻¹)/m}"""
    result = 0.0 + 0.0j
    for r in range(1, m):
        if gcd(r, m) == 1:
            r_inv = pow(r, -1, m)
            result += np.exp(2j * np.pi * (a * r + b * r_inv) / m)
    return result

def circular_distance(r, s, m):
    d = abs(r - s)
    return min(d, m - d)

PRIMES = [2, 3, 5, 7, 11, 13, 17]

def primorial(k):
    m = 1
    for i in range(k):
        m *= PRIMES[i]
    return m

# ============================================================
# PART 1: Compute K(1,-1;m) and test Claude's prediction
# ============================================================
print("=" * 80)
print("PART 1: Kloosterman sum K(1,-1;m) and alignment error prediction")
print("=" * 80)
print()

observed_errors = {}

for k in range(3, 7):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    inv_cache = {r: pow(r, -1, m) for r in resids}
    
    # Compute actual alignment
    sum_d2 = 0
    sum_cross = 0
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            d_rs = circular_distance(r, s, m)
            d_r_ts = circular_distance(r, ts, m)
            d_tr_s = circular_distance(tr, s, m)
            sum_d2 += d_rs * d_rs
            sum_cross += d_r_ts * d_tr_s
    
    A = sum_cross / sum_d2
    error = A - 0.75
    observed_errors[m] = error
    
    # Compute Kloosterman sum K(1,-1;m)
    K = kloosterman(1, -1, m)
    K_real = K.real
    K_imag = K.imag
    
    # Claude's prediction
    predicted_error = K_real * 0.75 / n**2
    
    # Weil bound: |K(a,b;m)| ≤ τ(m) * sqrt(m) * gcd(a*b, m)^{1/2} ... simplified
    # For primorial m with k odd primes: τ(m) = 2^k
    tau_m = 2**k
    weil_bound = tau_m * np.sqrt(m)
    
    print(f"m = {m}")
    print(f"  φ(m) = {n}")
    print(f"  K(1,-1;m) = {K_real:.6f} + {K_imag:.6f}i")
    print(f"  |K(1,-1;m)| = {abs(K):.6f}")
    print(f"  Weil bound τ(m)√m = {weil_bound:.2f}")
    print(f"  |K|/Weil = {abs(K)/weil_bound:.6f}")
    print(f"  Observed A - 3/4 = {error:.10e}")
    print(f"  Predicted (K·3/4/φ²) = {predicted_error:.10e}")
    print(f"  Ratio observed/predicted = {error/predicted_error:.6f}" if predicted_error != 0 else "  predicted = 0")
    print()

# ============================================================
# PART 2: Other Kloosterman sums K(a,b;m)
# ============================================================
print("=" * 80)
print("PART 2: Full Kloosterman spectrum K(a,b;m) for small a,b")
print("=" * 80)
print()

for k in range(3, 6):  # m = 30, 210, 2310
    m = primorial(k)
    print(f"m = {m}:")
    for a in range(1, 4):
        for b in [-1, 1, -2, 2]:
            K = kloosterman(a, b, m)
            print(f"  K({a},{b};{m}) = {K.real:+.4f} + {K.imag:+.4f}i  |K| = {abs(K):.4f}")
    print()

# ============================================================
# PART 3: Factored Kloosterman via CRT
# ============================================================
print("=" * 80)
print("PART 3: CRT factorization of K(1,-1;m)")
print("K(1,-1;m) = Π K(1,-1;p) for m = Π p (squarefree)")
print("(Kloosterman sums are multiplicative for coprime moduli)")
print("=" * 80)
print()

for k in range(3, 7):
    m = primorial(k)
    
    # Direct computation
    K_direct = kloosterman(1, -1, m)
    
    # Factored computation: K(a,b;pq) = K(a*q',b*q';p) * K(a*p',b*p';q) 
    # where q' = q^{-1} mod p, etc.
    # For squarefree m = p1*p2*...*pk, K(1,-1;m) = Π K(c_i, -c_i; p_i)
    # where c_i = (m/p_i)^{-1} mod p_i ... but this needs care.
    
    # Actually for Kloosterman sums of squarefree modulus:
    # K(a,b;m) = Π_{p|m} K(a*(m/p)^{-2}, b; p) ... no.
    # Let's just compute K(1,-1;p) for each prime factor.
    
    primes_of_m = [p for p in PRIMES[:k] if p > 1]
    
    K_per_prime = {}
    for p in primes_of_m:
        K_p = kloosterman(1, -1, p)
        K_per_prime[p] = K_p
        
    # Naive product (ignoring CRT twists)
    product = 1.0 + 0.0j
    for p in primes_of_m:
        product *= K_per_prime[p]
    
    print(f"m = {m}")
    for p in primes_of_m:
        K_p = K_per_prime[p]
        print(f"  K(1,-1;{p}) = {K_p.real:+.6f} + {K_p.imag:+.6f}i  |K| = {abs(K_p):.6f}")
    print(f"  Naive product Π K(1,-1;p) = {product.real:+.6f} + {product.imag:+.6f}i")
    print(f"  Direct K(1,-1;{m}) = {K_direct.real:+.6f} + {K_direct.imag:+.6f}i")
    print(f"  Match: {np.isclose(product, K_direct)}")
    print()

# ============================================================
# PART 4: Scaling analysis of the alignment error
# ============================================================
print("=" * 80)
print("PART 4: Scaling analysis - what DOES the error scale as?")
print("=" * 80)
print()

ms = []
errors = []
phis = []

for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    ms.append(m)
    phis.append(n)
    errors.append(observed_errors[m])

print("Raw data:")
for i in range(len(ms)):
    print(f"  m={ms[i]:>8d}  φ(m)={phis[i]:>6d}  A-3/4 = {errors[i]:.10e}")

print()
print("Error × φ(m):")
for i in range(len(ms)):
    print(f"  m={ms[i]:>8d}  (A-3/4)·φ(m) = {errors[i]*phis[i]:.10f}")

print()
print("Error × φ(m)^{1.08}:")
for i in range(len(ms)):
    print(f"  m={ms[i]:>8d}  (A-3/4)·φ(m)^1.08 = {errors[i]*phis[i]**1.08:.10f}")

print()
print("Error × m:")
for i in range(len(ms)):
    print(f"  m={ms[i]:>8d}  (A-3/4)·m = {errors[i]*ms[i]:.10f}")

print()
print("Error × m / log(m):")
for i in range(len(ms)):
    print(f"  m={ms[i]:>8d}  (A-3/4)·m/ln(m) = {errors[i]*ms[i]/np.log(ms[i]):.10f}")

# Try: error ∝ Σ 1/p² where p | m
print()
print("Comparison with Σ 1/p² over primes dividing m:")
for k in range(3, 7):
    m = primorial(k)
    primes = PRIMES[:k]
    sum_inv_p2 = sum(1/p**2 for p in primes)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    error = observed_errors[m]
    ratio = error / sum_inv_p2
    print(f"  m={m:>8d}  Σ1/p² = {sum_inv_p2:.6f}  error = {error:.6e}  "
          f"ratio = {ratio:.6e}")

# Try: error ∝ 1/p_k where p_k is the last prime added
print()
print("Error ratios vs 1/p_k:")
for i in range(1, len(ms)):
    ratio = errors[i] / errors[i-1]
    p_new = PRIMES[i+2]  # primes are 2,3,5,7,11,13,17; k starts at 3
    print(f"  m={ms[i-1]} -> {ms[i]}  p_new={p_new}  "
          f"error_ratio = {ratio:.6f}  1/p_new = {1/p_new:.6f}  "
          f"1/(p_new-1) = {1/(p_new-1):.6f}  1/p_new^2 = {1/p_new**2:.6f}")

# ============================================================
# PART 5: The REAL Kloosterman factorization via CRT
# ============================================================
print()
print("=" * 80)
print("PART 5: Correct CRT factorization of Kloosterman sums")
print("For m = p1·p2·...·pk (squarefree),")
print("K(a,b;m) = Π_i K(a·(m/pi)^{-1}, b·(m/pi)^{-1}; pi)")
print("where (m/pi)^{-1} is the inverse of m/pi modulo pi")
print("=" * 80)
print()

for k in range(3, 7):
    m = primorial(k)
    primes = PRIMES[:k]
    
    # Direct
    K_direct = kloosterman(1, -1, m)
    
    # CRT factored
    product = 1.0 + 0.0j
    for p in primes:
        m_over_p = m // p
        # (m/p)^{-1} mod p
        if p == 2:
            c = pow(m_over_p, -1, p) if gcd(m_over_p, p) == 1 else 0
        else:
            c = pow(m_over_p, -1, p)
        # K(1·c, -1·c; p) = K(c, -c; p)
        K_p = kloosterman(c, -c, p)
        product *= K_p
        if k <= 4:  # Only print details for small m
            print(f"  p={p}: m/p={m_over_p}, c=(m/p)^-1 mod p = {c}, "
                  f"K({c},{-c};{p}) = {K_p.real:+.4f}+{K_p.imag:+.4f}i")
    
    print(f"m = {m}")
    print(f"  CRT product  = {product.real:+.6f} + {product.imag:+.6f}i")
    print(f"  Direct K(1,-1;m) = {K_direct.real:+.6f} + {K_direct.imag:+.6f}i")
    print(f"  Match: {np.isclose(product, K_direct, atol=1e-6)}")
    print()

# ============================================================
# PART 6: Comprehensive model fitting
# ============================================================
print("=" * 80)
print("PART 6: Model fitting for alignment error")
print("=" * 80)
print()

# Model 1: error ∝ |K(1,-1;m)| / φ(m)²
print("Model 1: error ∝ |K(1,-1;m)| / φ(m)²")
for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    K = kloosterman(1, -1, m)
    model = abs(K) / n**2
    error = observed_errors[m]
    print(f"  m={m:>8d}  |K|/φ² = {model:.6e}  error = {error:.6e}  "
          f"ratio = {error/model:.6f}")

# Model 2: error ∝ K(1,-1;m).real / φ(m)²
print()
print("Model 2: error ∝ K(1,-1;m).real / φ(m)²")
for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    K = kloosterman(1, -1, m)
    model = K.real / n**2
    error = observed_errors[m]
    print(f"  m={m:>8d}  K_real/φ² = {model:.6e}  error = {error:.6e}  "
          f"ratio = {error/model:.6f}")

# Model 3: error = C * K(1,-1;m).real * E[d]² / (φ(m)² * E[d²])
#         = C * K_real * (m/4)² / (φ² * m²/12) = C * K_real * 3/(4*φ²)
print()
print("Model 3: error = C · K_real · 3/(4·φ²)  [Claude's exact formula]")
for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    K = kloosterman(1, -1, m)
    model = K.real * 3 / (4 * n**2)
    error = observed_errors[m]
    print(f"  m={m:>8d}  model = {model:.6e}  error = {error:.6e}  "
          f"ratio = {error/model:.6f}")

# Model 4: error = K(1,-1;m).real / (φ(m) * m/4)  [dimensional analysis]
print()
print("Model 4: error = K_real / (φ(m) · m/4)")
for k in range(3, 7):
    m = primorial(k)
    n = sum(1 for r in range(1, m) if gcd(r, m) == 1)
    K = kloosterman(1, -1, m)
    model = K.real / (n * m / 4)
    error = observed_errors[m]
    print(f"  m={m:>8d}  model = {model:.6e}  error = {error:.6e}  "
          f"ratio = {error/model:.6f}")

print()
print("=" * 80)
print("VERDICT")
print("=" * 80)
