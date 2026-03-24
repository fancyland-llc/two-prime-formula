"""
PROVE IT OR BURN IT: Is sqrt(2/3) the coupling constant?

Claude's conjecture: The ratio ||[D,tau]||_F / lambda_Perron converges to sqrt(2/3)
because E[d(tau(r),tau(s))^2] / E[d(r,s)^2] = 2/3 in the primorial limit.

This script tests BOTH:
  Part A: Direct distance statistics (no matrices needed)
  Part B: Cross-check against actual commutator norms from bulletproof computation
  Part C: Analytical decomposition - WHERE does 2/3 come from?
  Part D: Prove or burn - does the distance ratio ACTUALLY converge to 2/3?
"""
import numpy as np
from math import gcd
from itertools import combinations
import time

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]
TARGET = np.sqrt(2/3)

def primorial(k):
    m = 1
    for i in range(k):
        m *= PRIMES[i]
    return m

def coprime_residues(m):
    return [r for r in range(1, m) if gcd(r, m) == 1]

def circular_distance(r, s, m):
    d = abs(r - s)
    return min(d, m - d)

def mod_inverse(r, m):
    # Extended Euclidean
    return pow(r, -1, m)

# ============================================================
# PART A: DISTANCE STATISTICS UNDER MULTIPLICATIVE INVERSION
# ============================================================
print("=" * 70)
print("PART A: Distance ratio E[d(tau(r),tau(s))^2] / E[d(r,s)^2]")
print("Conjecture: this ratio -> 2/3 as m -> infinity")
print("=" * 70)

for k in range(3, 8):  # m = 30, 210, 2310, 30030, 510510
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    
    if m > 50000:
        # For large m, sample random pairs instead of all pairs
        np.random.seed(42)
        num_samples = min(2000000, n * (n - 1) // 2)
        sum_d2 = 0.0
        sum_dt2 = 0.0
        inv_cache = {r: mod_inverse(r, m) for r in resids}
        resid_arr = np.array(resids)
        
        for _ in range(num_samples):
            i, j = np.random.randint(0, n, size=2)
            while i == j:
                j = np.random.randint(0, n)
            r, s = resids[i], resids[j]
            d = circular_distance(r, s, m)
            dt = circular_distance(inv_cache[r], inv_cache[s], m)
            sum_d2 += d * d
            sum_dt2 += dt * dt
        
        ratio = sum_dt2 / sum_d2
        print(f"m={m:>8d}  phi(m)={n:>6d}  pairs_sampled={num_samples:>10d}  "
              f"E[d_tau^2]/E[d^2] = {ratio:.10f}  "
              f"rel_err from 2/3 = {(ratio - 2/3)/(2/3):+.6e}")
    else:
        # Exact computation over ALL pairs
        inv_cache = {r: mod_inverse(r, m) for r in resids}
        
        sum_d2 = 0
        sum_dt2 = 0
        count = 0
        
        for i in range(n):
            for j in range(i + 1, n):
                r, s = resids[i], resids[j]
                d = circular_distance(r, s, m)
                dt = circular_distance(inv_cache[r], inv_cache[s], m)
                sum_d2 += d * d
                sum_dt2 += dt * dt
                count += 1
        
        ratio = sum_dt2 / sum_d2
        print(f"m={m:>8d}  phi(m)={n:>6d}  pairs={count:>10d}  "
              f"E[d_tau^2]/E[d^2] = {ratio:.10f}  "
              f"rel_err from 2/3 = {(ratio - 2/3)/(2/3):+.6e}")

# ============================================================
# PART B: DECOMPOSE THE COMMUTATOR NORM
# ============================================================
print()
print("=" * 70)
print("PART B: Commutator ||[D,tau]||_F^2 decomposition")
print("||[D,tau]||_F^2 = sum_{r,s} (D(r,s) - D(tau(r),tau(s)))^2")
print("(since [D,tau] antisymmetric, ||[D,tau]||_F^2 = 2*sum_{r<s}(...)^2)")
print("=" * 70)

for k in range(3, 7):  # m = 30, 210, 2310, 30030
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    inv_cache = {r: mod_inverse(r, m) for r in resids}
    idx = {r: i for i, r in enumerate(resids)}
    
    # Build D and compute ||[D,tau]||_F^2 directly from distances
    # [D,tau]_{r,s} = sum_t D(r,t)*delta(tau(t),s) - delta(tau(r),t)*D(t,s)
    #               = D(r, tau(s)) - D(tau(r), s)
    # Wait -- tau is a permutation matrix. (tau)_{i,j} = 1 if j = tau(i).
    # (D*tau)_{r,s} = D(r, tau^{-1}(s)) = D(r, tau(s))  [since tau = tau^{-1}]
    # (tau*D)_{r,s} = D(tau(r), s)  [permuting rows]
    # So [D,tau]_{r,s} = D(r, tau(s)) - D(tau(r), s)
    #                   = d(r, tau(s)) - d(tau(r), s)
    # where d is circular distance
    
    sum_comm_sq = 0
    sum_d_sq = 0  # sum of D(r,s)^2 = ||D||_F^2
    
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            d_r_ts = circular_distance(r, ts, m)
            d_tr_s = circular_distance(tr, s, m)
            comm_entry = d_r_ts - d_tr_s
            sum_comm_sq += comm_entry * comm_entry
            d_rs = circular_distance(r, s, m)
            sum_d_sq += d_rs * d_rs
    
    frob_comm = np.sqrt(sum_comm_sq)
    frob_D = np.sqrt(sum_d_sq)
    
    # What is ||[D,tau]||_F / ||D||_F ?
    ratio_frob = frob_comm / frob_D
    
    print(f"m={m:>8d}  ||[D,tau]||_F = {frob_comm:.4f}  ||D||_F = {frob_D:.4f}  "
          f"ratio = {ratio_frob:.10f}")

# ============================================================
# PART C: THE KEY TEST - What is ||[D,tau]||_F^2 in terms of distances?
# ============================================================
print()
print("=" * 70)
print("PART C: Algebraic identity for ||[D,tau]||_F^2")
print()
print("||[D,tau]||_F^2 = sum_{r,s} [d(r,tau(s)) - d(tau(r),s)]^2")
print("               = 2*sum_{r,s} d(r,s)^2 - 2*sum_{r,s} d(r,tau(s))*d(tau(r),s)")
print()
print("If tau were identity: cross term = sum d(r,s)^2, so ||[D,tau]||_F = 0. Good.")
print("The cross term sum_{r,s} d(r,tau(s))*d(tau(r),s) measures alignment.")
print("=" * 70)

for k in range(3, 7):
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    inv_cache = {r: mod_inverse(r, m) for r in resids}
    
    sum_d2 = 0          # sum d(r,s)^2
    sum_dt2 = 0         # sum d(tau(r), tau(s))^2
    sum_cross = 0       # sum d(r, tau(s)) * d(tau(r), s)
    sum_d_tau_s_sq = 0  # sum d(r, tau(s))^2 
    sum_comm_sq_direct = 0
    
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            
            d_rs = circular_distance(r, s, m)
            d_tr_ts = circular_distance(tr, ts, m)
            d_r_ts = circular_distance(r, ts, m)
            d_tr_s = circular_distance(tr, s, m)
            
            sum_d2 += d_rs * d_rs
            sum_dt2 += d_tr_ts * d_tr_ts
            sum_cross += d_r_ts * d_tr_s
            sum_d_tau_s_sq += d_r_ts * d_r_ts
            sum_comm_sq_direct += (d_r_ts - d_tr_s) ** 2
    
    # ||[D,tau]||_F^2 = sum (d(r,tau(s)) - d(tau(r),s))^2
    #                 = sum d(r,tau(s))^2 + sum d(tau(r),s)^2 - 2*sum_cross
    # Note: sum d(r,tau(s))^2 = sum d(tau(r),s)^2 = sum_d2 (just reindexing)
    # So ||[D,tau]||_F^2 = 2*sum_d2 - 2*sum_cross
    
    alignment = sum_cross / sum_d2  # 1 means perfectly aligned, 0 means orthogonal
    predicted_comm_sq = 2 * sum_d2 - 2 * sum_cross
    
    print(f"\nm = {m}")
    print(f"  sum d(r,s)^2     = {sum_d2}")
    print(f"  sum d(tau(r),tau(s))^2 = {sum_dt2}  (should = sum_d2: {sum_dt2 == sum_d2})")
    print(f"  sum d(r,tau(s))^2     = {sum_d_tau_s_sq}  (should = sum_d2: {sum_d_tau_s_sq == sum_d2})")
    print(f"  sum_cross        = {sum_cross}")
    print(f"  alignment ratio  = sum_cross / sum_d2 = {alignment:.10f}")
    print(f"  ||[D,tau]||_F^2  = {sum_comm_sq_direct}  predicted: {predicted_comm_sq}  match: {sum_comm_sq_direct == predicted_comm_sq}")
    print(f"  ||[D,tau]||_F^2 / (2*sum_d2) = {sum_comm_sq_direct / (2 * sum_d2):.10f}  (= 1 - alignment)")

# ============================================================
# PART D: THE ACTUAL RATIO ||[D,tau]||_F / Perron
# ============================================================
print()
print("=" * 70)
print("PART D: Reconstruct ||[D,tau]||_F / Perron from distance statistics")
print()
print("We need: ||[D,tau]||_F / lambda_Perron")
print("We have: ||[D,tau]||_F^2 = 2*(1 - alignment)*||D||_F^2")
print("Question: what is ||D||_F / lambda_Perron ?")
print("=" * 70)

for k in range(3, 7):
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    inv_cache = {r: mod_inverse(r, m) for r in resids}
    
    # Build actual distance matrix to get Perron eigenvalue
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            D[i, j] = circular_distance(resids[i], resids[j], m)
    
    # Get even/odd blocks via palindromic decomposition
    half = []
    partner = {}
    for r in resids:
        if r < m - r:
            half.append(r)
            partner[r] = m - r
    
    idx_map = {r: i for i, r in enumerate(resids)}
    nh = len(half)
    D_even = np.zeros((nh, nh))
    D_odd = np.zeros((nh, nh))
    for i, r in enumerate(half):
        mr = partner[r]
        ir, imr = idx_map[r], idx_map[mr]
        for j, s in enumerate(half):
            ms = partner[s]
            js, jms = idx_map[s], idx_map[ms]
            D_even[i, j] = D[ir, js] + D[ir, jms]
            D_odd[i, j] = D[ir, js] - D[ir, jms]
    
    eig_even = np.max(np.linalg.eigvalsh(D_even))
    eig_odd_min = np.min(np.linalg.eigvalsh(D_odd))
    perron = eig_even
    
    # Build permutation matrix for tau
    P = np.zeros((n, n))
    for i, r in enumerate(resids):
        j = idx_map[inv_cache[r]]
        P[i, j] = 1.0
    
    comm = D @ P - P @ D
    frob_comm = np.linalg.norm(comm, 'fro')
    frob_D = np.linalg.norm(D, 'fro')
    
    ratio_target = frob_comm / perron
    ratio_D_perron = frob_D / perron
    
    # The key decomposition:
    # ||[D,tau]||_F / Perron = sqrt(2*(1-alignment)) * (||D||_F / Perron)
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
    
    alignment = sum_cross / sum_d2
    
    print(f"\nm = {m}, n = {n}")
    print(f"  Perron eigenvalue     = {perron:.6f}")
    print(f"  ||D||_F               = {frob_D:.6f}")
    print(f"  ||D||_F / Perron      = {ratio_D_perron:.10f}")
    print(f"  alignment             = {alignment:.10f}")
    print(f"  sqrt(2*(1-alignment)) = {np.sqrt(2*(1-alignment)):.10f}")
    print(f"  ||[D,tau]||_F / Perron= {ratio_target:.10f}")
    print(f"  reconstructed         = {np.sqrt(2*(1-alignment)) * ratio_D_perron:.10f}")
    print(f"  target sqrt(2/3)      = {TARGET:.10f}")
    print(f"  rel error             = {(ratio_target - TARGET)/TARGET:+.6e}")

# ============================================================
# PART E: ISOLATE EACH FACTOR'S CONVERGENCE
# ============================================================
print()
print("=" * 70)
print("PART E: Factor convergence analysis")
print("||[D,tau]||_F / Perron = sqrt(2*(1-A)) * (||D||_F / Perron)")
print("Which factor gives the 2/3? Both? One?")
print("=" * 70)

alignments = []
d_perron_ratios = []
targets = []

for k in range(3, 7):
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    inv_cache = {r: mod_inverse(r, m) for r in resids}
    idx_map = {r: i for i, r in enumerate(resids)}
    
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            D[i, j] = circular_distance(resids[i], resids[j], m)
    
    half = [r for r in resids if r < m - r]
    partner = {r: m - r for r in half}
    nh = len(half)
    D_even = np.zeros((nh, nh))
    for i, r in enumerate(half):
        mr = partner[r]
        ir, imr = idx_map[r], idx_map[mr]
        for j, s in enumerate(half):
            ms = partner[s]
            js, jms = idx_map[s], idx_map[ms]
            D_even[i, j] = D[ir, js] + D[ir, jms]
    
    perron = np.max(np.linalg.eigvalsh(D_even))
    frob_D = np.linalg.norm(D, 'fro')
    
    sum_d2 = np.sum(D * D)
    sum_cross = 0
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            sum_cross += circular_distance(r, ts, m) * circular_distance(tr, s, m)
    
    alignment = sum_cross / sum_d2
    ratio_D_perron = frob_D / perron
    
    alignments.append(alignment)
    d_perron_ratios.append(ratio_D_perron)
    targets.append(np.sqrt(2*(1-alignment)) * ratio_D_perron)
    
    print(f"m={m:>8d}  alignment={alignment:.10f}  "
          f"||D||_F/Perron={ratio_D_perron:.10f}  "
          f"product={np.sqrt(2*(1-alignment))*ratio_D_perron:.10f}")

print()
print("FACTOR DECOMPOSITION OF sqrt(2/3):")
print(f"  sqrt(2/3) = {TARGET:.10f}")
print()
print("  If alignment -> A_inf and ||D||_F/Perron -> R_inf, then:")
print(f"  sqrt(2*(1-A_inf)) * R_inf = sqrt(2/3)")
print()
for i, k in enumerate(range(3, 7)):
    m = primorial(k)
    A = alignments[i]
    R = d_perron_ratios[i]
    print(f"  m={m:>8d}: sqrt(2*(1-A))={np.sqrt(2*(1-A)):.10f}  "
          f"R={R:.10f}  product={np.sqrt(2*(1-A))*R:.10f}")

# ============================================================
# PART F: PURE DISTANCE RATIO TEST (no matrices at all)
# ============================================================
print()
print("=" * 70)
print("PART F: Pure distance ratio - Claude's analytical conjecture")
print()
print("Define: for each ordered pair (r,s) with r != s, both in (Z/mZ)*:")
print("  original distance d(r,s)")  
print("  scrambled distance d(tau(r), tau(s))")
print("Conjecture: E[d_scrambled^2] / E[d_original^2] -> 2/3")
print("(This would be sufficient IF ||[D,tau]||_F related simply to this)")
print("=" * 70)

for k in range(3, 8):
    m = primorial(k)
    resids = coprime_residues(m)
    n = len(resids)
    inv_cache = {r: mod_inverse(r, m) for r in resids}
    
    t0 = time.time()
    
    if n > 10000:
        # Sample
        np.random.seed(42)
        num_samples = 2000000
        sum_d2_orig = 0
        sum_d2_scram = 0
        resid_arr = np.array(resids)
        
        for batch_start in range(0, num_samples, 100000):
            batch_size = min(100000, num_samples - batch_start)
            ri = np.random.randint(0, n, batch_size)
            si = np.random.randint(0, n, batch_size)
            mask = ri != si
            ri, si = ri[mask], si[mask]
            
            for idx in range(len(ri)):
                r, s = resids[ri[idx]], resids[si[idx]]
                d_orig = circular_distance(r, s, m)
                d_scram = circular_distance(inv_cache[r], inv_cache[s], m)
                sum_d2_orig += d_orig * d_orig
                sum_d2_scram += d_scram * d_scram
        
        ratio = sum_d2_scram / sum_d2_orig
    else:
        sum_d2_orig = 0
        sum_d2_scram = 0
        for i in range(n):
            r = resids[i]
            tr = inv_cache[r]
            for j in range(i+1, n):
                s = resids[j]
                ts = inv_cache[s]
                d_orig = circular_distance(r, s, m)
                d_scram = circular_distance(tr, ts, m)
                sum_d2_orig += d_orig * d_orig
                sum_d2_scram += d_scram * d_scram
        ratio = sum_d2_scram / sum_d2_orig
    
    elapsed = time.time() - t0
    print(f"m={m:>8d}  phi(m)={n:>6d}  E[d_scram^2]/E[d_orig^2] = {ratio:.10f}  "
          f"rel_err from 2/3 = {(ratio - 2/3)/(2/3):+.6e}  ({elapsed:.1f}s)")

# ============================================================
# FINAL VERDICT
# ============================================================
print()
print("=" * 70)
print("FINAL VERDICT")
print("=" * 70)
print()
print(f"Target: sqrt(2/3) = {TARGET:.10f}")
print()
print("The coupling constant sqrt(2/3) is PROVED if:")
print("  (1) E[d(tau(r),tau(s))^2] / E[d(r,s)^2] -> some limit L")
print("  (2) The alignment ratio A -> some limit A_inf")
print("  (3) ||D||_F / Perron -> some limit R_inf")
print("  (4) sqrt(2*(1-A_inf)) * R_inf = sqrt(2/3)")
print()
print("OR more directly, if the distance ratio is EXACTLY 1")
print("(tau preserves sum of squared distances => it's an isometry in L2)")
print("then the coupling constant comes entirely from the alignment factor")
print("and ||D||_F/Perron ratio.")
