"""
RESTRICTED ALIGNMENT: What is A for non-self-inverse pairs alone?

If A_restricted(non-SI) → 3/4 faster than A_total,
then self-inverse elements ARE the dominant mechanism.
If A_restricted still has excess, the mechanism is deeper.
"""
import numpy as np
from math import gcd

PRIMES = [2, 3, 5, 7, 11, 13, 17]

def primorial(k):
    m = 1
    for i in range(k):
        m *= PRIMES[i]
    return m

def circular_distance(r, s, m):
    d = abs(r - s)
    return min(d, m - d)

print("=" * 80)
print("RESTRICTED ALIGNMENT: Self-inverse vs non-self-inverse")
print("=" * 80)
print()

for k in range(3, 7):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    inv_cache = {r: pow(r, -1, m) for r in resids}
    si_set = {r for r in resids if inv_cache[r] == r}
    
    # Compute alignment restricted to 4 subsets
    sums = {'bb': [0,0], 'bn': [0,0], 'nb': [0,0], 'nn': [0,0]}
    # bb = both SI, bn = r SI s not, nb = r not s SI, nn = neither
    
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        r_si = r in si_set
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            s_si = s in si_set
            
            d2 = circular_distance(r, s, m)**2
            cross = circular_distance(r, ts, m) * circular_distance(tr, s, m)
            
            if r_si and s_si:
                sums['bb'][0] += cross; sums['bb'][1] += d2
            elif r_si:
                sums['bn'][0] += cross; sums['bn'][1] += d2
            elif s_si:
                sums['nb'][0] += cross; sums['nb'][1] += d2
            else:
                sums['nn'][0] += cross; sums['nn'][1] += d2
    
    n_si = len(si_set)
    total_cross = sum(v[0] for v in sums.values())
    total_d2 = sum(v[1] for v in sums.values())
    A_total = total_cross / total_d2
    
    print(f"m = {m}, φ(m) = {n}, n_SI = {n_si}")
    print(f"  A_total = {A_total:.12f}   excess = {A_total - 0.75:+.6e}")
    
    for label, (c, d) in sorted(sums.items()):
        if d > 0:
            a_restricted = c / d
            pair_frac = d / total_d2
            desc = {'bb': 'both-SI', 'bn': 'r=SI,s≠SI', 'nb': 'r≠SI,s=SI', 'nn': 'neither'}[label]
            print(f"  A({desc:12s}) = {a_restricted:.12f}   "
                  f"excess = {a_restricted - 0.75:+.6e}   "
                  f"weight = {pair_frac:.6f}")
    
    # The key: alignment of ONLY non-SI pairs
    if sums['nn'][1] > 0:
        A_nn = sums['nn'][0] / sums['nn'][1]
        A_mixed = (sums['bn'][0] + sums['nb'][0]) / (sums['bn'][1] + sums['nb'][1]) if (sums['bn'][1] + sums['nb'][1]) > 0 else 0
        print(f"  --- ")
        print(f"  A(non-SI only) = {A_nn:.12f}   excess = {A_nn - 0.75:+.6e}")
        print(f"  A(mixed)       = {A_mixed:.12f}   excess = {A_mixed - 0.75:+.6e}")
        print(f"  A(both-SI)     = {sums['bb'][0]/sums['bb'][1]:.12f}   excess = {sums['bb'][0]/sums['bb'][1] - 0.75:+.6e}")
    print()

# ============================================================
# KEY SCALING TEST
# ============================================================
print("=" * 80)
print("SCALING: excess(non-SI) vs excess(total) vs excess(mixed)")
print("=" * 80)
print()

results = []
for k in range(3, 7):
    m = primorial(k)
    resids = [r for r in range(1, m) if gcd(r, m) == 1]
    n = len(resids)
    inv_cache = {r: pow(r, -1, m) for r in resids}
    si_set = {r for r in resids if inv_cache[r] == r}
    n_si = len(si_set)
    
    sums = {'bb': [0,0], 'bn': [0,0], 'nb': [0,0], 'nn': [0,0]}
    for i in range(n):
        r = resids[i]
        tr = inv_cache[r]
        r_si = r in si_set
        for j in range(n):
            s = resids[j]
            ts = inv_cache[s]
            s_si = s in si_set
            d2 = circular_distance(r, s, m)**2
            cross = circular_distance(r, ts, m) * circular_distance(tr, s, m)
            if r_si and s_si: sums['bb'][0] += cross; sums['bb'][1] += d2
            elif r_si: sums['bn'][0] += cross; sums['bn'][1] += d2
            elif s_si: sums['nb'][0] += cross; sums['nb'][1] += d2
            else: sums['nn'][0] += cross; sums['nn'][1] += d2
    
    total_d2 = sum(v[1] for v in sums.values())
    total_cross = sum(v[0] for v in sums.values())
    
    A_total = total_cross / total_d2
    A_nn = sums['nn'][0] / sums['nn'][1]
    frac = n_si / n
    
    results.append((m, n, n_si, A_total - 0.75, A_nn - 0.75, frac))

print(f"{'m':>8s}  {'excess_total':>14s}  {'excess_nonSI':>14s}  "
      f"{'ratio':>10s}  {'frac_SI':>10s}")
for m, n, n_si, exc_tot, exc_nn, frac in results:
    print(f"{m:>8d}  {exc_tot:>+14.6e}  {exc_nn:>+14.6e}  "
          f"{exc_tot/exc_nn:>10.4f}  {frac:>10.6f}")

print()
print("Non-SI excess × φ(m):")
for m, n, n_si, exc_tot, exc_nn, frac in results:
    print(f"  m={m:>8d}  excess_nn·φ = {exc_nn * n:.8f}")

print()
print("Non-SI excess × φ(m)²:")
for m, n, n_si, exc_tot, exc_nn, frac in results:
    print(f"  m={m:>8d}  excess_nn·φ² = {exc_nn * n**2:.4f}")

print()
print("Non-SI excess × n_SI:")  
for m, n, n_si, exc_tot, exc_nn, frac in results:
    print(f"  m={m:>8d}  excess_nn·n_SI = {exc_nn * n_si:.8f}")

# Try: excess_nn ∝ 1/p_k (the last prime added)
print()
print("Excess ratios between levels:")
for i in range(1, len(results)):
    m, n, n_si, exc_tot, exc_nn, _ = results[i]
    m0, n0, _, exc_tot0, exc_nn0, _ = results[i-1]
    p_new = PRIMES[i+2]
    print(f"  m={m0}→{m}  p={p_new}  "
          f"total_ratio={exc_tot/exc_tot0:.4f}  "
          f"nn_ratio={exc_nn/exc_nn0:.4f}  "
          f"1/(p-1)={1/(p_new-1):.4f}  "
          f"2/(p(p-1))={2/(p_new*(p_new-1)):.4f}")
