"""
theorem_A_probe.py — Is the deficit 1/(5000*pi)?
And the geometric series argument for the asymptotic limit.
"""
import mpmath as mp
mp.dps = 50
import numpy as np
from math import gcd

def build_D_odd_integer(m):
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    pairs = [a for a in coprimes if a < m - a]
    n = len(pairs)
    reps = np.array(pairs, dtype=np.int64)
    ai = reps[:, None]
    aj = reps[None, :]
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    D_odd = (d_diff - d_sum).astype(np.int64)
    return D_odd, n, pairs

neg_sqrt2_inv = -mp.mpf(1) / mp.sqrt(2)

# Recompute the key deficits to 50 digits
print("Computing 50-digit eigenvalues...")

# m=30
D, n, _ = build_D_odd_integer(30)
evals = sorted(mp.eigsy(mp.matrix(D.tolist()), eigvals_only=True))
max_30 = evals[-1]
def_30 = max_30 - neg_sqrt2_inv

# m=210
D, n, _ = build_D_odd_integer(210)
evals = sorted(mp.eigsy(mp.matrix(D.tolist()), eigvals_only=True))
max_210 = evals[-1]
def_210 = max_210 - neg_sqrt2_inv

# m=2310
D, n, _ = build_D_odd_integer(2310)
import time
t0 = time.time()
evals = sorted(mp.eigsy(mp.matrix(D.tolist()), eigvals_only=True))
print(f"m=2310 done in {time.time()-t0:.1f}s")
max_2310 = evals[-1]
def_2310 = max_2310 - neg_sqrt2_inv

print(f"\nDeficits (50 digits):")
print(f"  m=30:   {def_30}")
print(f"  m=210:  {def_210}")
print(f"  m=2310: {def_2310}")

# ========================================================
# Is deficit = 1/(5000*pi)?
# ========================================================
print("\n" + "="*60)
print("TESTING: deficit = 1/(5000*pi)")
print("="*60)

candidate = mp.mpf(1) / (5000 * mp.pi)
print(f"  1/(5000*pi)  = {candidate}")
print(f"  deficit(2310) = {def_2310}")
print(f"  difference   = {def_2310 - candidate}")
print(f"  rel error    = {(def_2310 - candidate)/def_2310}")

# What about pi/(m * phi(m)/2)?
phi_vals = {30: 8, 210: 48, 2310: 480, 30030: 5760}
print("\n  Testing deficit = pi / (m * N) where N = phi(m)/2:")
for m_val, phi_half in [(30, 4), (210, 24), (2310, 240)]:
    if m_val == 30: d = def_30
    elif m_val == 210: d = def_210
    else: d = def_2310
    product = d * m_val * phi_half / mp.pi
    print(f"  m={m_val}: deficit * m * N / pi = {product}")

# ========================================================
# More candidate closed forms
# ========================================================
print("\n" + "="*60)
print("CANDIDATE CLOSED FORMS FOR 1/deficit")
print("="*60)

inv_def = mp.mpf(1) / def_2310
print(f"  1/deficit(2310) = {inv_def}")
print(f"  5000*pi         = {5000 * mp.pi}")
print(f"  5000*pi + 5/6*pi = {5000*mp.pi + mp.mpf(5)/6*mp.pi}")
print(f"  5005/6*pi       = {(mp.mpf(5005)/6)*mp.pi}")
print(f"  pi^2 * 1591     = {mp.pi**2 * 1591}")
print(f"  pi^2 * 1592     = {mp.pi**2 * 1592}")

# Binary search style: what rational*pi matches inv_def?
ratio_to_pi = inv_def / mp.pi
print(f"\n  1/deficit / pi = {ratio_to_pi}")
print(f"  This should be a 'nice' number if deficit involves pi")
print(f"  Nearest integers: 5000, 5001")
print(f"  5000.832... doesn't look clean")

# What about deficit = 1/(2*phi(m)^2) or similar for m=2310?
print(f"\n  phi(2310)/2 = 240")
print(f"  2*240^2 = {2*240**2}")
print(f"  deficit * 2*240^2 = {def_2310 * 2 * 240**2}")

# What about deficit = some_constant / (sum of 1/p for p|m)?
# Harmonic prime sum for 2310 = 2*3*5*7*11
harm = mp.mpf(1)/2 + mp.mpf(1)/3 + mp.mpf(1)/5 + mp.mpf(1)/7 + mp.mpf(1)/11
print(f"\n  sum(1/p for p|2310) = {harm} = {float(harm):.6f}")
print(f"  deficit / harm = {def_2310 / harm}")
print(f"  1/(deficit * harm) = {1/(def_2310 * harm)}")

# ========================================================
# GEOMETRIC SERIES ARGUMENT
# ========================================================
print("\n" + "="*60)
print("GEOMETRIC SERIES: DOES DEFICIT CONVERGE TO 0?")
print("="*60)

d1 = def_30 - def_210    # reduction from step 1
d2 = def_210 - def_2310  # reduction from step 2

# float64 for m=30030
D_30030, n_30030, _ = build_D_odd_integer(30030)
evals_30030 = np.linalg.eigvalsh(D_30030.astype(np.float64))
max_30030_f64 = np.max(evals_30030)
def_30030_f64 = max_30030_f64 - (-1.0/np.sqrt(2))

d3_f64 = float(def_2310) - def_30030_f64

print(f"  Deficit reductions (delta):")
print(f"    delta_1 (30->210):    {float(d1):.10e}")
print(f"    delta_2 (210->2310):  {float(d2):.10e}")
print(f"    delta_3 (2310->30030): ~{d3_f64:.6e}")

r1 = d1 / d2  # ratio delta_1/delta_2
r2 = float(d2) / d3_f64  # ratio delta_2/delta_3

print(f"\n  Shrinkage ratios:")
print(f"    delta_1/delta_2 = {float(r1):.2f}")
print(f"    delta_2/delta_3 ≈ {r2:.2f}")

# If the ratio is GROWING (21750 -> 4674 is shrinking actually), 
# that means convergence is slowing DOWN but each step still contributes.
# Total remaining = delta_3 * (1 + 1/r_3 + 1/(r_3*r_4) + ...)
# If r stays at ~4674: remaining = delta_3 * (1/(1 - 1/4674)) ≈ delta_3 * 1.000214

total_remaining_upper = d3_f64 * r2 / (r2 - 1) if r2 > 1 else float('inf')
print(f"\n  Upper bound on total remaining reduction:")
print(f"    If all future ratios >= {r2:.0f}:")
print(f"    remaining <= {d3_f64:.6e} * {r2:.0f}/({r2:.0f}-1) = {total_remaining_upper:.6e}")

# But wait - the ratios are DECREASING (21750 -> 4674).
# If the ratios keep decreasing, the series converges even faster.
# BUT if the ratios decrease toward 1, the series might diverge!

# Key question: do the ratios continue to decrease? If they go to 1,
# then sum delta_k could diverge and the deficit DOES go to 0.

print(f"\n  The shrinkage ratios DECREASED: {float(r1):.0f} -> {r2:.0f}")
print(f"  If they continue decreasing, two scenarios:")
print(f"    (a) Ratios -> constant > 1: deficit converges to positive limit")
print(f"    (b) Ratios -> 1: deficit converges to 0 (limit IS -1/sqrt(2))")
print(f"  We cannot distinguish (a) from (b) with only 3 ratios.")

# ========================================================
# WHAT ARE THE SHRINKAGE RATIOS?
# ========================================================
print("\n" + "="*60)
print("SHRINKAGE RATIO ANALYSIS")
print("="*60)

# The primes being added: 7, 11, 13
# r1 = 21750 (adding p=7->11)
# r2 = 4674 (adding p=11->13)
# Ratio r1/r2 = 21750/4674 = 4.654

print(f"  Primes: 7 -> 11 -> 13 -> 17")
print(f"  r1 (7->11) = {float(r1):.2f}")
print(f"  r2 (11->13) = {r2:.2f}")
print(f"  r1/r2 = {float(r1)/r2:.4f}")

# What if ratio_k ~ p_k * (p_k - 1)?  
# p=11: 11*10 = 110, p=13: 13*12 = 156
# Then r1/r2 should be ~ 110/156 = 0.705. But actual = 4.654. No.

# What if ratio_k ~ p_k^alpha?
# r1/r2 = (11/13)^alpha => 4.654 = (11/13)^alpha 
# That gives (11/13)^alpha = 4.654, alpha = ln(4.654)/ln(11/13) = 1.537/(-0.1671) = -9.2
# Negative alpha means it GROWS with p, but 21750 > 4674, so it shrinks. Contradictory.

# Actually: r1 corresponds to the step where we ADD p=11 (from m=210 to m=2310)
# r2 corresponds to adding p=13 (from m=2310 to m=30030)
# So r1 is the hardness of convergence AFTER adding p=11
# and r2 is the hardness AFTER adding p=13

# If r decreases as ~C/p_new:
# r1/r2 ≈ p_13/p_11 = 13/11 = 1.182
# But actual r1/r2 = 4.654. Not matching.

# If r scales sub-linearly (e.g., sqrt):
# r1/r2 ≈ sqrt(13/11) = 1.087. No.

# Actually, let me compute r differently. The "delta" is the eigenvalue change.
# delta_1 when adding p=7, delta_2 when adding p=11, delta_3 when adding p=13.
# Actually r1 = delta_1/delta_2, r2 = delta_2/delta_3.
# And delta corresponds to adding the prime AFTER m_current.
# m=30=2*3*5, next prime=7 -> delta_1
# m=210=2*3*5*7, next prime=11 -> delta_2
# m=2310=2*3*5*7*11, next prime=13 -> delta_3

print(f"\n  delta_1 when adding p=7:  {float(d1):.6e}")
print(f"  delta_2 when adding p=11: {float(d2):.6e}")
print(f"  delta_3 when adding p=13: ~{d3_f64:.6e}")

# What is delta / (1/p^k) for various k?
for k in range(2, 10):
    print(f"\n  Testing delta ~ 1/p^{k}:")
    print(f"    delta_1 * 7^{k} = {float(d1) * 7**k:.6e}")
    print(f"    delta_2 * 11^{k} = {float(d2) * 11**k:.6e}")
    print(f"    delta_3 * 13^{k} = {d3_f64 * 13**k:.6e}")

# ========================================================
# FINAL: Is deficit(2310) * pi rational?
# ========================================================
print("\n" + "="*60)
print("IS deficit * pi RATIONAL?")
print("="*60)

prod = def_2310 * mp.pi
print(f"  deficit(2310) * pi = {prod}")
print(f"  Close to 2/10000 = 0.0002")
print(f"  {prod} vs 0.0002")
print(f"  Difference: {prod - mp.mpf('0.0002')}")
print(f"  Relative: {(prod - mp.mpf('0.0002'))/prod}")
print(f"  NOT 1/5000 exactly.")

# Check deficit(210) * pi
prod2 = def_210 * mp.pi
print(f"\n  deficit(210) * pi = {prod2}")
print(f"  deficit(30) * pi = {def_30 * mp.pi}")

# Are these approaching 1/5000 from above?
print(f"\n  deficit*pi - 1/5000:")
print(f"    m=30:   {float(def_30 * mp.pi - mp.mpf(1)/5000):.10e}")
print(f"    m=210:  {float(def_210 * mp.pi - mp.mpf(1)/5000):.10e}")
print(f"    m=2310: {float(def_2310 * mp.pi - mp.mpf(1)/5000):.10e}")

# So if deficit*pi converges to 1/5000, then deficit -> 1/(5000*pi),
# and the limit eigenvalue would be -1/sqrt(2) + 1/(5000*pi), NOT -1/sqrt(2)!
# That would mean the limit is NOT -1/sqrt(2) but -1/sqrt(2) + 1/(5000*pi).

print("\n" + "="*60)
print("ALTERNATIVE HYPOTHESIS: limit = -1/sqrt(2) + 1/(5000*pi)")
print("="*60)

alt_limit = neg_sqrt2_inv + mp.mpf(1)/(5000*mp.pi)
print(f"  Alternative limit = {alt_limit}")
print(f"  -1/sqrt(2)        = {neg_sqrt2_inv}")
print(f"  1/(5000*pi)       = {mp.mpf(1)/(5000*mp.pi)}")

# New deficits from this alternative limit
alt_def_30 = max_30 - alt_limit
alt_def_210 = max_210 - alt_limit
alt_def_2310 = max_2310 - alt_limit

print(f"\n  Deficits from alternative limit:")
print(f"    m=30:   {alt_def_30}")
print(f"    m=210:  {alt_def_210}")
print(f"    m=2310: {alt_def_2310}")

# Are THESE converging to 0 cleanly?
print(f"\n  Ratios:")
print(f"    alt_def(30)/alt_def(210) = {alt_def_30/alt_def_210}")
print(f"    alt_def(210)/alt_def(2310) = {alt_def_210/alt_def_2310}")

# float64 version
alt_def_30030 = max_30030_f64 - float(alt_limit)
print(f"    alt_def(2310)/alt_def(30030) ≈ {float(alt_def_2310)/alt_def_30030:.2f}")

print(f"\n  If these ratios are growing consistently, deficits -> 0,")
print(f"  and the limit IS {float(alt_limit):.15f}")
