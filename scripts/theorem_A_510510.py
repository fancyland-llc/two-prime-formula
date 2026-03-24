"""
theorem_A_510510.py — The next primorial: m = 2*3*5*7*11*13*17 = 510510
D_odd(510510) is 2880 x 2880. numpy float64 can handle this.

The deficit is ~6.365e-5, so float64 (precision ~1e-16) can resolve it.
The CHANGE from m=30030 to m=510510 might be ~1e-15, which is marginal.

But let's compute d4 and see the shrinkage ratio r3 = d3/d4.
If r3 < r2 < r1, the ratios are heading toward 1 => deficit -> 0.
If r3 > r2, the ratios bounce => deficit -> positive constant.
"""
import numpy as np
from math import gcd
import time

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

sqrt2_inv = 1.0 / np.sqrt(2)

# Compute deficits at each level with float64
print("="*60)
print("DEFICITS AT EACH PRIMORIAL LEVEL (float64)")
print("="*60)

deficits = {}
max_evals = {}
primes_added = {30: 5, 210: 7, 2310: 11, 30030: 13, 510510: 17}

for m_val in [30, 210, 2310, 30030, 510510]:
    t0 = time.time()
    D, n, _ = build_D_odd_integer(m_val)
    t1 = time.time()
    print(f"\nm={m_val}: D_odd is {n}x{n}, built in {t1-t0:.1f}s")
    
    evals = np.linalg.eigvalsh(D.astype(np.float64))
    t2 = time.time()
    print(f"  Eigenvalues computed in {t2-t1:.1f}s")
    
    max_ev = np.max(evals)
    deficit = max_ev + sqrt2_inv
    
    max_evals[m_val] = max_ev
    deficits[m_val] = deficit
    
    print(f"  max eigenvalue = {max_ev:.16e}")
    print(f"  deficit from -1/sqrt(2) = {deficit:.16e}")

# Deltas
print("\n" + "="*60)
print("DEFICIT REDUCTIONS AND SHRINKAGE RATIOS")
print("="*60)

levels = [30, 210, 2310, 30030, 510510]
deltas = []
for i in range(len(levels)-1):
    m1, m2 = levels[i], levels[i+1]
    d = deficits[m1] - deficits[m2]
    p_added = primes_added[m2]
    deltas.append(d)
    print(f"  delta (m={m1} -> m={m2}, added p={p_added}): {d:.10e}")

print("\nShrinkage ratios:")
ratios = []
for i in range(len(deltas)-1):
    if deltas[i+1] != 0:
        r = deltas[i] / deltas[i+1]
        ratios.append(r)
        print(f"  r{i+1} = delta_{i+1}/delta_{i+2} = {r:.2f}")
    else:
        print(f"  r{i+1} = INF (delta_{i+2} = 0)")
        ratios.append(float('inf'))

if len(ratios) >= 2:
    print(f"\nRatio of ratios:")
    for i in range(len(ratios)-1):
        if ratios[i+1] != 0 and ratios[i+1] != float('inf'):
            print(f"  r{i+1}/r{i+2} = {ratios[i]/ratios[i+1]:.4f}")

# Prediction
print("\n" + "="*60)
print("CONVERGENCE PREDICTION")
print("="*60)

if len(ratios) >= 3 and all(r > 1 for r in ratios):
    print(f"  Shrinkage ratios: {', '.join(f'{r:.1f}' for r in ratios)}")
    if ratios[0] > ratios[1] > ratios[2]:
        print(f"  Ratios are DECREASING: convergence is accelerating")
        print(f"  If ratios -> 1: deficit -> 0, limit IS -1/sqrt(2)")
        
        # Extrapolate: if ratio decreases geometrically
        if len(ratios) >= 2:
            rr = ratios[-1] / ratios[-2]
            print(f"  Ratio-of-ratios: {ratios[-2]/ratios[-1]:.4f}")
    elif ratios[0] > ratios[1] and ratios[2] > ratios[1]:
        print(f"  Ratios BOUNCED: r1={ratios[0]:.0f} > r2={ratios[1]:.0f} < r3={ratios[2]:.0f}")
        print(f"  This suggests the series converges, deficit -> positive constant")
    else:
        print(f"  Pattern unclear")
elif len(ratios) >= 1:
    print(f"  Shrinkage ratios: {', '.join(f'{r:.1f}' for r in ratios)}")
    if any(r <= 0 for r in ratios):
        print(f"  WARNING: negative or zero ratio detected!")
        print(f"  This means the deficit is NOT monotonically decreasing at float64 precision")
        print(f"  The change is below numerical precision")

print(f"\n  Current deficit at m=510510: {deficits[510510]:.16e}")
print(f"  Current deficit at m=30030:  {deficits[30030]:.16e}")
print(f"  Change: {deficits[30030] - deficits[510510]:.6e}")

# Is the change above numerical noise?
# The matrix entries are O(m), eigenvalue O(1), so macheps * condnum matters
# For a rough estimate: condition_number * eps ~ m * 1e-16 ~ 5e-11 for m=510510
print(f"\n  Expected numerical noise floor: ~{510510 * 1e-16:.1e}")
print(f"  Observed change:                ~{abs(deficits[30030] - deficits[510510]):.1e}")
if abs(deficits[30030] - deficits[510510]) < 510510 * 1e-16:
    print(f"  WARNING: Change is BELOW noise floor! Cannot trust this delta.")
    print(f"  Need mpmath for m=510510 (2880x2880), which would be very slow.")
else:
    print(f"  Change is ABOVE noise floor. Result is meaningful.")
