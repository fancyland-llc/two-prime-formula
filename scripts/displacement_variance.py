"""
INVERSION DISPLACEMENT VARIANCE: Is the retreat at k=7 real?

Compute var(r^{-1} - r) / (m^2/12) for primorials k=3..8.
If k=8 retreats further from 1: orientability lives (in this object).
If k=8 advances toward 1: retreat at k=7 was noise.
"""
from math import gcd

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]

def primorial(k):
    m = 1
    for i in range(k): m *= PRIMES[i]
    return m

for k in range(3, 9):
    m = primorial(k)
    total_sq = 0
    total_d = 0
    count = 0
    for r in range(1, m):
        if gcd(r, m) != 1:
            continue
        r_inv = pow(r, -1, m)
        delta = r_inv - r
        if delta > m // 2:
            delta -= m
        elif delta < -(m // 2):
            delta += m
        total_sq += delta * delta
        total_d += abs(delta)
        count += 1

    var = total_sq / count
    ratio = var / (m * m / 12.0)
    mean_abs = total_d / count
    print(f"k={k}  m={m:>10d}  phi={count:>8d}  "
          f"var/m²={var/(m*m):.8f}  ratio_to_1/12={ratio:.6f}  "
          f"deficit={1-ratio:+.6f}")
