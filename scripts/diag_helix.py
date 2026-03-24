"""Diagnostic: check what FFT of eigenvalue ratio actually produces."""
import numpy as np
from math import gcd

def build_blocks(m):
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    phi_m = len(coprimes)
    pairs = [a for a in coprimes if 2*a < m]
    n = len(pairs)
    reps = np.array(pairs, dtype=np.int64)
    ai = reps[:, None]
    aj = reps[None, :]
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    D_even = (d_diff + d_sum).astype(np.float64)
    D_odd  = (d_diff - d_sum).astype(np.float64)
    return D_even, D_odd, phi_m, n

for m, p_new in [(30, 5), (210, 7), (2310, 11)]:
    D_even, D_odd, phi_m, n = build_blocks(m)
    evals_even = np.linalg.eigvalsh(D_even)
    evals_odd  = np.linalg.eigvalsh(D_odd)
    
    n_neg = int(np.sum(evals_even < 0))
    neg_even = evals_even[:n_neg]
    neg_odd  = evals_odd[:n_neg]
    neg_ratio = neg_even / neg_odd
    N_neg = len(neg_ratio)
    
    centered = neg_ratio - np.mean(neg_ratio)
    fft = np.fft.rfft(centered)
    power = np.abs(fft)**2
    
    top_k = np.argsort(power[1:])[::-1][:15] + 1
    
    print(f"\nm={m} (p_new={p_new}): N_neg={N_neg}, phi={phi_m}, n={n}")
    print(f"  Top 15 peaks (k, power, period=N/k):")
    for i, k in enumerate(top_k):
        print(f"    rank {i+1}: k={k:>4}, power={power[k]:.4e}, period={N_neg/k:.2f}")
    
    # Check specific k values
    if m == 2310:
        for check_k in [4, 24, 1, 2, 10, 240]:
            if check_k < len(power):
                rank = int(np.sum(power[1:] > power[check_k])) + 1
                print(f"  k={check_k}: power={power[check_k]:.4e}, rank={rank}")
