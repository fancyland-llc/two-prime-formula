"""
spectral_fracture_30030.py — The spectral shadow of the hierarchy break

Two orthogonal measurements on the same object:

MEASUREMENT 1 (NUMBER DOMAIN): Does D_odd(30030) have an anomalous
near-zero eigenvalue that D_even(30030) does not? If yes, the 3-adic
fracture (v_3 = 947 vs 946) has a spectral shadow.

MEASUREMENT 2 (FREQUENCY DOMAIN): Take the sorted eigenvalue spectra
of both blocks. FFT them. If the unpaired mod-9 pivot diffracts the
spectrum, the power spectra of D_even and D_odd will differ at a
specific frequency — the spectral fingerprint of the fracture.

m = 30030 = 2*3*5*7*11*13
phi(30030) = 5760
Block size: 2880 x 2880

KEY OPTIMIZATION: Build blocks directly without the full 5760x5760 matrix.
D_even[i,j] = D_diff(a_i, a_j) + D_sum(a_i, a_j)
D_odd[i,j]  = D_diff(a_i, a_j) - D_sum(a_i, a_j)
where D_diff = min(|a-b|, m-|a-b|), D_sum = min(a+b, m-(a+b))
and (a_i, m - a_i) are the palindromic pairs with a_i < m - a_i.
"""

import numpy as np
from math import gcd
import time
import json

m = 30030
print(f"m = {m} = 2 * 3 * 5 * 7 * 11 * 13")
print(f"=" * 80)

# ============================================================
# Stage 1: Coprime residues and palindromic pairs
# ============================================================
t0 = time.time()
print("Stage 1: Building coprime residues...")

coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
phi_m = len(coprimes)
print(f"  phi({m}) = {phi_m}")
assert phi_m == 5760, f"Expected 5760, got {phi_m}"

# Palindromic pairs: {a, m-a} with a < m-a (i.e., a < m/2)
pairs = []
for a in coprimes:
    if a < m - a:
        pairs.append(a)

half = len(pairs)
print(f"  Palindromic pairs: {half}")
assert half == 2880, f"Expected 2880, got {half}"

# Convert to numpy array for vectorized computation
reps = np.array(pairs, dtype=np.int64)  # the "small" representative of each pair
print(f"  Stage 1 done in {time.time()-t0:.2f}s")

# ============================================================
# Stage 2: Build D_even and D_odd directly (2880 x 2880)
# ============================================================
t1 = time.time()
print("\nStage 2: Building 2880x2880 blocks...")

# Vectorized pairwise computation
# For representatives a_i, a_j:
# D_diff(a_i, a_j) = min(|a_i - a_j| mod m, m - |a_i - a_j| mod m)
# D_sum(a_i, a_j) = min((a_i + a_j) mod m, m - (a_i + a_j) mod m)

# Use broadcasting: shape (2880, 2880)
# Compute in chunks to manage memory
CHUNK = 360  # Process 360 rows at a time to keep memory reasonable
n = half

D_even = np.empty((n, n), dtype=np.int32)
D_odd = np.empty((n, n), dtype=np.int32)

for i_start in range(0, n, CHUNK):
    i_end = min(i_start + CHUNK, n)
    ai = reps[i_start:i_end, None]  # shape (chunk, 1)
    aj = reps[None, :]               # shape (1, 2880)

    # Difference distance
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)

    # Sum distance
    s = ai + aj
    # min(s mod m, m - s mod m)  -- but s < 2m always since a < m/2
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)

    D_even[i_start:i_end, :] = d_diff + d_sum
    D_odd[i_start:i_end, :]  = d_diff - d_sum

    if (i_start // CHUNK) % 2 == 0:
        pct = 100 * i_end / n
        print(f"  Built rows {i_start}-{i_end} / {n} ({pct:.0f}%)")

# Verify symmetry
assert np.allclose(D_even, D_even.T), "D_even not symmetric!"
assert np.allclose(D_odd, D_odd.T), "D_odd not symmetric!"
print(f"  Both blocks symmetric: PASS")

# Quick sanity: diagonal should be zero for D_even (d_diff=0, d_sum=min(2a, m-2a))
# Actually no: D_even[i,i] = 0 + min(2*a_i, m - 2*a_i) which is NOT zero.
# D_odd[i,i] = 0 - min(2*a_i, m - 2*a_i) which is negative.
# Diagonal is NOT zero for the blocks — this is correct, the transformation
# mixes the original zero-diagonal structure.

print(f"  D_even: min={D_even.min()}, max={D_even.max()}, dtype={D_even.dtype}")
print(f"  D_odd:  min={D_odd.min()}, max={D_odd.max()}, dtype={D_odd.dtype}")
print(f"  Stage 2 done in {time.time()-t1:.2f}s")

# ============================================================
# Stage 3: MEASUREMENT 1 — Eigenvalues (number domain)
# ============================================================
t2 = time.time()
print(f"\n{'='*80}")
print("Stage 3: MEASUREMENT 1 — Eigenvalue computation")
print(f"{'='*80}")

print("  Computing eigenvalues of D_even (2880x2880)...")
evals_even = np.linalg.eigvalsh(D_even.astype(np.float64))

print("  Computing eigenvalues of D_odd (2880x2880)...")
evals_odd = np.linalg.eigvalsh(D_odd.astype(np.float64))

print(f"  Eigenvalue computation done in {time.time()-t2:.2f}s")

# Sort by value (eigvalsh returns sorted ascending)
# Also get absolute values sorted
abs_even = np.sort(np.abs(evals_even))
abs_odd = np.sort(np.abs(evals_odd))

print(f"\n  --- NEAR-ZERO EIGENVALUE TEST ---")
print(f"  Smallest 10 |eigenvalues| of D_even:")
for i in range(10):
    print(f"    [{i}] {abs_even[i]:.6f}")

print(f"\n  Smallest 10 |eigenvalues| of D_odd:")
for i in range(10):
    print(f"    [{i}] {abs_odd[i]:.6f}")

print(f"\n  CRITICAL COMPARISON:")
print(f"  min|eval(D_even)| = {abs_even[0]:.10f}")
print(f"  min|eval(D_odd)|  = {abs_odd[0]:.10f}")
if abs_even[0] > 1e-10:
    print(f"  Ratio odd/even    = {abs_odd[0]/abs_even[0]:.10f}")
else:
    print(f"  D_even has a zero eigenvalue")

# Check how many eigenvalues are "near zero" (within 1% of max eigenvalue)
max_scale = max(np.max(np.abs(evals_even)), np.max(np.abs(evals_odd)))
threshold = 0.001 * max_scale  # 0.1% of spectral radius
n_near_zero_even = np.sum(np.abs(evals_even) < threshold)
n_near_zero_odd = np.sum(np.abs(evals_odd) < threshold)
print(f"\n  Spectral radius: {max_scale:.2f}")
print(f"  Threshold (0.1% of spectral radius): {threshold:.2f}")
print(f"  Near-zero eigenvalues in D_even: {n_near_zero_even}")
print(f"  Near-zero eigenvalues in D_odd:  {n_near_zero_odd}")

# Summary statistics
print(f"\n  --- SPECTRAL SUMMARY ---")
print(f"  D_even: mean={np.mean(evals_even):.4f}, std={np.std(evals_even):.4f}")
print(f"  D_odd:  mean={np.mean(evals_odd):.4f}, std={np.std(evals_odd):.4f}")
print(f"  D_even: min={evals_even[0]:.4f}, max={evals_even[-1]:.4f}")
print(f"  D_odd:  min={evals_odd[0]:.4f}, max={evals_odd[-1]:.4f}")

# Determinant via sum of log|eigenvalues|
log_det_even = np.sum(np.log(np.abs(evals_even)))
log_det_odd = np.sum(np.log(np.abs(evals_odd)))
print(f"\n  log|det(D_even)| = {log_det_even:.6f}")
print(f"  log|det(D_odd)|  = {log_det_odd:.6f}")
print(f"  log|det ratio|   = {log_det_even - log_det_odd:.6f}")

# Sign of determinants
sign_even = np.prod(np.sign(evals_even))
sign_odd = np.prod(np.sign(evals_odd))
print(f"  sign(det(D_even)) = {sign_even:+.0f}")
print(f"  sign(det(D_odd))  = {sign_odd:+.0f}")

# ============================================================
# Stage 4: MEASUREMENT 2 — Frequency domain (FFT of spectra)
# ============================================================
t3 = time.time()
print(f"\n{'='*80}")
print("Stage 4: MEASUREMENT 2 — Frequency domain analysis")
print(f"{'='*80}")

# Sort eigenvalues (ascending)
sorted_even = np.sort(evals_even)
sorted_odd = np.sort(evals_odd)

# --- 4a: FFT of the eigenvalue sequence itself ---
# Treat sorted eigenvalues as a "signal" and look at its frequency content
fft_even = np.fft.rfft(sorted_even)
fft_odd = np.fft.rfft(sorted_odd)

power_even = np.abs(fft_even)**2
power_odd = np.abs(fft_odd)**2

# Normalize
power_even_norm = power_even / power_even[1]  # normalize to first non-DC component
power_odd_norm = power_odd / power_odd[1]

print("\n  --- FFT of sorted eigenvalue sequences ---")
print(f"  DC component (mean): even={np.abs(fft_even[0]):.2f}, odd={np.abs(fft_odd[0]):.2f}")
print(f"\n  Top 10 frequency components (power, normalized to k=1):")
print(f"  {'k':>5} {'P_even':>14} {'P_odd':>14} {'ratio odd/even':>16}")
print(f"  {'-'*55}")

for k in range(1, 21):
    pe = power_even_norm[k]
    po = power_odd_norm[k]
    ratio = po / pe if pe > 1e-15 else float('inf')
    marker = " ***" if abs(ratio - 1) > 0.1 else ""
    print(f"  {k:>5} {pe:>14.6f} {po:>14.6f} {ratio:>16.8f}{marker}")

# --- 4b: FFT of the eigenvalue SPACING sequence ---
spacing_even = np.diff(sorted_even)
spacing_odd = np.diff(sorted_odd)

fft_sp_even = np.fft.rfft(spacing_even)
fft_sp_odd = np.fft.rfft(spacing_odd)

power_sp_even = np.abs(fft_sp_even)**2
power_sp_odd = np.abs(fft_sp_odd)**2

# Normalize to total power
total_power_sp_even = np.sum(power_sp_even[1:])
total_power_sp_odd = np.sum(power_sp_odd[1:])

print(f"\n  --- FFT of eigenvalue SPACING sequences ---")
print(f"  Mean spacing: even={np.mean(spacing_even):.6f}, odd={np.mean(spacing_odd):.6f}")
print(f"  Std spacing:  even={np.std(spacing_even):.6f}, odd={np.std(spacing_odd):.6f}")

# Find dominant frequencies
peak_idx_even = np.argsort(power_sp_even[1:])[::-1][:10] + 1
peak_idx_odd = np.argsort(power_sp_odd[1:])[::-1][:10] + 1

print(f"\n  Top 10 peaks in spacing power spectrum:")
print(f"  D_even peaks at k = {peak_idx_even.tolist()}")
print(f"  D_odd  peaks at k = {peak_idx_odd.tolist()}")

# --- 4c: Spectral difference ---
# Where does the power spectrum differ most between even and odd?
# Use log ratio to find multiplicative differences
log_ratio = np.log(power_sp_odd[1:] / power_sp_even[1:] + 1e-30)
max_diff_idx = np.argmax(np.abs(log_ratio)) + 1
print(f"\n  --- SPECTRAL DIFFERENCE (spacing power spectra) ---")
print(f"  Maximum |log(P_odd/P_even)| at k = {max_diff_idx}")
print(f"  log ratio at that k: {log_ratio[max_diff_idx-1]:.6f}")
print(f"  P_odd/P_even at that k: {np.exp(log_ratio[max_diff_idx-1]):.6f}")

# Top 10 most different frequencies
diff_idx = np.argsort(np.abs(log_ratio))[::-1][:10] + 1
print(f"\n  Top 10 most different frequencies (k, log_ratio, period):")
for k in diff_idx:
    lr = log_ratio[k-1]
    period = 2880.0 / k if k > 0 else float('inf')
    print(f"    k={k:>5}, log(P_odd/P_even)={lr:>+10.4f}, period={period:.1f} eigenvalues")

# --- 4d: The 3-adic frequency ---
# If the fracture is at mod-9 resolution, look for structure at k = n/9 ≈ 320
# and k = n/3 ≈ 960
print(f"\n  --- 3-ADIC FREQUENCY MARKERS ---")
for k_target, label in [(320, "n/9"), (960, "n/3"), (2880//9, "exact n/9=320"),
                          (2880//3, "exact n/3=960"), (1, "fundamental"),
                          (2, "k=2"), (3, "k=3"), (9, "k=9"), (27, "k=27")]:
    if k_target < len(power_sp_even):
        pe = power_sp_even[k_target]
        po = power_sp_odd[k_target]
        ratio = po / pe if pe > 1e-15 else float('inf')
        lr = np.log(ratio) if ratio > 0 else float('-inf')
        print(f"    k={k_target:>5} ({label:>12}): P_even={pe:.4e}, P_odd={po:.4e}, "
              f"ratio={ratio:.6f}, log_ratio={lr:+.4f}")

print(f"\n  Stage 4 done in {time.time()-t3:.2f}s")

# ============================================================
# Stage 5: Cross-spectrum coherence
# ============================================================
print(f"\n{'='*80}")
print("Stage 5: Cross-spectrum coherence (even vs odd)")
print(f"{'='*80}")

# Coherence: |S_xy|^2 / (S_xx * S_yy)
# where S_xy is the cross-spectral density
cross = fft_sp_even[1:] * np.conj(fft_sp_odd[1:])
coherence = np.abs(cross)**2 / (power_sp_even[1:] * power_sp_odd[1:] + 1e-30)

mean_coherence = np.mean(coherence)
print(f"  Mean coherence: {mean_coherence:.6f}")
print(f"  (1.0 = perfectly correlated, 0.0 = uncorrelated)")

# Where does coherence drop?
low_coh_idx = np.argsort(coherence)[:10] + 1
print(f"\n  Lowest coherence frequencies (most decoupled):")
for k in low_coh_idx:
    period = 2880.0 / k if k > 0 else float('inf')
    print(f"    k={k:>5}, coherence={coherence[k-1]:.8f}, period={period:.1f}")

# ============================================================
# Stage 6: The eigenvalue ratio array (Gemini's test)
# ============================================================
print(f"\n{'='*80}")
print("Stage 6: Eigenvalue ratio array (sorted spectra)")
print(f"{'='*80}")

# Pair up sorted eigenvalues and compute ratios
# Both are sorted ascending by eigvalsh
ratios = sorted_even / (sorted_odd + 1e-30 * np.sign(sorted_odd))

# Filter out ratios where denominator is ~0
valid = np.abs(sorted_odd) > 1.0  # only where |eigenvalue| > 1
valid_ratios = ratios[valid]

print(f"  Valid ratios (|eval_odd| > 1): {len(valid_ratios)}")
print(f"  Mean ratio: {np.mean(valid_ratios):.8f}")
print(f"  Std ratio:  {np.std(valid_ratios):.8f}")
print(f"  Min ratio:  {np.min(valid_ratios):.8f}")
print(f"  Max ratio:  {np.max(valid_ratios):.8f}")
print(f"  Median:     {np.median(valid_ratios):.8f}")

# Is the ratio array structured? FFT it.
fft_ratios = np.fft.rfft(valid_ratios - np.mean(valid_ratios))
power_ratios = np.abs(fft_ratios)**2

# Top peaks
peak_ratio_idx = np.argsort(power_ratios[1:])[::-1][:10] + 1
print(f"\n  Top 10 frequency peaks in ratio array:")
for k in peak_ratio_idx:
    period = len(valid_ratios) / k
    print(f"    k={k:>5}, power={power_ratios[k]:.4e}, period={period:.1f}")

# ============================================================
# Final summary
# ============================================================
print(f"\n{'='*80}")
print("FINAL SUMMARY")
print(f"{'='*80}")

print(f"\nMEASUREMENT 1 (Number domain):")
print(f"  min|eval(D_even)| = {abs_even[0]:.10f}")
print(f"  min|eval(D_odd)|  = {abs_odd[0]:.10f}")
if abs_even[0] > 1e-10 and abs_odd[0] > 1e-10:
    r = abs_odd[0] / abs_even[0]
    print(f"  Ratio = {r:.10f}")
    if r < 0.5:
        print(f"  ==> D_odd has anomalously small eigenvalue: SPECTRAL SHADOW DETECTED")
    elif r > 2.0:
        print(f"  ==> D_odd is spectrally STIFFER (unexpected)")
    else:
        print(f"  ==> Eigenvalue magnitudes comparable: NO spectral shadow")

print(f"\nMEASUREMENT 2 (Frequency domain):")
print(f"  Mean spacing coherence: {mean_coherence:.6f}")
if mean_coherence > 0.99:
    print(f"  ==> Spectra nearly identical in frequency domain: NO diffraction")
elif mean_coherence < 0.9:
    print(f"  ==> Significant spectral decoupling detected")
    print(f"  ==> Lowest coherence at k={low_coh_idx[0]} (period {2880.0/low_coh_idx[0]:.1f})")
else:
    print(f"  ==> Mild spectral difference")

total_time = time.time() - t0
print(f"\nTotal runtime: {total_time:.1f}s")
print("Done.")
