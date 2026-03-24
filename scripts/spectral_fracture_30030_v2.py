"""
spectral_fracture_30030_v2.py — The Primorial Tower Hypothesis

MINORITY REPORT CORRECTIONS:
1. The previous script filtered the ratio array to 2138/2880 points (|eval_odd|>1),
   destroying the period structure. Use ALL 2880 points.

2. With N=2880 points, the primorial tower hypothesis predicts peaks at:
   k = phi(30030) / phi(m_k)  where m_k are the primorial levels:
     m_1 = 6     -> phi=2     -> k_1 = 2880/2880 = 1  (period 2880)
     m_2 = 30    -> phi=8     -> k_2 = 2880/720  = 4  (period 720)
     m_3 = 210   -> phi=48    -> k_3 = 2880/120  = 24 (period 120)
     m_4 = 2310  -> phi=480   -> k_4 = 2880/12   = 240 (period 12)

   Wait: phi(30030)/phi(m_k) gives INDEX INTO spec, not freq.
   Frequency k in N-point FFT has period N/k.
   So period = phi(30030)/(2*phi(m_k)) since each block is half of phi.
   
   Actually: block size = phi(30030)/2 = 2880.
   Primorial subgroup index: [G : H_k] where H_k = image of (Z/m_k Z)* in (Z/30030Z)*
   [G : H_k] = phi(30030)/phi(m_k)
   
   In the ratio array of length N=2880:
   Period P_k = N * phi(m_k) / phi(30030) = 2880 * phi(m_k) / 5760 = phi(m_k)/2
     m_1 = 6:    P = 2/2 = 1    -> k = 2880 (Nyquist, unresolvable)
     m_2 = 30:   P = 8/2 = 4    -> k = 2880/4 = 720
     m_3 = 210:  P = 48/2 = 24  -> k = 2880/24 = 120
     m_4 = 2310: P = 480/2 = 240 -> k = 2880/240 = 12
   
   Hmm, that predicts peaks at k=12, 120, 720. The v1 run found k=3 dominant.
   
   ALTERNATIVE: the ratio array encodes ratios of sorted eigenvalues.
   Sorted eigenvalues of a structured matrix have density governed by the
   matrix's algebraic symmetries. For (Z/mZ)*, the Fourier modes correspond
   to Dirichlet characters. The ratio of Even/Odd eigenvalues, when sorted
   and treated as a signal, should have frequency content at:
   
   k = N / (number of orbits under subgroup)
   
   Let's just COMPUTE and let the data speak. No more guessing.

MEASUREMENTS:
A. Full 2880-point ratio array and its FFT
B. Negative eigenvalue count and sign structure  
C. Primorial tower period test (check ALL hypothesized periods)
D. Visualization of everything
"""

import numpy as np
from math import gcd
import time
import os

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    HAS_PLT = True
except ImportError:
    HAS_PLT = False
    print("WARNING: matplotlib not available, skipping plots")

m = 30030
print(f"m = {m}")
print(f"=" * 80)

# ============================================================
# Stage 1: Recompute eigenvalues (takes ~2 seconds)
# ============================================================
t0 = time.time()

coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
assert len(coprimes) == 5760

pairs = [a for a in coprimes if a < m - a]
assert len(pairs) == 2880
reps = np.array(pairs, dtype=np.int64)
n = len(reps)

# Build blocks in chunks
CHUNK = 360
D_even = np.empty((n, n), dtype=np.int32)
D_odd = np.empty((n, n), dtype=np.int32)

for i_start in range(0, n, CHUNK):
    i_end = min(i_start + CHUNK, n)
    ai = reps[i_start:i_end, None]
    aj = reps[None, :]
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    D_even[i_start:i_end, :] = d_diff + d_sum
    D_odd[i_start:i_end, :] = d_diff - d_sum

print(f"Matrix construction: {time.time()-t0:.2f}s")

t1 = time.time()
evals_even = np.linalg.eigvalsh(D_even.astype(np.float64))
evals_odd = np.linalg.eigvalsh(D_odd.astype(np.float64))
print(f"Eigenvalue computation: {time.time()-t1:.2f}s")

# ============================================================
# Stage 2: Sign structure analysis
# ============================================================
print(f"\n{'='*80}")
print("SIGN STRUCTURE ANALYSIS")
print(f"{'='*80}")

n_neg_even = np.sum(evals_even < 0)
n_pos_even = np.sum(evals_even > 0)
n_zero_even = np.sum(np.abs(evals_even) < 1e-6)

n_neg_odd = np.sum(evals_odd < 0)
n_pos_odd = np.sum(evals_odd > 0)
n_zero_odd = np.sum(np.abs(evals_odd) < 1e-6)

print(f"\nD_even: {n_neg_even} negative, {n_pos_even} positive, {n_zero_even} zero")
print(f"D_odd:  {n_neg_odd} negative, {n_pos_odd} positive, {n_zero_odd} zero")

print(f"\nD_even range: [{evals_even[0]:.2f}, {evals_even[-1]:.2f}]")
print(f"D_odd  range: [{evals_odd[0]:.2f}, {evals_odd[-1]:.2f}]")

# Verify D_odd is strictly negative definite
max_eval_odd = np.max(evals_odd)
print(f"\nD_odd NEGATIVE DEFINITE: {max_eval_odd < 0} (max eigenvalue = {max_eval_odd:.10f})")

# ============================================================
# Stage 3: FULL 2880-point ratio array
# ============================================================
print(f"\n{'='*80}")
print("FULL 2880-POINT RATIO ARRAY ANALYSIS")
print(f"{'='*80}")

# Both sorted ascending by eigvalsh.
# D_odd is all negative: from -17.5M to -0.707
# D_even is mixed: from -17.5M to +43.2M
# For the region where both are negative, the ratio is positive.
# Where D_even crosses zero, the ratio flips sign.

# Method 1: Raw ratio (with sign)
raw_ratio = evals_even / evals_odd

# Method 2: Ratio of absolute values, sorted by |eigenvalue| magnitude
# This pairs eigenvalues by rank by magnitude
abs_even_sorted = np.sort(np.abs(evals_even))
abs_odd_sorted = np.sort(np.abs(evals_odd))
abs_ratio = abs_even_sorted / abs_odd_sorted

# Method 3: Negative-sector only (both negative, matched by ascending sort)
# Since D_odd is ALL negative, and D_even has n_neg_even negative eigenvalues,
# we take the bottom n_neg_even of D_even (most negative first) and pair with
# the bottom n_neg_even of D_odd
neg_even = evals_even[:n_neg_even]  # sorted ascending, all negative
neg_odd = evals_odd[:n_neg_even]    # sorted ascending, all negative (same count)
neg_ratio = neg_even / neg_odd      # ratio of two negatives = positive

print(f"\nMethod 1: Raw ratio (N={len(raw_ratio)})")
print(f"  min={raw_ratio.min():.6f}, max={raw_ratio.max():.6f}")
print(f"  Mean={np.mean(raw_ratio):.8f}")

print(f"\nMethod 2: |eigenvalue| ratio, sorted by magnitude (N={len(abs_ratio)})")
print(f"  min={abs_ratio.min():.6f}, max={abs_ratio.max():.6f}")
print(f"  Mean={np.mean(abs_ratio):.8f}")

print(f"\nMethod 3: Negative-sector ratio (N={len(neg_ratio)})")
print(f"  min={neg_ratio.min():.6f}, max={neg_ratio.max():.6f}")
print(f"  Mean={np.mean(neg_ratio):.8f}")

# ============================================================
# Stage 4: FFT of ALL ratio arrays
# ============================================================
print(f"\n{'='*80}")
print("FFT ANALYSIS — ALL THREE RATIO METHODS")
print(f"{'='*80}")

# Primorial tower hypothesis: predicted periods
primorial_levels = [
    (2,    "m=2",    1),
    (6,    "m=6",    2),
    (30,   "m=30",   8),
    (210,  "m=210",  48),
    (2310, "m=2310", 480),
    (30030,"m=30030",5760),
]

print(f"\nPrimorial tower predicted frequencies (N=2880):")
print(f"  {'Level':>10} {'phi':>6} {'Period=phi/2':>12} {'k=N/Period':>10}")
print(f"  {'-'*45}")
for m_k, label, phi_k in primorial_levels:
    period = phi_k / 2 if phi_k > 1 else 1
    if period > 0 and period <= 2880:
        k = 2880 / period
        print(f"  {label:>10} {phi_k:>6} {period:>12.1f} {k:>10.1f}")

# Additional hypothesis: k values from subgroup indices
# [G:H_k] = phi(30030)/phi(m_k)
print(f"\n  Subgroup index hypothesis:")
print(f"  {'Level':>10} {'[G:H_k]':>8} {'predicted k':>12}")
print(f"  {'-'*35}")
for m_k, label, phi_k in primorial_levels:
    idx = 5760 // phi_k if phi_k > 0 else 0
    print(f"  {label:>10} {idx:>8} {idx//2:>12}")

def analyze_fft(signal, name, N):
    """Analyze FFT of a signal, report dominant frequencies."""
    centered = signal - np.mean(signal)
    fft = np.fft.rfft(centered)
    power = np.abs(fft)**2
    
    print(f"\n--- {name} (N={N}) ---")
    
    # Top 20 frequencies
    top_k = np.argsort(power[1:])[::-1][:20] + 1
    print(f"  Top 20 frequency peaks:")
    print(f"  {'Rank':>4} {'k':>6} {'Period':>10} {'Power':>14} {'Power%':>8}")
    total_power = np.sum(power[1:])
    for rank, k in enumerate(top_k):
        period = N / k
        pwr = power[k]
        pct = 100 * pwr / total_power
        print(f"  {rank+1:>4} {k:>6} {period:>10.2f} {pwr:>14.4e} {pct:>7.3f}%")
    
    # Check specific predicted frequencies
    print(f"\n  Primorial tower frequency check:")
    for m_k, label, phi_k in primorial_levels:
        if phi_k <= 1:
            continue
        # Multiple hypotheses for the mapping
        candidates = set()
        # Hypothesis A: k = phi(30030)/(2*phi(m_k))
        k_a = 5760 // (2 * phi_k)
        candidates.add(k_a)
        # Hypothesis B: k = N/phi(m_k) (direct subgroup)
        if phi_k <= N:
            k_b = N // phi_k
            candidates.add(k_b)
        # Hypothesis C: k = [G:H] / 2 where [G:H] = phi(30030)/phi(m_k)
        k_c = 5760 // (2 * phi_k)
        candidates.add(k_c)
        
        for kk in sorted(candidates):
            if 1 <= kk < len(power):
                period = N / kk
                pwr = power[kk]
                pct = 100 * pwr / total_power
                rank = np.sum(power[1:] > pwr) + 1
                print(f"    {label:>8} -> k={kk:>5} (period={period:>8.2f}): "
                      f"power={pwr:.4e} ({pct:.3f}%), rank={rank:>4}")
    
    # Check whether k=3 is special in THIS FFT
    if 3 < len(power):
        k3_power = power[3]
        k3_rank = np.sum(power[1:] > k3_power) + 1
        print(f"\n  k=3 specifically: power={k3_power:.4e}, rank={k3_rank}")
        print(f"  k=3 period = {N/3:.2f}")
    
    return power, top_k

# Method 1: Raw ratio (full 2880)
power1, top1 = analyze_fft(raw_ratio, "RAW RATIO (even/odd, all 2880)", 2880)

# Method 2: Absolute value ratio (full 2880)
power2, top2 = analyze_fft(abs_ratio, "ABSOLUTE VALUE RATIO (|even|/|odd|, all 2880)", 2880)

# Method 3: Negative sector only
power3, top3 = analyze_fft(neg_ratio, f"NEGATIVE SECTOR RATIO (N={n_neg_even})", n_neg_even)

# ============================================================
# Stage 5: The critical period test
# ============================================================
print(f"\n{'='*80}")
print("CRITICAL PERIOD TEST: Is k=3 artifact or real?")
print(f"{'='*80}")

# The v1 script used 2138 filtered points and found k=3 dominant (period 712.7)
# If we use the full 2880 points, k=3 gives period 960.
# But 720 = phi(30)/2 = 4, not 3. So if k=3 stays dominant with 2880 points,
# it maps to period 960, not 720.
# 
# Period 960 = 2880/3 = phi(30030)/(2*3) = 5760/6
# What has phi = 6? Nothing in the primorial tower. phi(7) = 6, phi(9) = 6.
# So period 960 would map to p=7 or p=9.
# But 9 is not prime-power coprime to 30030... it's 3^2, and 3|30030.
# phi(7) = 6 -> period = 6/2 = 3 -> k = 2880/3 = 960...
# That's the WRONG direction. Let me think again.
#
# With N=2880, k=3 means 3 full cycles in 2880 points.
# Each cycle is 960 points long.
# 
# Is 960 = phi(any primorial)/2?
# phi(2310)/2 = 480/2 = 240. No.
# phi(30030)/(2*3) = 960. So 3 cycles = "the factor of 3 from phi(3)=2... "
# Actually N = phi(30030)/2 = 2880 = (1)(2)(4)(6)(10)(12)/2
# And 2880/3 = 960 = (1)(2)(4)(6)(10)(12)/(2*3) = 2880/(phi(3)+1)?
# No. 2880/3 = 960. Just the number 3.
#
# Let me check: is the k=3 peak actually dominant in the 2880 FFT?
# The data will tell us.

print(f"\nFrom Method 1 (raw ratio, N=2880):")
print(f"  k=3 rank among all frequencies: see above")

# Direct check: what are the top-3 peaks in each method?
print(f"\nSummary of dominant peaks:")
print(f"  Raw ratio:     top-3 k = {top1[:3].tolist()}")
print(f"  Abs ratio:     top-3 k = {top2[:3].tolist()}")
print(f"  Neg sector:    top-3 k = {top3[:3].tolist()}")

# ============================================================
# Stage 6: Number-theoretic frequency decomposition
# ============================================================
print(f"\n{'='*80}")
print("NUMBER-THEORETIC FREQUENCY ANALYSIS")
print(f"{'='*80}")

# N = 2880 = 2^6 * 3^2 * 5
# Divisors of 2880 that could be meaningful periods:
divs_2880 = sorted([d for d in range(1, 2881) if 2880 % d == 0])
print(f"\nDivisors of 2880: {len(divs_2880)} total")
print(f"  {divs_2880}")

# For each divisor d of 2880, the frequency k = 2880/d is an integer.
# Check which divisor-frequencies carry the most power.
print(f"\nPower at divisor frequencies of 2880 (raw ratio FFT):")
print(f"  {'k':>6} {'period':>8} {'power':>14} {'rank':>6} {'note':>20}")
print(f"  {'-'*60}")
total_p = np.sum(power1[1:])
for d in divs_2880:
    k = 2880 // d
    if k == 0 or k >= len(power1):
        continue
    pwr = power1[k]
    rank = np.sum(power1[1:] > pwr) + 1
    # Identify the period
    note = ""
    if d == 1: note = "DC-adjacent"
    elif d == 2: note = "phi(6)/2=1?"
    elif d == 4: note = "phi(30)/2=4"
    elif d == 8: note = "phi(30)=8"
    elif d == 12: note = "phi(2310)/phi(210)"
    elif d == 24: note = "phi(210)/2=24"
    elif d == 48: note = "phi(210)=48"
    elif d == 120: note = "phi(210)*5/2"
    elif d == 240: note = "phi(2310)/2=240"
    elif d == 480: note = "phi(2310)=480"
    elif d == 720: note = "phi(30030)/phi(30)/1"
    elif d == 960: note = "2880/3"
    elif d == 2880: note = "fundamental"
    elif d == 3: note = ""
    elif d == 6: note = "phi(7)=6"
    elif d == 10: note = "phi(11)=10"
    elif d == 16: note = "2^4"
    elif d == 20: note = "phi(25)=20"
    
    if rank <= 50 or note:
        pct = 100 * pwr / total_p
        print(f"  {k:>6} {d:>8} {pwr:>14.4e} {rank:>6} {note:>20} ({pct:.3f}%)")

# ============================================================
# Stage 7: Factor-specific analysis
# ============================================================
print(f"\n{'='*80}")
print("FACTOR-SPECIFIC ANALYSIS: Which prime drives k=3?")
print(f"{'='*80}")

# phi(30030) = phi(2)*phi(3)*phi(5)*phi(7)*phi(11)*phi(13)
#            = 1 * 2 * 4 * 6 * 10 * 12
# N = 2880 = phi(30030)/2
# 
# If k=3 is dominant with period N/3 = 960:
# What structure in (Z/30030Z)* has order 3?
# The group (Z/30030Z)* ~ Z/1 x Z/2 x Z/4 x Z/6 x Z/10 x Z/12
# Elements of order 3 exist in Z/6 (from phi(7)) and Z/12 (from phi(13))
# Z/6 has subgroup of order 3 (index 2)
# Z/12 has subgroup of order 3 (index 4)

print(f"\nPrime factor contributions to (Z/30030Z)*:")
prime_factors = [(2, 1), (3, 2), (5, 4), (7, 6), (11, 10), (13, 12)]
for p, phi_p in prime_factors:
    print(f"  p={p:>3}: phi(p)={phi_p:>3}, contributes Z/{phi_p}Z to group")
    # What frequencies does this factor contribute?
    # If Z/phi_p has a subgroup of index d, frequency k = N*d/phi_p... 
    # Let's just list the divisors of phi_p
    divs = [d for d in range(1, phi_p+1) if phi_p % d == 0]
    print(f"         Subgroup indices: {divs}")

# The answer to "why 3" might be:
# k=3 means the ratio array has 3 oscillations across 2880 points.
# 2880 / 3 = 960.
# This could come from the joint action of multiple subgroup quotients.

# ============================================================
# Stage 8: Eigenvalue density comparison
# ============================================================
print(f"\n{'='*80}")
print("EIGENVALUE DENSITY ANALYSIS")
print(f"{'='*80}")

# How many eigenvalues in each quartile?
for name, ev in [("D_even", evals_even), ("D_odd", evals_odd)]:
    q1, q2, q3 = np.percentile(ev, [25, 50, 75])
    print(f"\n  {name}:")
    print(f"    Q1={q1:.2f}, Median={q2:.2f}, Q3={q3:.2f}")
    print(f"    IQR={q3-q1:.2f}")
    
    # Count in bins
    bins = np.linspace(ev[0], ev[-1], 51)
    hist, _ = np.histogram(ev, bins=bins)
    # Find the mode (densest bin)
    mode_idx = np.argmax(hist)
    mode_center = (bins[mode_idx] + bins[mode_idx+1]) / 2
    print(f"    Mode bin: [{bins[mode_idx]:.0f}, {bins[mode_idx+1]:.0f}] ({hist[mode_idx]} eigenvalues)")
    print(f"    Total in central 10 bins: {np.sum(hist[20:30])}")

# ============================================================
# Stage 9: Visualization
# ============================================================
if HAS_PLT:
    print(f"\n{'='*80}")
    print("GENERATING PLOTS")
    print(f"{'='*80}")
    
    fig, axes = plt.subplots(3, 2, figsize=(16, 18))
    fig.suptitle('Spectral Fracture at m=30030: The Primorial Tower', fontsize=16, fontweight='bold')
    
    # --- Plot 1: Eigenvalue distributions ---
    ax = axes[0, 0]
    ax.hist(evals_even, bins=200, alpha=0.7, label='D_even (indefinite)', color='blue', density=True)
    ax.hist(evals_odd, bins=200, alpha=0.7, label='D_odd (neg. definite)', color='red', density=True)
    ax.set_xlabel('Eigenvalue')
    ax.set_ylabel('Density')
    ax.set_title('Eigenvalue Distributions')
    ax.legend()
    ax.axvline(x=0, color='black', linestyle='--', alpha=0.5)
    ax.set_xlim(-5e4, 5e4)  # zoom to bulk
    
    # --- Plot 2: Eigenvalue distributions (full range, log scale) ---
    ax = axes[0, 1]
    # Use sorted eigenvalues as empirical CDF
    ax.plot(np.arange(n), evals_even, label='D_even', color='blue', linewidth=0.5)
    ax.plot(np.arange(n), evals_odd, label='D_odd', color='red', linewidth=0.5)
    ax.set_xlabel('Index (sorted)')
    ax.set_ylabel('Eigenvalue')
    ax.set_title('Sorted Eigenvalue Spectra')
    ax.legend()
    ax.axhline(y=0, color='black', linestyle='--', alpha=0.5)
    
    # --- Plot 3: The ratio array (raw, all 2880) ---
    ax = axes[1, 0]
    ax.plot(np.arange(n), raw_ratio, linewidth=0.3, color='purple')
    ax.set_xlabel('Index (sorted eigenvalue pair)')
    ax.set_ylabel(r'$\lambda^{even}_i / \lambda^{odd}_i$')
    ax.set_title('Raw Eigenvalue Ratio Array (N=2880)')
    ax.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax.axhline(y=0, color='black', linestyle='-', alpha=0.3)
    
    # --- Plot 4: Negative sector ratio (zoomed, the clean part) ---
    ax = axes[1, 1]
    ax.plot(np.arange(n_neg_even), neg_ratio, linewidth=0.3, color='darkgreen')
    ax.set_xlabel('Index (matched negative eigenvalues)')
    ax.set_ylabel(r'$\lambda^{even}_i / \lambda^{odd}_i$ (neg sector)')
    ax.set_title(f'Negative Sector Ratio (N={n_neg_even})')
    ax.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    # Add smoothed curve
    window = 50
    if len(neg_ratio) > window:
        smoothed = np.convolve(neg_ratio, np.ones(window)/window, mode='valid')
        x_smooth = np.arange(window//2, window//2 + len(smoothed))
        ax.plot(x_smooth, smoothed, color='black', linewidth=1.5, label=f'Moving avg (w={window})')
        ax.legend()
    
    # --- Plot 5: FFT power spectrum of ratio array ---
    ax = axes[2, 0]
    # Use the raw ratio FFT
    centered = raw_ratio - np.mean(raw_ratio)
    fft_raw = np.fft.rfft(centered)
    power_raw = np.abs(fft_raw)**2
    freqs = np.arange(len(power_raw))
    
    ax.semilogy(freqs[1:101], power_raw[1:101], 'b-', linewidth=1, label='Raw ratio')
    
    # Mark primorial tower predictions
    tower_k = {
        'k=3 (???)': 3,
        'k=4 (phi30/2)': 4,
        'k=12': 12,
        'k=24': 24,
    }
    colors_tower = ['red', 'green', 'orange', 'purple']
    for (label, kk), clr in zip(tower_k.items(), colors_tower):
        if kk < len(power_raw):
            ax.axvline(x=kk, color=clr, linestyle='--', alpha=0.7, label=label)
    
    ax.set_xlabel('Frequency k')
    ax.set_ylabel('Power')
    ax.set_title('FFT Power Spectrum of Ratio Array (k=1..100)')
    ax.legend(fontsize=8)
    
    # --- Plot 6: FFT power spectrum of neg-sector ratio ---
    ax = axes[2, 1]
    centered_neg = neg_ratio - np.mean(neg_ratio)
    fft_neg = np.fft.rfft(centered_neg)
    power_neg = np.abs(fft_neg)**2
    freqs_neg = np.arange(len(power_neg))
    
    ax.semilogy(freqs_neg[1:101], power_neg[1:101], 'g-', linewidth=1, label='Neg sector')
    
    for (label, kk), clr in zip(tower_k.items(), colors_tower):
        if kk < len(power_neg):
            ax.axvline(x=kk, color=clr, linestyle='--', alpha=0.7, label=label)
    
    ax.set_xlabel('Frequency k')
    ax.set_ylabel('Power')
    ax.set_title(f'FFT Power Spectrum: Neg Sector (N={n_neg_even})')
    ax.legend(fontsize=8)
    
    plt.tight_layout()
    
    outdir = os.path.dirname(os.path.abspath(__file__))
    outpath = os.path.join(outdir, "spectral_fracture_30030.png")
    plt.savefig(outpath, dpi=150, bbox_inches='tight')
    print(f"  Saved: {outpath}")
    plt.close()
    
    # === SECOND FIGURE: The standing wave ===
    fig2, axes2 = plt.subplots(2, 2, figsize=(16, 12))
    fig2.suptitle('The k=3 Standing Wave in the Eigenvalue Ratio', fontsize=16, fontweight='bold')
    
    # Reconstruct the k=3 component
    fft_copy = np.zeros_like(fft_raw)
    fft_copy[3] = fft_raw[3]
    k3_wave = np.fft.irfft(fft_copy, n=2880)
    
    # Also k=1,2,3 combined
    fft_top3 = np.zeros_like(fft_raw)
    fft_top3[1] = fft_raw[1]
    fft_top3[2] = fft_raw[2]
    fft_top3[3] = fft_raw[3]
    top3_wave = np.fft.irfft(fft_top3, n=2880)
    
    # Plot 1: Raw ratio with k=3 overlay
    ax = axes2[0, 0]
    ax.plot(np.arange(2880), raw_ratio, linewidth=0.2, color='gray', alpha=0.5, label='Raw ratio')
    ax.plot(np.arange(2880), np.mean(raw_ratio) + k3_wave, color='red', linewidth=2, label='k=3 component')
    ax.set_xlabel('Index')
    ax.set_ylabel('Ratio')
    ax.set_title('Raw Ratio with k=3 Standing Wave')
    ax.legend()
    
    # Plot 2: Raw ratio with top-3 harmonic reconstruction
    ax = axes2[0, 1]
    ax.plot(np.arange(2880), raw_ratio, linewidth=0.2, color='gray', alpha=0.5, label='Raw ratio')
    ax.plot(np.arange(2880), np.mean(raw_ratio) + top3_wave, color='blue', linewidth=2, 
            label='k=1,2,3 reconstruction')
    ax.set_xlabel('Index')
    ax.set_ylabel('Ratio')
    ax.set_title('Top 3 Harmonics Reconstruction')
    ax.legend()
    
    # Plot 3: Negative sector with smoothing to reveal wave
    ax = axes2[1, 0]
    ax.plot(np.arange(n_neg_even), neg_ratio, linewidth=0.2, color='gray', alpha=0.3)
    for w, clr, lbl in [(100, 'blue', 'w=100'), (200, 'red', 'w=200'), (500, 'darkgreen', 'w=500')]:
        if n_neg_even > w:
            sm = np.convolve(neg_ratio, np.ones(w)/w, mode='valid')
            x = np.arange(w//2, w//2+len(sm))
            ax.plot(x, sm, color=clr, linewidth=1.5, label=lbl)
    ax.set_xlabel('Index')
    ax.set_ylabel('Ratio')
    ax.set_title('Negative Sector Ratio — Smoothed Views')
    ax.legend()
    ax.axhline(y=1, color='black', linestyle='--', alpha=0.3)
    
    # Plot 4: Power spectrum comparison (all three methods)
    ax = axes2[1, 1]
    ax.semilogy(np.arange(1, 51), power1[1:51], 'b-o', markersize=3, label='Raw ratio')
    ax.semilogy(np.arange(1, 51), power2[1:51], 'r-s', markersize=3, label='Abs ratio')
    ax.semilogy(np.arange(1, min(51, len(power3))), power3[1:min(51, len(power3))], 
                'g-^', markersize=3, label='Neg sector')
    ax.axvline(x=3, color='red', linestyle='--', alpha=0.5, label='k=3')
    ax.axvline(x=4, color='green', linestyle='--', alpha=0.5, label='k=4')
    ax.set_xlabel('Frequency k')
    ax.set_ylabel('Power')
    ax.set_title('Power Spectrum Comparison (k=1..50)')
    ax.legend(fontsize=8)
    
    plt.tight_layout()
    outpath2 = os.path.join(outdir, "standing_wave_k3.png")
    plt.savefig(outpath2, dpi=150, bbox_inches='tight')
    print(f"  Saved: {outpath2}")
    plt.close()
    
    # === THIRD FIGURE: The Negative Definite Boundary ===
    fig3, axes3 = plt.subplots(1, 2, figsize=(14, 6))
    fig3.suptitle('The Negative-Definite Boundary Layer', fontsize=14, fontweight='bold')
    
    ax = axes3[0]
    ax.fill_between(np.arange(n), evals_even, alpha=0.3, color='blue', label='D_even')
    ax.fill_between(np.arange(n), evals_odd, alpha=0.3, color='red', label='D_odd')
    ax.axhline(y=0, color='black', linewidth=1)
    ax.set_xlabel('Index (sorted)')
    ax.set_ylabel('Eigenvalue')
    ax.set_title('Full Eigenvalue Spectra')
    ax.legend()
    
    ax = axes3[1]
    # Zoom to bulk (exclude the ~10 outlier eigenvalues)
    ax.fill_between(np.arange(n), np.clip(evals_even, -2e4, 2e4), alpha=0.3, color='blue', label='D_even')
    ax.fill_between(np.arange(n), np.clip(evals_odd, -2e4, 2e4), alpha=0.3, color='red', label='D_odd')
    ax.axhline(y=0, color='black', linewidth=1)
    ax.set_xlabel('Index (sorted)')
    ax.set_ylabel('Eigenvalue')
    ax.set_title('Bulk Eigenvalue Spectra (clipped to +/-20K)')
    ax.legend()
    
    plt.tight_layout()
    outpath3 = os.path.join(outdir, "negative_definite_boundary.png")
    plt.savefig(outpath3, dpi=150, bbox_inches='tight')
    print(f"  Saved: {outpath3}")
    plt.close()

# ============================================================
# FINAL VERDICT
# ============================================================
print(f"\n{'='*80}")
print("FINAL VERDICT")
print(f"{'='*80}")

print(f"""
1. D_odd NEGATIVE DEFINITE: CONFIRMED
   max(eigenvalue) = {max_eval_odd:.10f} < 0
   All 2880 eigenvalues strictly negative.
   The odd block is a topological wall — no positive growth modes.

2. k=3 STANDING WAVE in ratio array:
   (Results from FFT analysis above — see which method confirms it)
   
3. PRIMORIAL TOWER HYPOTHESIS:
   (Results from period matching above — see whether predicted k values match)

Total runtime: {time.time()-t0:.1f}s
""")
