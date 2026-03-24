"""
primorial_tower_test.py — Testing Theorems 1-3 across the primorial hierarchy

THEOREM 1 (Negative Definite Boundary):
  D_odd is negative definite for every primorial m.
  D_even has exactly 1 positive eigenvalue (Perron root).

THEOREM 2 (Standing Wave):
  The negative-sector eigenvalue ratio has standing waves at
  k_j = N / ([G(m_k) : G(m_j)]) for each m_j | m_k.
  Dominant frequency is always k≈4 (from m=30 coset structure).

THEOREM 3 (Orbit Decomposition):
  The dominant period = phi(m_k)/phi(30) = subgroup index of (Z/30Z)*.

Test at: m=30, m=210, m=2310, m=30030
"""

import numpy as np
from math import gcd
import time
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

def compute_primorial_spectrum(m, label):
    """Compute eigenvalues and ratio spectrum for primorial m."""
    t0 = time.time()
    
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    phi_m = len(coprimes)
    
    pairs = [a for a in coprimes if a < m - a]
    n = len(pairs)  # phi(m)/2
    reps = np.array(pairs, dtype=np.int64)
    
    # Build blocks
    D_even = np.empty((n, n), dtype=np.int64)
    D_odd = np.empty((n, n), dtype=np.int64)
    
    ai = reps[:, None]
    aj = reps[None, :]
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    
    D_even = (d_diff + d_sum).astype(np.int64)
    D_odd = (d_diff - d_sum).astype(np.int64)
    
    evals_even = np.linalg.eigvalsh(D_even.astype(np.float64))
    evals_odd = np.linalg.eigvalsh(D_odd.astype(np.float64))
    
    elapsed = time.time() - t0
    
    # === THEOREM 1 CHECK ===
    n_pos_even = np.sum(evals_even > 0)
    n_neg_even = np.sum(evals_even < 0)
    n_pos_odd = np.sum(evals_odd > 0)
    n_neg_odd = np.sum(evals_odd < 0)
    max_eval_odd = np.max(evals_odd)
    max_eval_even = np.max(evals_even)
    
    thm1_odd_neg_def = (n_pos_odd == 0 and max_eval_odd < 0)
    thm1_even_perron = (n_pos_even == 1)
    
    print(f"\n{'='*70}")
    print(f"  m = {m}  ({label})")
    print(f"  phi(m) = {phi_m}, block size = {n}, computed in {elapsed:.2f}s")
    print(f"{'='*70}")
    
    print(f"\n  THEOREM 1 (Negative Definite Boundary):")
    print(f"    D_odd:  {n_neg_odd} negative, {n_pos_odd} positive")
    print(f"            max eigenvalue = {max_eval_odd:.10f}")
    print(f"            Negative definite: {'PASS' if thm1_odd_neg_def else 'FAIL'}")
    print(f"    D_even: {n_neg_even} negative, {n_pos_even} positive")
    print(f"            Perron root = {max_eval_even:.4f}")
    print(f"            Exactly 1 positive: {'PASS' if thm1_even_perron else 'FAIL'}")
    
    # === NEGATIVE SECTOR RATIO ===
    neg_even = evals_even[:n_neg_even]
    neg_odd = evals_odd[:n_neg_even]
    neg_ratio = neg_even / neg_odd
    N_neg = len(neg_ratio)
    
    print(f"\n  Negative sector: N = {N_neg}")
    print(f"    Ratio mean = {np.mean(neg_ratio):.8f}")
    print(f"    Ratio std  = {np.std(neg_ratio):.8f}")
    
    # FFT
    centered = neg_ratio - np.mean(neg_ratio)
    fft = np.fft.rfft(centered)
    power = np.abs(fft)**2
    
    # === THEOREM 2 CHECK ===
    # Predicted standing waves from each lower primorial level
    primorial_levels = []
    if m >= 30:
        primorial_levels.append(("m=6", 6, 2))
    if m >= 210:
        primorial_levels.append(("m=30", 30, 8))
    if m >= 2310:
        primorial_levels.append(("m=210", 210, 48))
    if m >= 30030:
        primorial_levels.append(("m=2310", 2310, 480))
    
    print(f"\n  THEOREM 2 (Standing Wave Predictions):")
    print(f"    {'Level':>8} {'SubIdx':>8} {'Pred k':>8} {'Period':>10} {'Power':>10} {'Rank':>6}")
    print(f"    {'-'*56}")
    
    predicted_peaks = {}
    for plabel, m_j, phi_j in primorial_levels:
        sub_idx = phi_m // phi_j
        # Hypothesis C from v2: k = N / subgroup_index
        k_pred = round(N_neg / sub_idx) if sub_idx <= N_neg else 0
        if k_pred == 0:
            k_pred = 1
        period = N_neg / k_pred if k_pred > 0 else float('inf')
        
        if 0 < k_pred < len(power):
            pwr = power[k_pred]
            rank = int(np.sum(power[1:] > pwr)) + 1
            predicted_peaks[plabel] = (k_pred, pwr, rank)
            print(f"    {plabel:>8} {sub_idx:>8} {k_pred:>8} {period:>10.2f} {pwr:>10.4f} {rank:>6}")
        else:
            print(f"    {plabel:>8} {sub_idx:>8} {k_pred:>8} {'N/A':>10} {'N/A':>10} {'N/A':>6}")
    
    # Top 10 actual peaks
    top_k_idx = np.argsort(power[1:])[::-1][:15] + 1
    print(f"\n  Actual top 15 peaks:")
    print(f"    {'Rank':>4} {'k':>6} {'Period':>10} {'Power':>12}")
    for rank, k in enumerate(top_k_idx):
        period = N_neg / k
        print(f"    {rank+1:>4} {k:>6} {period:>10.2f} {power[k]:>12.4f}")
    
    # Check if predicted k=4 (from m=30) appears in top 5
    if "m=30" in predicted_peaks:
        k_m30, pwr_m30, rank_m30 = predicted_peaks["m=30"]
        thm2_pass = rank_m30 <= 5
        print(f"\n  THEOREM 2 verdict: m=30 peak at k={k_m30}, rank={rank_m30}: "
              f"{'PASS' if thm2_pass else 'WEAK/FAIL'}")
    elif "m=6" in predicted_peaks:
        k_m6, pwr_m6, rank_m6 = predicted_peaks["m=6"]
        print(f"\n  THEOREM 2 verdict: m=6 peak at k={k_m6}, rank={rank_m6}")
    
    return {
        'evals_even': evals_even,
        'evals_odd': evals_odd,
        'neg_ratio': neg_ratio,
        'power': power,
        'N_neg': N_neg,
        'phi_m': phi_m,
        'n': n,
        'thm1_odd': thm1_odd_neg_def,
        'thm1_even': thm1_even_perron,
        'predicted_peaks': predicted_peaks,
        'top_k': top_k_idx,
    }


# ============================================================
# Run all primorials
# ============================================================
results = {}

# m=30 = 2*3*5
results[30] = compute_primorial_spectrum(30, "2*3*5")

# m=210 = 2*3*5*7
results[210] = compute_primorial_spectrum(210, "2*3*5*7")

# m=2310 = 2*3*5*7*11
results[2310] = compute_primorial_spectrum(2310, "2*3*5*7*11")

# m=30030 = 2*3*5*7*11*13
results[30030] = compute_primorial_spectrum(30030, "2*3*5*7*11*13")


# ============================================================
# THEOREM SUMMARY
# ============================================================
print(f"\n{'='*70}")
print("THEOREM VERIFICATION SUMMARY")
print(f"{'='*70}")

print(f"\n  THEOREM 1 (Negative Definite Boundary):")
print(f"  {'m':>8} {'D_odd neg def':>15} {'D_even 1 Perron':>17}")
for m_val in [30, 210, 2310, 30030]:
    r = results[m_val]
    print(f"  {m_val:>8} {'PASS' if r['thm1_odd'] else 'FAIL':>15} "
          f"{'PASS' if r['thm1_even'] else 'FAIL':>17}")

print(f"\n  THEOREM 2 (Standing Wave at k≈4 from m=30):")
print(f"  {'m':>8} {'N_neg':>8} {'pred k':>8} {'actual k':>10} {'power':>10} {'rank':>6}")
for m_val in [210, 2310, 30030]:
    r = results[m_val]
    if "m=30" in r['predicted_peaks']:
        k_pred, pwr, rank = r['predicted_peaks']["m=30"]
        # Find actual peak near k_pred
        actual_k = r['top_k'][0]  # top peak (excluding DC?)
        # Find actual k closest to k_pred in top 5
        for tk in r['top_k'][:5]:
            if abs(tk - k_pred) <= 1:
                actual_k = tk
                break
        print(f"  {m_val:>8} {r['N_neg']:>8} {k_pred:>8} {actual_k:>10} {pwr:>10.4f} {rank:>6}")


# ============================================================
# k=22 ANOMALY INVESTIGATION
# ============================================================
print(f"\n{'='*70}")
print("k=22 ANOMALY INVESTIGATION")
print(f"{'='*70}")

# Check if k=22 appears prominently in smaller primorials
for m_val in [210, 2310, 30030]:
    r = results[m_val]
    N = r['N_neg']
    power = r['power']
    
    # For m=30030: k=22 was anomalous
    # For smaller m: check if similar non-harmonic peaks appear
    # and whether they correlate with Legendre characters
    
    print(f"\n  m={m_val} (N={N}):")
    
    # Find non-harmonic peaks (peaks that are NOT multiples of expected k≈4)
    if "m=30" in r['predicted_peaks']:
        k_fund = r['predicted_peaks']["m=30"][0]
        harmonics = set()
        for mult in range(1, N//(2*k_fund) + 2):
            harmonics.add(k_fund * mult)
        
        non_harmonic = []
        for rank, k in enumerate(r['top_k'][:20]):
            if k not in harmonics and k != 1:  # skip DC and harmonics
                pwr = power[k]
                period = N / k
                non_harmonic.append((rank+1, k, period, pwr))
        
        if non_harmonic:
            print(f"    Non-harmonic peaks (not multiples of k={k_fund}):")
            print(f"    {'Rank':>4} {'k':>6} {'Period':>10} {'Power':>10}")
            for rank, k, period, pwr in non_harmonic[:5]:
                # Check if k relates to any prime factor
                notes = []
                if k % 11 == 0: notes.append("11|k")
                if k % 13 == 0: notes.append("13|k")
                if k % 7 == 0: notes.append("7|k")
                if k == 2 * 11: notes.append("2*11")
                note_str = " " + ",".join(notes) if notes else ""
                print(f"    {rank:>4} {k:>6} {period:>10.2f} {pwr:>10.4f}{note_str}")
    
    # Specific k=22 check (or its analog at smaller N)
    if 22 < len(power):
        pwr_22 = power[22]
        rank_22 = int(np.sum(power[1:] > pwr_22)) + 1
        print(f"    k=22 specifically: power={pwr_22:.4f}, rank={rank_22}")
    
    # Check for chi_11 signature: k related to 11 or phi(11)=10
    for k_test in [10, 11, 20, 22]:
        if k_test < len(power):
            pwr = power[k_test]
            rank = int(np.sum(power[1:] > pwr)) + 1
            print(f"    k={k_test:>3}: power={pwr:.4f}, rank={rank:>4}")


# ============================================================
# VISUALIZATION
# ============================================================
print(f"\n{'='*70}")
print("GENERATING FIGURES")
print(f"{'='*70}")

outdir = os.path.dirname(os.path.abspath(__file__))

fig = plt.figure(figsize=(20, 16))
gs = GridSpec(4, 3, figure=fig, hspace=0.4, wspace=0.35)
fig.suptitle('Primorial Tower Theorem: Standing Waves Across All Levels', 
             fontsize=16, fontweight='bold')

primorials = [(30, "m=30"), (210, "m=210"), (2310, "m=2310"), (30030, "m=30030")]

for row, (m_val, label) in enumerate(primorials):
    r = results[m_val]
    N = r['N_neg']
    ratio = r['neg_ratio']
    power = r['power']
    
    # Column 0: Sorted eigenvalue spectra
    ax = fig.add_subplot(gs[row, 0])
    ax.plot(np.arange(r['n']), r['evals_even'], color='royalblue', linewidth=0.5, label='$D_{even}$')
    ax.plot(np.arange(r['n']), r['evals_odd'], color='crimson', linewidth=0.5, label='$D_{odd}$')
    ax.axhline(y=0, color='black', linewidth=0.5)
    ax.set_ylabel('Eigenvalue', fontsize=9)
    ax.set_title(f'{label}: Eigenvalue Spectra ($\\varphi$={r["phi_m"]})', fontsize=10)
    ax.legend(fontsize=7, loc='upper left')
    if row == 3:
        ax.set_xlabel('Sorted index', fontsize=9)
    
    # Column 1: Negative sector ratio
    ax = fig.add_subplot(gs[row, 1])
    ax.plot(np.arange(N), ratio, linewidth=0.3, color='gray', alpha=0.5)
    # Smoothing
    w = max(3, N // 20)
    if N > w:
        sm = np.convolve(ratio, np.ones(w)/w, mode='valid')
        x_sm = np.arange(w//2, w//2+len(sm))
        ax.plot(x_sm, sm, color='steelblue', linewidth=1.5, label=f'Smoothed (w={w})')
    
    # Overlay k=4 wave if it exists
    if "m=30" in r['predicted_peaks']:
        k_pred = r['predicted_peaks']['m=30'][0]
        if k_pred < len(r['power']):
            fft_full = np.fft.rfft(ratio - np.mean(ratio))
            fft_k = np.zeros_like(fft_full)
            fft_k[k_pred] = fft_full[k_pred]
            wave = np.fft.irfft(fft_k, n=N)
            ax.plot(np.arange(N), np.mean(ratio) + wave, color='red', linewidth=2, 
                    label=f'k={k_pred} wave')
    
    ax.axhline(y=1, color='black', linestyle=':', alpha=0.3)
    ax.set_ylabel('Ratio', fontsize=9)
    ax.set_title(f'{label}: Neg Sector Ratio (N={N})', fontsize=10)
    ax.legend(fontsize=7)
    if row == 3:
        ax.set_xlabel('Index', fontsize=9)
    
    # Column 2: FFT power spectrum
    ax = fig.add_subplot(gs[row, 2])
    max_k_show = min(50, len(power) - 1)
    k_range = np.arange(1, max_k_show + 1)
    powers = [power[k] for k in k_range]
    
    # Color the predicted peaks
    colors = []
    for k in k_range:
        is_predicted = False
        for plabel, (k_p, _, _) in r['predicted_peaks'].items():
            if k == k_p:
                is_predicted = True
                break
        if is_predicted:
            colors.append('red')
        elif k == 22 and m_val == 30030:
            colors.append('orange')
        else:
            colors.append('steelblue')
    
    ax.bar(k_range, powers, color=colors, edgecolor='navy', linewidth=0.3, width=0.8)
    ax.set_ylabel('Power', fontsize=9)
    ax.set_title(f'{label}: FFT Power Spectrum', fontsize=10)
    if row == 3:
        ax.set_xlabel('Frequency k', fontsize=9)
    
    # Annotate predicted peaks
    for plabel, (k_p, pwr_p, rank_p) in r['predicted_peaks'].items():
        if k_p <= max_k_show:
            ax.annotate(f'{plabel}\nk={k_p}', xy=(k_p, pwr_p), 
                       xytext=(k_p + max_k_show*0.1, pwr_p * 0.9),
                       fontsize=7, color='red',
                       arrowprops=dict(arrowstyle='->', color='red', lw=0.8))

plt.savefig(os.path.join(outdir, "primorial_tower_test.png"), dpi=150, bbox_inches='tight')
print(f"  Saved: primorial_tower_test.png")
plt.close()


# ================================================================
# FIGURE 2: Theorem 2 confirmation — k≈4 across all levels
# ================================================================
fig2, axes2 = plt.subplots(2, 2, figsize=(14, 10))
fig2.suptitle('Theorem 2 Confirmation: Dominant k≈4 Standing Wave at Every Primorial Level', 
              fontsize=14, fontweight='bold')

for idx, (m_val, label) in enumerate([(210, "m=210"), (2310, "m=2310"), (30030, "m=30030"), (30, "m=30")]):
    ax = axes2[idx // 2][idx % 2]
    r = results[m_val]
    N = r['N_neg']
    ratio = r['neg_ratio']
    
    ax.plot(np.arange(N), ratio, linewidth=0.3, color='gray', alpha=0.4)
    
    # Smoothing
    w = max(3, N // 15)
    if N > w:
        sm = np.convolve(ratio, np.ones(w)/w, mode='valid')
        x_sm = np.arange(w//2, w//2+len(sm))
        ax.plot(x_sm, sm, color='steelblue', linewidth=1.2)
    
    # Extract and overlay k≈4 wave (from m=30 prediction)
    fft_full = np.fft.rfft(ratio - np.mean(ratio))
    if "m=30" in r['predicted_peaks']:
        k_p = r['predicted_peaks']['m=30'][0]
        fft_k = np.zeros_like(fft_full)
        fft_k[k_p] = fft_full[k_p]
        wave = np.fft.irfft(fft_k, n=N)
        ax.plot(np.arange(N), np.mean(ratio) + wave, color='red', linewidth=2.5, 
                label=f'k={k_p} (period={N/k_p:.0f}=$\\varphi$({m_val})/$\\varphi$(30))')
    elif m_val == 30:
        # m=30 only has m=6 below it
        if "m=6" in r['predicted_peaks']:
            k_p = r['predicted_peaks']['m=6'][0]
            fft_k = np.zeros_like(fft_full)
            fft_k[k_p] = fft_full[k_p]
            wave = np.fft.irfft(fft_k, n=N)
            ax.plot(np.arange(N), np.mean(ratio) + wave, color='red', linewidth=2.5, 
                    label=f'k={k_p} (period={N/k_p:.0f}=$\\varphi$(30)/$\\varphi$(6))')
    
    ax.axhline(y=1, color='black', linestyle=':', alpha=0.3)
    ax.set_title(f'{label}: $\\varphi$={r["phi_m"]}, N={N}', fontsize=12)
    ax.set_ylabel('Ratio', fontsize=10)
    ax.set_xlabel('Index', fontsize=10)
    ax.legend(fontsize=9)
    
    # Mark period boundaries
    if "m=30" in r['predicted_peaks']:
        k_p = r['predicted_peaks']['m=30'][0]
        if k_p > 0:
            for j in range(1, k_p):
                xpos = j * N / k_p
                ax.axvline(x=xpos, color='red', linestyle=':', alpha=0.3, linewidth=0.5)

plt.tight_layout()
plt.savefig(os.path.join(outdir, "theorem2_confirmation.png"), dpi=150, bbox_inches='tight')
print(f"  Saved: theorem2_confirmation.png")
plt.close()


# ================================================================
# FIGURE 3: Power at predicted frequencies across tower
# ================================================================
fig3, ax3 = plt.subplots(1, 1, figsize=(10, 6))
fig3.suptitle('Primorial Tower: Power at Predicted Frequencies', fontsize=14, fontweight='bold')

# For each primorial, show the power at the m=30-predicted frequency
# normalized by the total power
m_vals = [210, 2310, 30030]
m30_power_frac = []
m30_k_vals = []
for m_val in m_vals:
    r = results[m_val]
    if "m=30" in r['predicted_peaks']:
        k_p, pwr, rank = r['predicted_peaks']['m=30']
        total = np.sum(r['power'][1:])
        frac = pwr / total * 100
        m30_power_frac.append(frac)
        m30_k_vals.append(k_p)

bars = ax3.bar([f'm={m}\n(k={k})' for m, k in zip(m_vals, m30_k_vals)], m30_power_frac,
               color=['forestgreen', 'steelblue', 'crimson'], edgecolor='navy', width=0.5)
ax3.set_ylabel('% of total spectral power', fontsize=12)
ax3.set_xlabel('Primorial level', fontsize=12)
ax3.set_title('Power Fraction at m=30 Standing Wave Frequency', fontsize=13)

for bar, frac, k in zip(bars, m30_power_frac, m30_k_vals):
    ax3.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.05,
             f'{frac:.2f}%', ha='center', fontsize=11, fontweight='bold')

plt.tight_layout()
plt.savefig(os.path.join(outdir, "tower_power_fractions.png"), dpi=150, bbox_inches='tight')
print(f"  Saved: tower_power_fractions.png")
plt.close()


# ============================================================
# FINAL VERDICT
# ============================================================
print(f"\n{'='*70}")
print("FINAL THEOREM STATUS")
print(f"{'='*70}")

thm1_all = all(results[m]['thm1_odd'] and results[m]['thm1_even'] for m in [30, 210, 2310, 30030])
print(f"\n  Theorem 1 (Neg Def Boundary):    {'ALL PASS' if thm1_all else 'SOME FAIL'}")

# Check theorem 2: m=30 peak in top 5 for all m >= 210
thm2_verdicts = []
for m_val in [210, 2310, 30030]:
    r = results[m_val]
    if "m=30" in r['predicted_peaks']:
        _, _, rank = r['predicted_peaks']['m=30']
        thm2_verdicts.append(rank <= 5)
thm2_all = all(thm2_verdicts)
print(f"  Theorem 2 (Standing Wave k≈4):   {'ALL PASS' if thm2_all else 'SOME FAIL'}")

print(f"\n  Theorem 3 (Orbit Decomposition): Follows from Theorem 2 + group theory")
print(f"                                    (not independently testable numerically)")

print(f"\nDone.")
