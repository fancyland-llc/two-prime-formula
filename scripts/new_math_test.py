"""
new_math_test.py — Testing the New Theorems

THEOREM A (Boundary Saturation): 
  max eigenvalue of D_odd -> -1/sqrt(2) as m -> inf through primorials.

THEOREM B (Perron Growth):
  Perron(D_even(m_k)) / Perron(D_even(m_{k-1})) -> p_k * (p_k - 1)
  where p_k is the new prime added at level k.

PARITY ALTERNATION (Double Helix):
  At m_k, the dominant standing wave corresponds to the previous primorial
  that added a prime of the SAME parity class (p mod 4).
  - p=5 (1 mod 4), p=13 (1 mod 4) -> Even sector
  - p=7 (3 mod 4), p=11 (3 mod 4) -> Odd sector
  At m=2310 (added p=11, Odd):  dominant = k=24 (m=210 shadow, last Odd was p=7)
  At m=30030 (added p=13, Even): dominant = k=4  (m=30 shadow, last Even was p=5)

k=22 ANOMALY:
  22 = 2*11. At m=30030, k=22 is the crushed resonance from the previous
  Odd-parity level (m=2310, p=11). Parity cross-talk.

Author: Antonio P. Matos / Fancyland LLC
"""

import numpy as np
from math import gcd, sqrt
import time
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

SQRT2_INV = 1.0 / sqrt(2)  # 0.70710678118...

def build_blocks(m):
    """Build palindromic D_even and D_odd blocks for primorial m."""
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    phi_m = len(coprimes)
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
    
    D_even = (d_diff + d_sum).astype(np.float64)
    D_odd  = (d_diff - d_sum).astype(np.float64)
    
    return D_even, D_odd, phi_m, n


def compute_all(m, label):
    """Compute eigenvalues and FFT for primorial m."""
    t0 = time.time()
    D_even, D_odd, phi_m, n = build_blocks(m)
    evals_even = np.linalg.eigvalsh(D_even)
    evals_odd  = np.linalg.eigvalsh(D_odd)
    elapsed = time.time() - t0
    
    max_odd = np.max(evals_odd)
    perron  = np.max(evals_even)
    n_pos_even = int(np.sum(evals_even > 0))
    n_pos_odd  = int(np.sum(evals_odd > 0))
    
    # Negative-sector ratio
    n_neg_even = int(np.sum(evals_even < 0))
    neg_even = evals_even[:n_neg_even]
    neg_odd  = evals_odd[:n_neg_even]
    neg_ratio = neg_even / neg_odd
    N_neg = len(neg_ratio)
    
    # FFT of ratio
    centered = neg_ratio - np.mean(neg_ratio)
    fft = np.fft.rfft(centered)
    power = np.abs(fft)**2
    
    # Top peaks (skip DC = index 0)
    top_k_idx = np.argsort(power[1:])[::-1][:30] + 1
    
    print(f"\n{'='*70}")
    print(f"  m = {m:>6}  ({label})")
    print(f"  phi(m) = {phi_m}, block = {n}, time = {elapsed:.2f}s")
    print(f"  D_odd  max eigenvalue = {max_odd:.10f}  (target: {-SQRT2_INV:.10f})")
    print(f"  D_odd  deficit from -1/sqrt(2) = {max_odd - (-SQRT2_INV):.2e}")
    print(f"  D_even Perron root = {perron:.4f}")
    print(f"  D_even positive count = {n_pos_even}  (expect 1)")
    print(f"  D_odd  positive count = {n_pos_odd}   (expect 0)")
    print(f"{'='*70}")
    
    return {
        'm': m, 'label': label, 'phi_m': phi_m, 'n': n,
        'max_odd': max_odd, 'perron': perron,
        'n_pos_even': n_pos_even, 'n_pos_odd': n_pos_odd,
        'neg_ratio': neg_ratio, 'power': power, 'N_neg': N_neg,
        'top_k': top_k_idx, 'evals_even': evals_even, 'evals_odd': evals_odd,
    }


# ============================================================
# RUN ALL PRIMORIALS
# ============================================================
primorials = [
    (30,    "2*3*5",       5),
    (210,   "2*3*5*7",     7),
    (2310,  "2*3*5*7*11",  11),
    (30030, "2*3*5*7*11*13", 13),
]

results = {}
for m, label, p_new in primorials:
    results[m] = compute_all(m, label)
    results[m]['p_new'] = p_new
    results[m]['p_new_mod4'] = p_new % 4  # 1 = Even sector, 3 = Odd sector


# ============================================================
# THEOREM A: BOUNDARY SATURATION
# ============================================================
print(f"\n{'#'*70}")
print("  THEOREM A: BOUNDARY SATURATION")
print(f"  max eigenvalue of D_odd -> -1/sqrt(2) = {-SQRT2_INV:.10f}")
print(f"{'#'*70}")

print(f"\n  {'m':>8} {'max_odd':>16} {'-1/sqrt(2)':>16} {'deficit':>14} {'converging?':>12}")
prev_deficit = None
for m, _, _ in primorials:
    r = results[m]
    deficit = r['max_odd'] - (-SQRT2_INV)
    converging = ""
    if prev_deficit is not None:
        if abs(deficit) < abs(prev_deficit):
            converging = "YES"
        else:
            converging = "NO"
    prev_deficit = deficit
    print(f"  {m:>8} {r['max_odd']:>16.10f} {-SQRT2_INV:>16.10f} {deficit:>14.2e} {converging:>12}")

# Check: is the convergence from below?
print(f"\n  All values < -1/sqrt(2)? ", end="")
all_below = all(results[m]['max_odd'] < -SQRT2_INV for m, _, _ in primorials)
print("YES (converging from below)" if all_below else "NO — check data")

# m=210, 2310, 30030 should match to 7+ digits
m210_digit_match = abs(results[210]['max_odd'] - results[2310]['max_odd']) < 1e-7
print(f"  m=210 vs m=2310 match to 7 digits: {'YES' if m210_digit_match else 'NO'}")
print(f"    delta = {abs(results[210]['max_odd'] - results[2310]['max_odd']):.2e}")


# ============================================================
# THEOREM B: PERRON GROWTH BY p(p-1)
# ============================================================
print(f"\n{'#'*70}")
print("  THEOREM B: PERRON GROWTH")
print(f"  Perron(m_k) / Perron(m_{{k-1}}) -> p_k * (p_k - 1)")
print(f"{'#'*70}")

print(f"\n  {'step':>20} {'p_new':>6} {'p(p-1)':>8} {'Perron_k':>14} {'Perron_{k-1}':>14} {'ratio':>10} {'error %':>10}")

steps = [
    (210,   30,    7),
    (2310,  210,   11),
    (30030, 2310,  13),
]

for m_k, m_prev, p_new in steps:
    perron_k = results[m_k]['perron']
    perron_prev = results[m_prev]['perron']
    ratio = perron_k / perron_prev
    predicted = p_new * (p_new - 1)
    error_pct = 100.0 * abs(ratio - predicted) / predicted
    
    print(f"  {m_prev:>8} -> {m_k:<8} {p_new:>6} {predicted:>8} "
          f"{perron_k:>14.4f} {perron_prev:>14.4f} {ratio:>10.4f} {error_pct:>10.4f}%")

# Check asymptotic product formula
print(f"\n  Product formula check:")
print(f"    Perron(30) = {results[30]['perron']:.4f}")
product_from_30 = results[30]['perron']
for m_k, m_prev, p_new in steps:
    product_from_30 *= p_new * (p_new - 1)
    actual = results[m_k]['perron']
    error_pct = 100.0 * abs(product_from_30 - actual) / actual
    print(f"    Predicted Perron({m_k}) = {product_from_30:.4f}, Actual = {actual:.4f}, error = {error_pct:.4f}%")

# What is the base constant C?
# Perron(m) ~ C * prod_{p|m, p odd} p(p-1)
prod_all = 1
for p in [3, 5]:  # primes dividing 30 that are odd
    prod_all *= p * (p - 1)
C_base = results[30]['perron'] / prod_all
print(f"\n  Base constant C = Perron(30) / prod_{{p|30, odd}} p(p-1)")
print(f"    prod(3*2 * 5*4) = {prod_all}")
print(f"    C = {results[30]['perron']:.6f} / {prod_all} = {C_base:.6f}")

# Verify C for higher levels
for m_k in [210, 2310, 30030]:
    if m_k == 210:
        prod_all_k = prod_all * 7 * 6
    elif m_k == 2310:
        prod_all_k = prod_all * 7 * 6 * 11 * 10
    elif m_k == 30030:
        prod_all_k = prod_all * 7 * 6 * 11 * 10 * 13 * 12
    C_k = results[m_k]['perron'] / prod_all_k
    print(f"    C at m={m_k}: Perron/{prod_all_k} = {C_k:.6f}")

# Connection to phi(p^2) = p(p-1)
print(f"\n  Note: p(p-1) = phi(p^2). The Perron root grows as the product of")
print(f"  the multiplicative group orders mod p^2.")


# ============================================================
# PARITY ALTERNATION (DOUBLE HELIX)
# ============================================================
print(f"\n{'#'*70}")
print("  DOUBLE HELIX: PARITY ALTERNATION")
print(f"{'#'*70}")

# Parity classification
print(f"\n  Parity classification of new primes:")
print(f"  {'m':>8} {'p_new':>6} {'p mod 4':>8} {'sector':>10}")
for m, _, p_new in primorials:
    mod4 = p_new % 4
    sector = "Even (1)" if mod4 == 1 else "Odd (3)"
    print(f"  {m:>8} {p_new:>6} {mod4:>8} {sector:>10}")

# For each m >= 210, find dominant non-DC peak and check which primorial it maps to
print(f"\n  Dominant peaks and parity matching:")
print(f"  {'m':>8} {'p_new':>6} {'parity':>8} {'dom k':>6} {'period':>8} "
      f"{'maps to':>12} {'prev same?':>12}")

parity_history = {}  # parity -> list of (m, p_new)
for m, _, p_new in primorials:
    mod4 = p_new % 4
    if mod4 not in parity_history:
        parity_history[mod4] = []
    parity_history[mod4].append((m, p_new))

for m, label, p_new in primorials:
    if m == 30:
        continue  # base case, skip
    
    r = results[m]
    dom_k = r['top_k'][0]  # top-1 non-DC peak
    N = r['N_neg']
    period = N / dom_k
    
    # Which primorial level does this k map to?
    # k = N / subgroup_index, where subgroup_index = phi(m) / phi(m_j)
    # So phi(m_j) = phi(m) * k / N... no.
    # subgroup_index = N / k (approx)
    # phi(m_j) = phi(m) / (2 * subgroup_index) ... 
    # Actually: N_neg = phi(m)/2 - 1 (approx phi(m)/2)
    # k_pred = N_neg / (phi(m)/phi(m_j)) = phi(m_j)/2 * (N_neg / (phi(m)/2))
    # Simpler: period = N/k. The subgroup index = phi(m)/phi(m_j).
    # If k maps to m_j, then k * (phi(m)/phi(m_j)) ≈ N, i.e., period ≈ phi(m)/phi(m_j)/2
    
    # Just identify by checking each level
    best_match = None
    best_error = float('inf')
    phi_m = r['phi_m']
    
    level_map = [(6, 2), (30, 8), (210, 48), (2310, 480)]
    for m_j, phi_j in level_map:
        if m_j >= m:
            break
        sub_idx = (phi_m // 2) // (phi_j // 2) if phi_j > 2 else (phi_m // 2)
        # Actually sub_idx for the half-blocks:
        sub_idx = phi_m // phi_j
        pred_k = round(N / sub_idx) if sub_idx > 0 else 0
        if pred_k > 0 and abs(pred_k - dom_k) < best_error:
            best_error = abs(pred_k - dom_k)
            best_match = (m_j, pred_k)
    
    mod4 = p_new % 4
    parity_label = "Even(1)" if mod4 == 1 else "Odd(3)"
    match_str = f"m={best_match[0]}" if best_match else "?"
    
    # Check: does the matched level have the same parity?
    matched_m = best_match[0] if best_match else 0
    matched_p = None
    for m2, _, p2 in primorials:
        if m2 == matched_m:
            matched_p = p2
            break
    
    same_parity = ""
    if matched_p is not None:
        same_parity = "YES" if (matched_p % 4) == mod4 else "NO"
    
    print(f"  {m:>8} {p_new:>6} {parity_label:>8} {dom_k:>6} {period:>8.1f} "
          f"{match_str:>12} {same_parity:>12}")


# ============================================================
# DETAILED FFT COMPARISON: m=2310 vs m=30030
# ============================================================
print(f"\n{'#'*70}")
print("  FFT POWER SPECTRUM: m=2310 vs m=30030")
print(f"{'#'*70}")

for m_val in [2310, 30030]:
    r = results[m_val]
    p_new = r['p_new']
    mod4 = r['p_new_mod4']
    parity = "Even (p=1 mod 4)" if mod4 == 1 else "Odd (p=3 mod 4)"
    
    print(f"\n  m={m_val}, added p={p_new}, {parity}")
    print(f"  {'Rank':>4} {'k':>6} {'Power':>12} {'Period':>10} {'Notes':>30}")
    
    for rank_i, k in enumerate(r['top_k'][:15]):
        pwr = r['power'][k]
        N = r['N_neg']
        period = N / k
        
        # Annotate
        notes = []
        # Check if k maps to a primorial level
        phi_m = r['phi_m']
        for m_j, phi_j in [(30, 8), (210, 48), (2310, 480)]:
            if m_j >= m_val:
                break
            sub_idx = phi_m // phi_j
            pred_k = round(N / sub_idx)
            if abs(pred_k - k) <= 1:
                notes.append(f"m={m_j} level")
        
        # Prime factor decomposition
        if k > 1:
            factors = []
            kk = k
            for p in [2, 3, 5, 7, 11, 13]:
                while kk % p == 0:
                    factors.append(str(p))
                    kk //= p
            if kk > 1:
                factors.append(str(kk))
            if factors:
                notes.append("=" + "*".join(factors))
        
        # Parity check
        if k == 22:
            notes.append("2*11 ANOMALY")
        
        note_str = " | ".join(notes) if notes else ""
        print(f"  {rank_i+1:>4} {k:>6} {pwr:>12.4f} {period:>10.2f} {note_str:>30}")


# ============================================================
# k=22 DEEP DIVE
# ============================================================
print(f"\n{'#'*70}")
print("  k=22 ANOMALY: PARITY CROSS-TALK")
print(f"{'#'*70}")

print(f"\n  Hypothesis: k=22 = 2*11 is the crushed resonance from")
print(f"  the previous Odd-parity level (m=2310, p=11).")
print(f"  At m=30030 (Even prime p=13), the primary resonance snaps to m=30 (k=4)")
print(f"  but the m=2310 topology persists as k=22 secondary harmonic.")

for m_val in [210, 2310, 30030]:
    r = results[m_val]
    N = r['N_neg']
    power = r['power']
    
    print(f"\n  m={m_val} (N={N}):")
    for k_test in [4, 8, 22, 24]:
        if k_test < len(power):
            pwr = power[k_test]
            rank = int(np.sum(power[1:] > pwr)) + 1
            print(f"    k={k_test:>3}: power={pwr:>12.4f}, rank={rank:>4}")

# Additional: check k=2*p for each entered prime
print(f"\n  Checking k = 2*p_entered for cross-talk signature:")
entered_primes = [5, 7, 11, 13]
for m_val in [210, 2310, 30030]:
    r = results[m_val]
    N = r['N_neg']
    power = r['power']
    print(f"\n  m={m_val} (N={N}):")
    for p in entered_primes:
        k_test = 2 * p
        if k_test < len(power):
            pwr = power[k_test]
            rank = int(np.sum(power[1:] > pwr)) + 1
            in_m = "in m" if p <= max([pp for pp in [2,3,5,7,11,13] if m_val % pp == 0]) else "not in m"
            print(f"    k=2*{p:>2}={k_test:>3}: power={pwr:>10.4f}, rank={rank:>4}  ({in_m})")


# ============================================================
# VISUALIZATION
# ============================================================
print(f"\n{'='*70}")
print("GENERATING FIGURES")
print(f"{'='*70}")

outdir = os.path.dirname(os.path.abspath(__file__))

# Figure 1: Boundary Saturation (Theorem A)
fig1, axes1 = plt.subplots(1, 2, figsize=(14, 5))
fig1.suptitle("Theorem A: Boundary Saturation — max λ(D_odd) → −1/√2", fontsize=14, fontweight='bold')

# Panel 1: Convergence
ms = [30, 210, 2310, 30030]
max_odds = [results[m]['max_odd'] for m in ms]
ax = axes1[0]
ax.plot(range(len(ms)), max_odds, 'bo-', markersize=10, linewidth=2, label='max λ(D_odd)')
ax.axhline(-SQRT2_INV, color='red', linestyle='--', linewidth=2, label=f'−1/√2 = {-SQRT2_INV:.6f}')
ax.set_xticks(range(len(ms)))
ax.set_xticklabels([str(m) for m in ms])
ax.set_xlabel('Primorial m')
ax.set_ylabel('max eigenvalue of D_odd')
ax.set_title('Convergence to −1/√2')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 2: Deficit on log scale
deficits = [abs(results[m]['max_odd'] - (-SQRT2_INV)) for m in ms]
ax = axes1[1]
ax.semilogy(range(len(ms)), deficits, 'rs-', markersize=10, linewidth=2)
ax.set_xticks(range(len(ms)))
ax.set_xticklabels([str(m) for m in ms])
ax.set_xlabel('Primorial m')
ax.set_ylabel('|max λ(D_odd) − (−1/√2)|')
ax.set_title('Deficit (log scale)')
ax.grid(True, alpha=0.3)

fig1.tight_layout()
fig1.savefig(os.path.join(outdir, 'theorem_A_boundary_saturation.png'), dpi=150)
print("  Saved: theorem_A_boundary_saturation.png")

# Figure 2: Perron Growth (Theorem B)
fig2, axes2 = plt.subplots(1, 2, figsize=(14, 5))
fig2.suptitle("Theorem B: Perron Growth — ratio → p(p−1) = φ(p²)", fontsize=14, fontweight='bold')

# Panel 1: Perron root (log scale)
perrons = [results[m]['perron'] for m in ms]
ax = axes2[0]
ax.semilogy(range(len(ms)), perrons, 'go-', markersize=10, linewidth=2)
for i, (m, p) in enumerate(zip(ms, perrons)):
    ax.annotate(f'{p:.0f}', (i, p), textcoords="offset points", xytext=(10, 5))
ax.set_xticks(range(len(ms)))
ax.set_xticklabels([str(m) for m in ms])
ax.set_xlabel('Primorial m')
ax.set_ylabel('Perron root of D_even')
ax.set_title('Perron Root Growth (log scale)')
ax.grid(True, alpha=0.3)

# Panel 2: Ratio vs p(p-1)
step_ms = [210, 2310, 30030]
step_ps = [7, 11, 13]
ratios = []
predicted = []
for m_k, p_new in zip(step_ms, step_ps):
    m_prev = ms[ms.index(m_k) - 1]
    ratios.append(results[m_k]['perron'] / results[m_prev]['perron'])
    predicted.append(p_new * (p_new - 1))

ax = axes2[1]
x = range(len(step_ms))
width = 0.35
bars1 = ax.bar([xi - width/2 for xi in x], ratios, width, label='Actual ratio', color='steelblue')
bars2 = ax.bar([xi + width/2 for xi in x], predicted, width, label='p(p−1)', color='salmon')
ax.set_xticks(x)
ax.set_xticklabels([f'{ms[ms.index(m)-1]}→{m}\np={p}' for m, p in zip(step_ms, step_ps)])
ax.set_ylabel('Ratio')
ax.set_title('Perron Ratio vs p(p−1) Prediction')
ax.legend()

# Add error % labels
for i, (r, p) in enumerate(zip(ratios, predicted)):
    err = abs(r - p) / p * 100
    ax.text(i, max(r, p) + 2, f'{err:.3f}%', ha='center', fontsize=9, color='darkred')

ax.grid(True, alpha=0.3, axis='y')

fig2.tight_layout()
fig2.savefig(os.path.join(outdir, 'theorem_B_perron_growth.png'), dpi=150)
print("  Saved: theorem_B_perron_growth.png")

# Figure 3: Double Helix — FFT comparison m=2310 vs m=30030
fig3, axes3 = plt.subplots(2, 1, figsize=(14, 8), sharex=False)
fig3.suptitle("Double Helix: Parity Alternation in Dominant Standing Waves", 
              fontsize=14, fontweight='bold')

for idx, m_val in enumerate([2310, 30030]):
    r = results[m_val]
    ax = axes3[idx]
    N = r['N_neg']
    power = r['power']
    p_new = r['p_new']
    mod4 = r['p_new_mod4']
    parity = "Even (1 mod 4)" if mod4 == 1 else "Odd (3 mod 4)"
    
    # Plot power spectrum up to k=50
    k_max = min(50, len(power) - 1)
    ks = np.arange(1, k_max + 1)
    ax.bar(ks, [power[k] for k in ks], color='gray', alpha=0.5, width=0.8)
    
    # Highlight key peaks
    # m=30 level peak
    phi_m = r['phi_m']
    k_m30 = round(N / (phi_m // 8))  # subgroup index phi(m)/phi(30)
    if 0 < k_m30 <= k_max:
        ax.bar(k_m30, power[k_m30], color='blue', alpha=0.8, width=0.8, 
               label=f'm=30 shadow (k={k_m30})')
    
    # m=210 level peak
    if m_val >= 2310:
        k_m210 = round(N / (phi_m // 48))
        if 0 < k_m210 <= k_max:
            ax.bar(k_m210, power[k_m210], color='green', alpha=0.8, width=0.8,
                   label=f'm=210 shadow (k={k_m210})')
    
    # k=22 anomaly
    if 22 <= k_max and m_val >= 2310:
        ax.bar(22, power[22], color='red', alpha=0.8, width=0.8,
               label=f'k=22 (2×11 anomaly)')
    
    # m=2310 level peak (only for m=30030)
    if m_val == 30030:
        k_m2310 = round(N / (phi_m // 480))
        if 0 < k_m2310 <= k_max:
            ax.bar(k_m2310, power[k_m2310], color='purple', alpha=0.8, width=0.8,
                   label=f'm=2310 shadow (k={k_m2310})')
    
    ax.set_ylabel('Spectral Power')
    ax.set_title(f'm={m_val}: added p={p_new} [{parity}]', fontsize=12)
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3, axis='y')

axes3[1].set_xlabel('Frequency k')
fig3.tight_layout()
fig3.savefig(os.path.join(outdir, 'double_helix_parity.png'), dpi=150)
print("  Saved: double_helix_parity.png")


# Figure 4: Complete summary — 4 panels
fig4 = plt.figure(figsize=(16, 12))
gs = GridSpec(2, 2, figure=fig4, hspace=0.3, wspace=0.3)
fig4.suptitle("Spectral Fracture: The New Math", fontsize=16, fontweight='bold')

# Panel A: Boundary saturation
ax = fig4.add_subplot(gs[0, 0])
ax.plot(range(len(ms)), max_odds, 'bo-', markersize=10, linewidth=2)
ax.axhline(-SQRT2_INV, color='red', linestyle='--', linewidth=2, label=f'−1/√2')
ax.set_xticks(range(len(ms)))
ax.set_xticklabels([str(m) for m in ms], fontsize=9)
ax.set_xlabel('Primorial m')
ax.set_ylabel('max λ(D_odd)')
ax.set_title('A. Boundary Saturation: max λ(D_odd) → −1/√2')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel B: Perron growth
ax = fig4.add_subplot(gs[0, 1])
ax.semilogy(range(len(ms)), perrons, 'go-', markersize=10, linewidth=2, label='Actual Perron')

# Overlay predicted from product formula
pred_perron = [results[30]['perron']]
for p_new in [7, 11, 13]:
    pred_perron.append(pred_perron[-1] * p_new * (p_new - 1))
ax.semilogy(range(len(ms)), pred_perron, 'r^--', markersize=8, linewidth=1.5, label='C × ∏p(p−1)')

ax.set_xticks(range(len(ms)))
ax.set_xticklabels([str(m) for m in ms], fontsize=9)
ax.set_xlabel('Primorial m')
ax.set_ylabel('Perron root')
ax.set_title('B. Perron Growth: ratio → p(p−1)')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel C: FFT m=2310 (Odd parity)
ax = fig4.add_subplot(gs[1, 0])
r = results[2310]
N = r['N_neg']
power = r['power']
k_max = min(50, len(power) - 1)
ks = np.arange(1, k_max + 1)
bars = ax.bar(ks, [power[k] for k in ks], color='gray', alpha=0.5, width=0.8)

k_m30 = round(N / (r['phi_m'] // 8))
k_m210 = round(N / (r['phi_m'] // 48))
if 0 < k_m30 <= k_max:
    ax.bar(k_m30, power[k_m30], color='blue', alpha=0.8, width=0.8, label=f'm=30 (k={k_m30})')
if 0 < k_m210 <= k_max:
    ax.bar(k_m210, power[k_m210], color='green', alpha=0.8, width=0.8, label=f'm=210 (k={k_m210})')
if 22 <= k_max:
    ax.bar(22, power[22], color='red', alpha=0.8, width=0.8, label='k=22')
ax.set_xlabel('Frequency k')
ax.set_ylabel('Spectral Power')
ax.set_title(f'C. m=2310: p=11 [Odd, 3 mod 4]')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3, axis='y')

# Panel D: FFT m=30030 (Even parity)
ax = fig4.add_subplot(gs[1, 1])
r = results[30030]
N = r['N_neg']
power = r['power']
k_max = min(50, len(power) - 1)
ks = np.arange(1, k_max + 1)
bars = ax.bar(ks, [power[k] for k in ks], color='gray', alpha=0.5, width=0.8)

k_m30 = round(N / (r['phi_m'] // 8))
k_m210 = round(N / (r['phi_m'] // 48))
k_m2310 = round(N / (r['phi_m'] // 480))
if 0 < k_m30 <= k_max:
    ax.bar(k_m30, power[k_m30], color='blue', alpha=0.8, width=0.8, label=f'm=30 (k={k_m30})')
if 0 < k_m210 <= k_max:
    ax.bar(k_m210, power[k_m210], color='green', alpha=0.8, width=0.8, label=f'm=210 (k={k_m210})')
if 22 <= k_max:
    ax.bar(22, power[22], color='red', alpha=0.8, width=0.8, label='k=22')
if 0 < k_m2310 <= k_max:
    ax.bar(k_m2310, power[k_m2310], color='purple', alpha=0.8, width=0.8, label=f'm=2310 (k={k_m2310})')
ax.set_xlabel('Frequency k')
ax.set_ylabel('Spectral Power')
ax.set_title(f'D. m=30030: p=13 [Even, 1 mod 4]')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3, axis='y')

fig4.savefig(os.path.join(outdir, 'new_math_summary.png'), dpi=150)
print("  Saved: new_math_summary.png")


# ============================================================
# EXACT RATIO CHECK (Theorem B precision)
# ============================================================
print(f"\n{'#'*70}")
print("  EXACT RATIO CHECK — Is Perron(30030)/Perron(2310) = 156.000...?")
print(f"{'#'*70}")

ratio_exact = results[30030]['perron'] / results[2310]['perron']
print(f"\n  Perron(30030) = {results[30030]['perron']:.10f}")
print(f"  Perron(2310)  = {results[2310]['perron']:.10f}")
print(f"  Ratio = {ratio_exact:.10f}")
print(f"  13 * 12 = {13 * 12}")
print(f"  |Ratio - 156| = {abs(ratio_exact - 156):.10f}")
print(f"  Relative error = {abs(ratio_exact - 156)/156 * 100:.8f}%")

ratio_1110 = results[2310]['perron'] / results[210]['perron']
print(f"\n  Perron(2310) = {results[2310]['perron']:.10f}")
print(f"  Perron(210)  = {results[210]['perron']:.10f}")
print(f"  Ratio = {ratio_1110:.10f}")
print(f"  11 * 10 = {11 * 10}")
print(f"  |Ratio - 110| = {abs(ratio_1110 - 110):.10f}")
print(f"  Relative error = {abs(ratio_1110 - 110)/110 * 100:.8f}%")

ratio_76 = results[210]['perron'] / results[30]['perron']
print(f"\n  Perron(210) = {results[210]['perron']:.10f}")
print(f"  Perron(30)  = {results[30]['perron']:.10f}")
print(f"  Ratio = {ratio_76:.10f}")
print(f"  7 * 6 = {7 * 6}")
print(f"  |Ratio - 42| = {abs(ratio_76 - 42):.10f}")
print(f"  Relative error = {abs(ratio_76 - 42)/42 * 100:.8f}%")


# ============================================================
# CHIRALITY CONNECTION
# ============================================================
print(f"\n{'#'*70}")
print("  CHIRALITY: CONNECTION TO BOLTZMANN PAPER §5.3")
print(f"{'#'*70}")

print(f"\n  The Boltzmann paper found that transitions to columns {{7,11}} are")
print(f"  enhanced and {{23,19}} are suppressed (7+23=30, 11+19=30).")
print(f"  This is an Even/Odd chirality in the residue group.")
print(f"")
print(f"  The Double Helix says the SAME parity structure governs the")
print(f"  eigenvalue spectrum. The primes mod 4 determine which strand")
print(f"  of the helix dominates at each primorial level.")
print(f"")
print(f"  At m=30: columns 7 (3 mod 4), 11 (3 mod 4) -> Odd sector enhanced")
print(f"  At m=30: columns 19 (3 mod 4), 23 (3 mod 4) -> Odd sector suppressed")  
print(f"  Wait — 7,11,19,23 are ALL 3 mod 4.")
print(f"  The chirality is NOT 1-vs-3 mod 4. It's positional: small vs large.")
print(f"")
print(f"  More precisely: columns < m/2 vs columns > m/2.")
print(f"  {{1,7,11,13}} are < 15 (m/2).")  
print(f"  {{17,19,23,29}} are > 15.")
print(f"  Enhanced: {{7,11}} = middle of the lower half.")
print(f"  Suppressed: {{23,19}} = their palindromic mirrors.")
print(f"  This IS the palindromic D_odd structure!")

print(f"\n{'='*70}")
print("ALL TESTS COMPLETE")
print(f"{'='*70}")
