"""
double_helix_510510.py — Third data point for the Double Helix parity observation.

m = 510510 = 2*3*5*7*11*13*17
p_new = 17, 17 mod 4 = 1 => Even parity

Same-parity ancestors (p mod 4 = 1):
  m=30    (p=5),  phi=8
  m=30030 (p=13), phi=5760

Different-parity ancestors (p mod 4 = 3):
  m=210   (p=7),  phi=48
  m=2310  (p=11), phi=480

Prediction: same-parity shadow (nearest = m=30030) > diff-parity shadow (strongest of m=210, m=2310)

Requires: ~36 GB RAM, ~2 hours (two 46080x46080 eigendecompositions).
Saves eigenvalues to .npy files for reuse.
"""
import numpy as np
from math import gcd
import time
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

def build_blocks_510510():
    """Build D_even and D_odd for m=510510. Memory-efficient: shares distance computation."""
    m = 510510
    print(f"Building coprime residues for m={m}...")
    t0 = time.time()
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    phi_m = len(coprimes)
    pairs = [a for a in coprimes if 2*a < m]
    n = len(pairs)
    print(f"  phi(m) = {phi_m}, block size N = {n}, build residues: {time.time()-t0:.1f}s")

    print(f"Building {n}x{n} distance matrices...")
    t0 = time.time()
    reps = np.array(pairs, dtype=np.int64)
    ai = reps[:, None]
    aj = reps[None, :]

    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    del diff

    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    del s, s_mod, ai, aj, reps

    print(f"  Distance arrays built in {time.time()-t0:.1f}s")

    # Build both blocks from shared distance arrays
    D_even = (d_diff + d_sum).astype(np.float64)
    D_odd  = (d_diff - d_sum).astype(np.float64)
    del d_diff, d_sum

    print(f"  D_even and D_odd built. Shape: {D_even.shape}")
    return D_even, D_odd, phi_m, n

def main():
    m = 510510
    p_new = 17
    phi_m_expected = 92160
    n_expected = 46080

    evals_even_path = os.path.join(SCRIPT_DIR, "evals_even_510510.npy")
    evals_odd_path  = os.path.join(SCRIPT_DIR, "evals_odd_510510.npy")

    # Check for cached eigenvalues
    if os.path.exists(evals_even_path) and os.path.exists(evals_odd_path):
        print("Loading cached eigenvalues from .npy files...")
        evals_even = np.load(evals_even_path)
        evals_odd  = np.load(evals_odd_path)
        phi_m = phi_m_expected
        n = n_expected
        print(f"  Loaded {len(evals_even)} D_even and {len(evals_odd)} D_odd eigenvalues.")
    else:
        D_even, D_odd, phi_m, n = build_blocks_510510()
        assert n == n_expected, f"Block size mismatch: {n} != {n_expected}"

        # Eigendecompose D_odd first
        print(f"\nEigendecomposing D_odd ({n}x{n})...")
        t0 = time.time()
        evals_odd = np.linalg.eigvalsh(D_odd)
        elapsed_odd = time.time() - t0
        print(f"  Done in {elapsed_odd:.1f}s ({elapsed_odd/60:.1f} min)")
        del D_odd

        # Save D_odd eigenvalues immediately
        np.save(evals_odd_path, evals_odd)
        print(f"  Saved to {evals_odd_path}")

        # Eigendecompose D_even
        print(f"\nEigendecomposing D_even ({n}x{n})...")
        t0 = time.time()
        evals_even = np.linalg.eigvalsh(D_even)
        elapsed_even = time.time() - t0
        print(f"  Done in {elapsed_even:.1f}s ({elapsed_even/60:.1f} min)")
        del D_even

        # Save D_even eigenvalues
        np.save(evals_even_path, evals_even)
        print(f"  Saved to {evals_even_path}")

    # ================================================================
    # DOUBLE HELIX ANALYSIS
    # ================================================================
    print("\n" + "="*70)
    print("DOUBLE HELIX PARITY ANALYSIS: m=510510, p_new=17 (Even)")
    print("="*70)

    evals_even = np.sort(evals_even)
    evals_odd  = np.sort(evals_odd)

    # Negative-sector eigenvalue ratio
    n_neg = int(np.sum(evals_even < 0))
    neg_even = evals_even[:n_neg]
    neg_odd  = evals_odd[:n_neg]
    neg_ratio = neg_even / neg_odd
    N_neg = len(neg_ratio)
    print(f"\nN_neg = {N_neg} negative eigenvalues")

    # FFT of centered ratio
    centered = neg_ratio - np.mean(neg_ratio)
    fft = np.fft.rfft(centered)
    power = np.abs(fft)**2

    # Top 20 peaks
    top_k = np.argsort(power[1:])[::-1][:20] + 1
    print(f"\nTop 20 FFT peaks:")
    print(f"  {'rank':>4} {'k':>6} {'power':>12} {'period':>10}")
    for i, k in enumerate(top_k):
        print(f"  {i+1:>4} {k:>6} {power[k]:>12.4e} {N_neg/k:>10.2f}")

    # Ancestor shadow analysis
    print(f"\n--- Ancestor Shadow Peaks ---")
    ancestors = [
        (30,    5,  8),
        (210,   7,  48),
        (2310,  11, 480),
        (30030, 13, 5760),
    ]

    cur_parity = p_new % 4  # 17 % 4 = 1 (Even)
    same_parity_best = 0.0
    diff_parity_best = 0.0
    same_parity_k = None
    diff_parity_k = None
    same_parity_anc = None
    diff_parity_anc = None

    for anc_m, anc_p, anc_phi in ancestors:
        k_shadow = round(N_neg * anc_phi / phi_m)
        if k_shadow < 1 or k_shadow >= len(power):
            print(f"  m={anc_m} (p={anc_p}): shadow k={k_shadow} out of range, SKIPPED")
            continue

        pwr = power[k_shadow]
        anc_parity = anc_p % 4
        is_same = (anc_parity == cur_parity)
        label = "Same" if is_same else "Diff"

        # Get rank
        rank = int(np.sum(power[1:] > pwr)) + 1

        print(f"  m={anc_m:>5} (p={anc_p:>2}, {label:>4} parity) -> "
              f"k={k_shadow:>5}, power={pwr:.4e}, rank={rank}")

        if is_same and pwr > same_parity_best:
            same_parity_best = pwr
            same_parity_k = k_shadow
            same_parity_anc = (anc_m, anc_p)
        elif not is_same and pwr > diff_parity_best:
            diff_parity_best = pwr
            diff_parity_k = k_shadow
            diff_parity_anc = (anc_m, anc_p)

    print(f"\n--- VERDICT ---")
    print(f"  p_new = {p_new}, parity class = {'Even' if cur_parity == 1 else 'Odd'}")
    print(f"  Best same-parity shadow: k={same_parity_k} (ancestor m={same_parity_anc}), power={same_parity_best:.4e}")
    print(f"  Best diff-parity shadow: k={diff_parity_k} (ancestor m={diff_parity_anc}), power={diff_parity_best:.4e}")

    if same_parity_best > diff_parity_best:
        ratio = same_parity_best / diff_parity_best if diff_parity_best > 0 else float('inf')
        print(f"  [PASS] Same-parity shadow DOMINATES by factor {ratio:.2f}x")
    else:
        ratio = diff_parity_best / same_parity_best if same_parity_best > 0 else float('inf')
        print(f"  [FAIL] Different-parity shadow is stronger by factor {ratio:.2f}x")

    # Also check specific k values for the paper
    print(f"\n--- Specific k values ---")
    for check_k in [1, 2, 4, 24, 48, 240, 2880]:
        if check_k < len(power):
            rank = int(np.sum(power[1:] > power[check_k])) + 1
            print(f"  k={check_k:>5}: power={power[check_k]:.4e}, rank={rank}")

    print(f"\ndouble_helix_510510.py complete.")

if __name__ == "__main__":
    main()
