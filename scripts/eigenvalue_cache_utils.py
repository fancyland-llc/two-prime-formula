"""
eigenvalue_cache_utils.py — Load/save cached eigenvalue data

Usage:
    from eigenvalue_cache_utils import load_cache, save_to_cache, get_eigenvalue, get_deficit

    cache = load_cache()
    L = get_eigenvalue(cache, 2310)    # mpmath value at 50 digits
    d = get_deficit(cache, 2310)       # mpmath deficit value
    
    # After new computation:
    save_to_cache(cache, m=9699690, p_new=19, N=552960, 
                  max_ev="-0.7070431...", deficit="6.365...e-5",
                  precision="float64", extra={"time": 7200})
"""

import json
import os
import mpmath

CACHE_FILE = os.path.join(os.path.dirname(__file__), "eigenvalue_cache.json")

def load_cache():
    with open(CACHE_FILE, "r") as f:
        return json.load(f)

def save_cache(cache):
    with open(CACHE_FILE, "w") as f:
        json.dump(cache, f, indent=2)

def get_eigenvalue(cache, m, as_mpmath=True):
    """Get the max eigenvalue of D_odd(m) from cache."""
    key = f"m={m}"
    if key not in cache:
        raise KeyError(f"No cached data for {key}")
    val = cache[key]["max_eigenvalue"]
    if as_mpmath:
        return mpmath.mpf(val)
    return float(val)

def get_deficit(cache, m, as_mpmath=True):
    """Get the deficit δ(m) = max_ev + 1/√2 from cache."""
    key = f"m={m}"
    if key not in cache:
        raise KeyError(f"No cached data for {key}")
    val = cache[key]["deficit"]
    if as_mpmath:
        return mpmath.mpf(val)
    return float(val)

def get_neg_inv_sqrt2(cache, as_mpmath=True):
    val = cache["neg_inv_sqrt2"]
    if as_mpmath:
        return mpmath.mpf(val)
    return float(val)

def save_to_cache(cache, m, p_new, N, max_ev, deficit, precision, extra=None):
    """Add a new m-level to the cache and write to disk."""
    key = f"m={m}"
    entry = {
        "m": m,
        "p_new": p_new,
        "N": N,
        "precision": precision,
        "max_eigenvalue": str(max_ev),
        "deficit": str(deficit),
    }
    if extra:
        entry.update(extra)
    cache[key] = entry
    save_cache(cache)
    print(f"  Saved {key} to cache ({precision})")

def list_cached_levels(cache):
    """List all cached primorial levels."""
    levels = []
    for key in cache:
        if key.startswith("m="):
            m = cache[key]["m"]
            levels.append(m)
    return sorted(levels)

def print_summary(cache):
    """Print a summary of all cached data."""
    levels = list_cached_levels(cache)
    print(f"Cached primorial levels: {levels}")
    print(f"{'m':>10} {'N':>6} {'p_new':>5} {'max eigenvalue':>30} {'deficit':>25} {'precision'}")
    for m in levels:
        key = f"m={m}"
        d = cache[key]
        ev = d["max_eigenvalue"][:25] + "..." if len(d["max_eigenvalue"]) > 25 else d["max_eigenvalue"]
        df = d["deficit"][:20] + "..." if len(d["deficit"]) > 20 else d["deficit"]
        print(f"{m:>10} {d['N']:>6} {d['p_new']:>5} {ev:>30} {df:>25} {d['precision']}")


if __name__ == "__main__":
    cache = load_cache()
    print_summary(cache)
