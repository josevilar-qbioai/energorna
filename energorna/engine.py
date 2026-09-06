"""
energorna.engine — glass-box observable of local PERIODICITY LOSS in the nearest-neighbor
stacking energy profile, for repeat-expansion disorders.

Self-contained (numpy-only). No ViennaRNA / GPU / API / wet-lab. Every number is traceable.
The central observable is the loss of autocorrelation (at lag = motif period) of the
nearest-neighbor stacking free-energy profile (Turner RNA parameters).

Public API:
    stacking_profile(seq)                  -> per-position stacking profile Φ (kcal/mol)
    calibrate_lag(unit)                    -> motif period (optimal ACF lag)
    periodicity_loss(seq, unit|lag)        -> global scalar: 1 - ACF_period(Φ)
    periodicity_profile(seq)               -> (relative_pos, local_loss) per window
    periodicity_loss_3prime(seq)           -> 3'-weighted scalar
    n_interruptions(seq, unit)             -> COUNT baseline (# interruptions)
    fragmentation_index(seq, unit)         -> FRAGMENTATION baseline (1 - Σ run^α / n^α)

Turner (RNA) nearest-neighbor stacking parameters; keys stored as DNA (T≡U).
Source: Turner 2004 / NNDB.
"""
import numpy as np

STACKING_TURNER = {
    'AA': -0.93, 'AT': -1.10, 'AG': -2.08, 'AC': -2.24,
    'TA': -1.33, 'TT': -0.93, 'TG': -2.35, 'TC': -2.11,
    'GA': -2.35, 'GT': -2.24, 'GG': -3.26, 'GC': -3.42,
    'CA': -2.11, 'CT': -2.08, 'CG': -2.36, 'CC': -3.26,
}


def stacking_profile(seq):
    """Nearest-neighbor stacking energy profile (Turner), one value per position."""
    s = seq.upper().replace('U', 'T')
    n = len(s)
    bonds = np.array([STACKING_TURNER.get(s[i:i+2], 0.0) for i in range(n - 1)])
    prof = np.zeros(n)
    if n == 1:
        return prof
    prof[0], prof[-1] = bonds[0], bonds[-1]
    for i in range(1, n - 1):
        prof[i] = (bonds[i-1] + bonds[i]) / 2
    return prof


def _acf(x, lag):
    """Autocorrelation of x at a given lag."""
    x = np.asarray(x, float)
    if len(x) <= lag + 1 or x.std() == 0:
        return 1.0
    x = x - x.mean()
    return float(np.corrcoef(x[:-lag], x[lag:])[0, 1])


def calibrate_lag(unit, lo=2, hi=8):
    """Motif period = lag (lo..hi) maximizing the ACF of the pure repeat.

    Trinucleotides (CTG, CAG, CGG) -> 3; tetranucleotide (CCTG) -> 4.
    """
    prof = stacking_profile(unit * 40)
    scores = {L: _acf(prof, L) for L in range(lo, hi + 1)}
    return max(scores, key=lambda L: scores[L])


def periodicity_loss(seq, unit=None, lag=None):
    """Global scalar: 1 - ACF at lag=period. If `unit`, calibrate the lag; else lag=3."""
    if lag is None:
        lag = calibrate_lag(unit) if unit else 3
    return 1 - _acf(stacking_profile(seq), lag)


def periodicity_profile(seq, unit=None, lag=None, win=21, step=3):
    """Position-resolved profile of the local periodicity loss.

    Returns (pos, val): pos in [0,1] (0=5', 1=3'), val = 1 - ACF_period per window.
    """
    if lag is None:
        lag = calibrate_lag(unit) if unit else 3
    prof = stacking_profile(seq)
    pos, val = [], []
    for i in range(0, len(prof) - win, step):
        pos.append((i + win / 2) / len(prof))
        val.append(1 - _acf(prof[i:i+win], lag))
    return np.array(pos), np.array(val)


def periodicity_loss_3prime(seq, unit=None, lag=None, win=21, step=3):
    """Periodicity loss weighted toward the 3' end (linear weight 0->1 from 5'->3')."""
    pos, val = periodicity_profile(seq, unit, lag, win, step)
    return float(np.average(val, weights=pos)) if len(pos) else 0.0


# ── traditional baselines (for benchmarking) ──
def _units(seq, k):
    s = seq.upper().replace('U', 'T')
    return [s[i:i+k] for i in range(0, len(s) - k + 1, k)]


def n_interruptions(seq, unit='CTG'):
    """Number of units that are NOT the pure motif (count baseline)."""
    unit = unit.upper().replace('U', 'T')
    return sum(1 for t in _units(seq, len(unit)) if t != unit)


def n_interruption_blocks(seq, unit='CTG'):
    """Nº de BLOQUES contiguos de interrupción (baseline de conteo FUERTE).

    Añadido 05/09/2026 tras la auditoría de confundidos: en DM1 (n=7) este
    conteo, sin física, empata con periodicity_loss (r=+0,834 vs +0,839).
    Es la base contra la que hay que comparar, no n_interruptions.
    """
    unit = unit.upper().replace('U', 'T')
    is_int = [t != unit for t in _units(seq, len(unit))]
    return sum(1 for i, v in enumerate(is_int) if v and (i == 0 or not is_int[i - 1]))


def fragmentation_index(seq, unit='CTG', alpha=1.6):
    """1 - FI, where FI = Σ(perfect_run)^α / n^α (fragmentation baseline)."""
    unit = unit.upper().replace('U', 'T')
    trip = _units(seq, len(unit))
    n = len(trip)
    runs, cur = [], 0
    for t in trip:
        if t == unit:
            cur += 1
        elif cur:
            runs.append(cur); cur = 0
    if cur:
        runs.append(cur)
    fi = sum(r**alpha for r in runs) / (n**alpha) if n else 0.0
    return 1 - fi
