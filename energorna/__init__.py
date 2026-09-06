"""energorna — glass-box local periodicity-loss observable for repeat-expansion disorders.

Self-contained engine (numpy-only). Turner nearest-neighbor stacking parameters.
Encodes the architecture of repeat interruptions (type and position) as a single scalar.
Honest scope (Sep 2026): on the only quantitative in-house cohort (DM1, n=7) it is
statistically indistinguishable from counting interruption blocks; in SCA1 (n=35) the
observable does not apply because pathogenic alleles are almost all uninterrupted.
"""
__version__ = "0.1.0"

from .engine import (
    stacking_profile,
    calibrate_lag,
    periodicity_loss,
    periodicity_profile,
    periodicity_loss_3prime,
    n_interruptions,
    n_interruption_blocks,
    fragmentation_index,
    STACKING_TURNER,
)

__all__ = [
    "stacking_profile", "calibrate_lag", "periodicity_loss", "periodicity_profile",
    "periodicity_loss_3prime", "n_interruptions", "n_interruption_blocks", "fragmentation_index", "STACKING_TURNER",
]
