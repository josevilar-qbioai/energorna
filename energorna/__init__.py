"""energorna — glass-box local periodicity-loss observable for repeat-expansion disorders.

Self-contained engine (numpy-only). Turner nearest-neighbor stacking parameters.
The interruption that breaks the periodicity of the stacking profile Φ predicts age at
onset better than counting repeats — validated across DM1, Huntington and SCA1.
"""
__version__ = "0.1.0"

from .engine import (
    stacking_profile,
    calibrate_lag,
    periodicity_loss,
    periodicity_profile,
    periodicity_loss_3prime,
    n_interruptions,
    fragmentation_index,
    STACKING_TURNER,
)

__all__ = [
    "stacking_profile", "calibrate_lag", "periodicity_loss", "periodicity_profile",
    "periodicity_loss_3prime", "n_interruptions", "fragmentation_index", "STACKING_TURNER",
]
