"""
Ground-truth tests for energorna. Values computed from the reference engine and
reported in the manuscript / study (studies/energorna-dm1). numpy-only.
"""
import numpy as np
import energorna as ef


def test_calibrate_lag_period():
    # ACF of the pure repeat peaks at the motif period
    assert ef.calibrate_lag("CTG") == 3
    assert ef.calibrate_lag("CAG") == 3
    assert ef.calibrate_lag("CGG") == 3
    assert ef.calibrate_lag("CCTG") == 4          # tetranucleotide (DM2)


def test_periodicity_loss_pure_is_low():
    assert abs(ef.periodicity_loss("CTG" * 40, unit="CTG") - 0.036937) < 1e-5


def test_interruption_raises_loss():
    pure = ef.periodicity_loss("CTG" * 60, unit="CTG")
    intr = ef.periodicity_loss(_equispaced("CTG", "CCG", k=4), unit="CTG")
    assert intr > pure + 0.1                       # an interruption breaks the pattern


def test_huntington_ordering():
    # LOI (uninterrupted) < canonical (1 CAA) < duplication (2 CAA) — matches onset direction
    loi = ef.periodicity_loss("CAG" * 42, unit="CAG")
    can = ef.periodicity_loss("CAG" * 40 + "CAACAG", unit="CAG")
    dup = ef.periodicity_loss("CAG" * 38 + "CAACAGCAACAG", unit="CAG")
    assert loi < can < dup
    assert abs(loi - 0.036145) < 1e-5
    assert abs(dup - 0.229976) < 1e-5


def test_type_discrimination_ccg_gt_ctc():
    # At fixed count/position, CCG (protective in DM1) disrupts Φ more than CTC
    ccg = ef.periodicity_loss(_equispaced("CTG", "CCG", k=4), unit="CTG")
    ctc = ef.periodicity_loss(_equispaced("CTG", "CTC", k=4), unit="CTG")
    assert ccg > ctc
    assert abs(ccg - 0.193759) < 1e-5


def test_baselines():
    seq = _equispaced("CTG", "CCG", k=4)
    assert ef.n_interruptions(seq, "CTG") == 4
    assert 0.0 < ef.fragmentation_index(seq, "CTG") < 1.0


def test_profile_shape():
    pos, val = ef.periodicity_profile("CTG" * 40 + "CCGCTG" * 4, unit="CTG")
    assert len(pos) == len(val) and pos.min() >= 0 and pos.max() <= 1


def _equispaced(motif, interr, k=4, n=60):
    u = [motif] * n
    for i in np.linspace(0, n - 1, k + 2).round().astype(int)[1:-1]:
        u[int(i)] = interr
    return "".join(u)


if __name__ == "__main__":
    for fn in [test_calibrate_lag_period, test_periodicity_loss_pure_is_low,
               test_interruption_raises_loss, test_huntington_ordering,
               test_type_discrimination_ccg_gt_ctc, test_baselines, test_profile_shape]:
        fn(); print("ok:", fn.__name__)
    print("ALL OK")
