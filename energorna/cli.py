"""
energorna CLI — score the local periodicity loss of a repeat-expansion allele.

Examples:
    energorna score --seq CTGCTGCCGCTGCTG... --motif CTG
    energorna score --seq-file allele.fasta --motif CAG --json
    energorna score --repeat CTG --n 40 --json      # pure (CTG)40

Numpy-only, glass-box. Prints periodicity_loss (the observable), its 3'-weighted
variant, and the traditional count/fragmentation baselines for comparison.
"""
import argparse
import json
import re
import sys

from . import (periodicity_loss, periodicity_loss_3prime, periodicity_profile,
               calibrate_lag, n_interruptions, fragmentation_index)


def _read_seq(literal=None, path=None, repeat=None, n=None):
    if repeat and n:
        seq = repeat.upper() * int(n)
    elif literal:
        seq = literal
    elif path:
        seq = "".join(l.strip() for l in open(path) if not l.startswith(">"))
    else:
        return None
    seq = re.sub(r"\s", "", seq).upper().replace("U", "T")
    return seq if re.fullmatch(r"[ACGT]+", seq or "") else None


def _longest_run(seq, motif):
    units = [seq[i:i+len(motif)] for i in range(0, len(seq) - len(motif) + 1, len(motif))]
    best = cur = 0
    for u in units:
        cur = cur + 1 if u == motif else 0
        best = max(best, cur)
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(prog="energorna", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    s = sub.add_parser("score", help="score a repeat allele")
    s.add_argument("--seq"); s.add_argument("--seq-file")
    s.add_argument("--repeat"); s.add_argument("--n", type=int)
    s.add_argument("--motif", default="CTG", help="repeat unit (default CTG)")
    s.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)

    if args.cmd != "score":
        ap.print_help(); return 1

    seq = _read_seq(args.seq, args.seq_file, args.repeat, args.n)
    if not seq:
        print("error: provide a valid nucleotide sequence via --seq / --seq-file / --repeat+--n",
              file=sys.stderr)
        return 2
    motif = args.motif.upper().replace("U", "T")

    out = {
        "motif": motif,
        "motif_period": calibrate_lag(motif),
        "n_units": len(seq) // len(motif),
        "longest_uninterrupted_run": _longest_run(seq, motif),
        "n_interruptions": n_interruptions(seq, motif),
        "periodicity_loss": round(periodicity_loss(seq, unit=motif), 6),
        "periodicity_loss_3prime": round(periodicity_loss_3prime(seq, unit=motif), 6),
        "fragmentation_index": round(fragmentation_index(seq, motif), 6),
    }

    if args.json:
        print(json.dumps(out, indent=2))
    else:
        print(f"motif {out['motif']} (period {out['motif_period']}) · "
              f"{out['n_units']} units · longest uninterrupted run {out['longest_uninterrupted_run']}")
        print(f"  periodicity_loss      = {out['periodicity_loss']:.4f}   <- observable")
        print(f"  periodicity_loss (3') = {out['periodicity_loss_3prime']:.4f}")
        print(f"  n_interruptions       = {out['n_interruptions']}   (count baseline)")
        print(f"  fragmentation_index   = {out['fragmentation_index']:.4f}   (fragmentation baseline)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
