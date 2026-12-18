#!/usr/bin/env python3
"""Olivar tiling options matched to a dpro args file (printed on one line).

  python3 tools/wetlab/olivar_params.py examples/denv1.args --dna 6.67

Mapping (Olivar 1.3 has no primer-concentration, Tm or minimum-length option):
  --min/max-amp-len  amplicon_min_length / amplicon_max_length
  --temperature      binding_temp (annealing)
  --salinity         Na+-equivalent of dpro's buffer, Na + 120*sqrt(Mg - dNTP) mM (Owczarzy
                     2008 rule; mv, dv, dntp), in M
  --dg-max           the binding dG at --temperature of a primer whose Tm equals dpro's
                     optimum Tm (60 C) at the per-primer concentration C (two-state duplex,
                     primer in excess: dG = R*T*ln(C/4) at T = Tm). Olivar extends primers until
                     their dG reaches this value, which plays the role of dpro's Tm window.
  --min/max-gc       dpro's Primer3 GC window (40-60%)
  --max-len          dpro's maximum primer length (25)
"""
import argparse
import math
from pathlib import Path


def args_file(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        line = line.split('#', 1)[0].strip()
        if '=' in line:
            key, value = (x.strip() for x in line.split('=', 1))
            values[key] = value
    return values


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('args_file')
    ap.add_argument('--dna', type=float, required=True, help='per-primer concentration (nM)')
    ap.add_argument('--opt-tm', type=float, default=60.0)
    ap.add_argument('--min-gc', type=float, default=40.0)
    ap.add_argument('--max-gc', type=float, default=60.0)
    ap.add_argument('--max-len', type=int, default=25)
    a = ap.parse_args()
    v = args_file(a.args_file)
    mv, dv, dntp = float(v.get('mv', 50)), float(v.get('dv', 1.5)), float(v.get('dntp', 0.6))
    na_eq_mM = mv + 120 * math.sqrt(max(dv - dntp, 0.0))
    tm_k = a.opt_tm + 273.15
    dg_kcal = 1.98720e-3 * tm_k * math.log(a.dna * 1e-9 / 4)
    print(f"--min-amp-len {v.get('amplicon_min_length', 380)} --max-amp-len {v.get('amplicon_max_length', 420)} "
          f"--temperature {v.get('binding_temp', 60)} --salinity {na_eq_mM / 1000:.3f} --dg-max {dg_kcal:.2f} "
          f"--min-gc {a.min_gc / 100:.2f} --max-gc {a.max_gc / 100:.2f} --max-len {a.max_len}")


if __name__ == '__main__':
    main()
