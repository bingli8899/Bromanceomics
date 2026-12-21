#!/usr/bin/env python3
"""
Effective sample size of every column of a BEAST 2 trace log, after burn-in.

ESS = N / (1 + 2 * sum of autocorrelations), with the sum stopped at the first lag
where two consecutive autocorrelations add up to zero or less (Geyer's initial
positive sequence), which is close to what Tracer reports.

python beast_ess.py nuclear_2hec_birthdeath.log --burnin 0.1
"""

import argparse
import numpy as np
import pandas as pd


def ess(x, max_lag=2000):
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    var = np.dot(x, x) / n
    if var == 0:
        return float('nan')
    total, previous = 1.0, None
    for lag in range(1, min(n - 1, max_lag)):
        rho = np.dot(x[:n - lag], x[lag:]) / (n - lag) / var
        if previous is not None and lag % 2 == 0 and previous + rho <= 0:
            break
        total += 2 * rho
        previous = rho
    return n / total


parser = argparse.ArgumentParser()
parser.add_argument('log')
parser.add_argument('--burnin', type=float, default=0.1, help='fraction of samples discarded')
args = parser.parse_args()

trace = pd.read_csv(args.log, sep='\t', comment='#')
kept = trace.iloc[int(len(trace) * args.burnin):]
values = {name: ess(kept[name]) for name in trace.columns[1:]}
values = {k: v for k, v in values.items() if v == v}
print(f"{args.log}: {len(trace)} samples, last state {trace.iloc[-1, 0]}, "
      f"{len(kept)} after {args.burnin:.0%} burn-in")
for name, value in sorted(values.items(), key=lambda kv: kv[1]):
    print(f"{value:10.0f}  {name}")
