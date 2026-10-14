"""Pre-declared integral heat-balance verdict, not full NN2 reproduction.

INVALID: incomplete/divergent/nonfinite run, missing scalar data, or initial
volume/pressure/magnetic-energy errors >2/5/5 percent against the exact state.
PASS: BOTH source-on cases (chi_parallel/chi_perp=1,1000) have pressure and
magnetic-energy errors <=5 percent for t>=1350, kinetic/magnetic energy<=1e-4,
relative pressure slope <=1e-4/tau_A over t>=1350, injected power error<=1
percent for t>=5. The ratio-1 source-off control must lose >=10 percent of its
initial pressure integral and have zero injected power. Any valid failed gate
is FAIL. No result-dependent threshold changes. Missing results are INVALID.

E_P is thermal energy, so int p dV=(Gamma-1)*E_P. Magnetic energy is E_MP+E_MT.
Run locally after ops/job.py finish; signals.h5 is exported by h5copy so full
multi-GB C1.h5 files need not be transferred. Spatial B/p/D3/V are not admitted.
"""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np

CASES = ('ratio1_source', 'ratio1000_source', 'ratio1_off')


def read_signals(path):
    with h5py.File(path) as f:
        g = f['scalars']
        return {k.strip(): np.asarray(v).reshape(-1) for k, v in g.items()
                if isinstance(v, h5py.Dataset)}


def assess(signals, ref, gamma, source_on):
    t = signals['time']
    p = (gamma-1)*signals['E_P']
    b = signals['E_MP']+signals['E_MT']
    k = signals['E_KP']+signals['E_KT']+signals['E_K3']
    v, q = signals['volume'], signals['power_injected']
    arrays = (t, p, b, k, v, q)
    if any(a.shape != t.shape or not np.all(np.isfinite(a)) for a in arrays):
        return dict(verdict='INVALID', reason='nonfinite or mismatched signals')
    if len(t) < 3 or np.any(np.diff(t) <= 0) or t[0] != 0 or abs(t[-1]-1500) > 1e-6:
        return dict(verdict='INVALID', reason='incomplete time history')
    initial = dict(volume=abs(v[0]/ref['volume']-1),
                   pressure=abs(p[0]/ref['pressure_integral']-1),
                   magnetic=abs(b[0]/ref['magnetic_energy']-1))
    if initial['volume'] > .02 or max(initial['pressure'], initial['magnetic']) > .05:
        return dict(verdict='INVALID', reason='wrong initial equilibrium', initial=initial)
    tail = t >= 1350
    if np.sum(tail) < 3 or np.any(b <= 0):
        return dict(verdict='INVALID', reason='insufficient tail or nonpositive B energy')
    metrics = dict(initial=initial,
                   pressure_error=float(np.max(abs(p[tail]/ref['pressure_integral']-1))),
                   magnetic_error=float(np.max(abs(b[tail]/ref['magnetic_energy']-1))),
                   kinetic_fraction=float(np.max(k[tail]/b[tail])),
                   pressure_slope=float(abs(np.polyfit(t[tail], p[tail], 1)[0])
                                        /ref['pressure_integral']),
                   pressure_loss=float(1-p[-1]/p[0]))
    if source_on:
        metrics['power_error'] = float(np.max(abs(q[t >= 5]/ref['power_injected']-1)))
        passed = (metrics['pressure_error'] <= .05 and metrics['magnetic_error'] <= .05
                  and metrics['kinetic_fraction'] <= 1e-4
                  and metrics['pressure_slope'] <= 1e-4 and metrics['power_error'] <= .01)
    else:
        metrics['power_max'] = float(np.max(abs(q)))
        passed = metrics['pressure_loss'] >= .1 and metrics['power_max'] <= 1e-14
    metrics['verdict'] = 'PASS' if passed else 'FAIL'
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    info = json.loads((args.root/'case/case.json').read_text())
    results = {}
    for name in CASES:
        try:
            run = args.root/'runs'/name
            if (run/'returncode.txt').read_text().strip() != '0':
                raise ValueError('solver or divergence check failed')
            if not (run/'completed.txt').is_file():
                raise ValueError('missing clean completion')
            results[name] = assess(read_signals(run/'signals.h5'),
                                   info['references'], info['gamma'], name != 'ratio1_off')
        except (OSError, KeyError, ValueError) as exc:
            results[name] = dict(verdict='INVALID', reason=str(exc))
    values = [r['verdict'] for r in results.values()]
    verdict = 'INVALID' if 'INVALID' in values else ('PASS' if all(v == 'PASS' for v in values) else 'FAIL')
    report = dict(verdict=verdict, scope='integral heat balance only', cases=results)
    (args.root/'verdict.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    raise SystemExit({'PASS': 0, 'FAIL': 1, 'INVALID': 2}[verdict])


if __name__ == '__main__':
    main()
