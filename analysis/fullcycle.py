"""Full-cycle cost of transport (COT) and stride length from stored solutions.

Why this module exists
----------------------
main.py stores each solution at the n = 50 mesh points of one gait cycle,
t_0 ... t_{n-1}, where t_{n-1} = T (n - 1) / n and T is the stride time.  Its
post-processing (inherited unchanged from the original framework) integrates
metabolic power with the trapezoidal rule over these n points and divides by
the pelvis displacement between the first and the last point.  Both cover
n - 1 of the n intervals of the cycle (98 %), so the stored 'COT' and
'stride_length' are not full-cycle quantities.

This module recomputes them over the whole cycle from what is stored
(activations, normalised fibre lengths, fibre velocities, pelvis position):

    E      = trapz(P, t) + 0.5 (P[n-1] + P[0]) (T - t[n-1])     (closing interval)
    L      = 2 (x[n/2] - x[0])                                   (pelvis, full stride)
    COT    = E / (m L)

P is the total metabolic power (Bhargava et al. 2004, smooth approximation, plus
the basal rate 1.2 W/kg), evaluated with the same muscle model and parameters
as main.py.  As a check, the stored value is reproduced with the stored
integration limits before the full-cycle value is returned; a case that is not
reproduced to within `TOL` (relative) raises ValueError.

All COT values and stride lengths in the paper and its tables come from here.

Usage (from the repository root)
    python analysis/fullcycle.py            # writes analysis/out/cot_full_cycle.csv
    python analysis/fullcycle.py 0 302 462  # prints these cases only
or, in a script:   from fullcycle import FullCycle;  fc = FullCycle(d);  fc.cot('302')
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from muscleData import specificTension, slowTwitchRatio          # noqa: E402
from metabolicEnergyModels import Bhargava2004SmoothedMuscleMetabolics  # noqa: E402

MODEL_DIR = os.path.join(ROOT, 'OpenSimModel', 'Hamner_modified', 'Model')
TOL = 1e-6
BASAL = 1.2            # W per kg body mass
_trapz = getattr(np, 'trapezoid', None) or np.trapz

# Muscle force-length-velocity curves (De Groote et al. 2016), as in muscleModels.py
_FLA = np.array([0.814483478343008, 1.05503342897057, 0.162384573599574, 0.0633034484654646,
                 0.433004984392647, 0.716775413397760, -0.0299471169706956, 0.200356847296188])
_FLP = np.array([-0.995172050006169, 53.5981500331442])
_FV = np.array([-0.318323436899127, -8.14915604347525, -0.374121508647863, 0.885644059915004])


class FullCycle:
    """Full-cycle energetics of the cases in a loaded optimaltrajectories dictionary."""

    def __init__(self, d, model_dir=MODEL_DIR, check=True):
        self.d = d
        self.check = check
        self.mtp = np.load(os.path.join(model_dir, 'mtParameters_Hamner_modified_scaled.npy'),
                           allow_pickle=True)
        self.mass = float(np.load(os.path.join(model_dir, 'body_mass_Hamner_modified_scaled.npy'),
                                  allow_pickle=True))
        self._cache = {}

    # -- muscle metabolic power, W, one row per muscle ----------------------
    def muscle_power(self, c):
        r = self.d[c]
        mus = list(r['muscles'])
        a = np.asarray(r['muscle_activations'], float)
        lm = np.asarray(r['norm_fiber_lengths'], float)
        vm = np.asarray(r['fiber_velocity'], float)
        fmax, lopt, vmax = self.mtp[0][:, None], self.mtp[1], self.mtp[4][:, None]
        sigma = np.asarray(specificTension(mus), float).reshape(-1)
        slow = np.asarray(slowTwitchRatio(mus), float).reshape(-1)
        mmass = (self.mtp[0] * lopt * 1059.7) / (sigma * 1e6)

        def gauss(b1, b2, b3, b4):
            return b1 * np.exp(-0.5 * ((lm - b2) ** 2 / (b3 + b4 * lm) ** 2))
        fl = gauss(*_FLA[:4]) + gauss(*_FLA[4:]) + gauss(0.1, 1, 0.5 * np.sqrt(0.5), 0)
        vn = vm / vmax
        fv = _FV[0] * np.log((_FV[1] * vn + _FV[2]) + np.sqrt((_FV[1] * vn + _FV[2]) ** 2 + 1)) + _FV[3]
        f_act = (a * fl * fv + 0.01 * vn) * fmax
        f_pas = ((np.exp(4 * (lm - 1) / 0.6) - 1) - _FLP[0]) / _FLP[1] * fmax
        m = Bhargava2004SmoothedMuscleMetabolics(a, a, lm, vm, f_act, f_pas, fl, slow[:, None],
                                                 fmax, mmass[:, None], 10)
        m.getActivationHeatRate()
        m.getMaintenanceHeatRate(False)
        m.getShorteningHeatRate(True)
        m.getMechanicalWork(False)
        m.getTotalHeatRate()
        return np.asarray(m.getMetabolicEnergyRate(), float)

    # -- everything for one case ------------------------------------------
    def get(self, c):
        c = str(c)
        if c in self._cache:
            return self._cache[c]
        r = self.d[c]
        t = np.asarray(r['time'], float).ravel()
        n = t.size
        h = n // 2
        joints = list(r['joints'])
        x = np.asarray(r['coordinate_values'], float)[joints.index('pelvis_tx')]
        T = (t[-1] - t[0]) * n / (n - 1)
        L = 2.0 * (x[h] - x[0])
        pm = self.muscle_power(c)
        P = pm.sum(0) + BASAL * self.mass
        stored = float(np.ravel(r['COT'])[0])
        d_old = x[-1] - x[0]
        reproduced = _trapz(P, t) / self.mass / d_old
        err = abs(reproduced - stored) / stored
        if self.check and err > TOL:
            raise ValueError('case %s: stored COT %.6f not reproduced (%.6f); muscle parameters '
                             'of this case differ from the model files' % (c, stored, reproduced))
        dt_close = T - (t[-1] - t[0])
        E = _trapz(P, t) + 0.5 * (P[-1] + P[0]) * dt_close
        Em = _trapz(pm, t, axis=1) + 0.5 * (pm[:, -1] + pm[:, 0]) * dt_close
        out = dict(T=T, L=L, v=L / T, cot=E / self.mass / L, cot_stored=stored, repro_err=err,
                   cot_per_muscle=Em / self.mass / L,
                   stride_stored=float(np.ravel(r['stride_length'])[0]))
        self._cache[c] = out
        return out

    def cot(self, c):
        return self.get(c)['cot']

    def stride_length(self, c):
        return self.get(c)['L']

    def cot_per_muscle(self, c):
        return self.get(c)['cot_per_muscle']


if __name__ == '__main__':
    d = np.load(os.path.join(ROOT, 'Results', 'optimaltrajectories.npy'), allow_pickle=True).item()
    fc = FullCycle(d)
    cases = sys.argv[1:] or sorted(d, key=lambda s: (len(s), s))
    rows, skipped = [], []
    for c in cases:
        try:
            g = fc.get(c)
        except (ValueError, KeyError) as e:
            skipped.append((c, str(e)[:60]))
            continue
        rows.append((c, g['T'], g['L'], g['v'], g['cot_stored'], g['cot'], 100 * (g['cot'] / g['cot_stored'] - 1)))
    if sys.argv[1:]:
        print('%6s %7s %7s %6s %10s %9s %7s' % ('case', 'T', 'L', 'v', 'COT_store', 'COT_full', 'diff%'))
        for q in rows:
            print('%6s %7.4f %7.4f %6.3f %10.4f %9.4f %7.2f' % q)
    else:
        os.makedirs(os.path.join(ROOT, 'analysis', 'out'), exist_ok=True)
        out = os.path.join(ROOT, 'analysis', 'out', 'cot_full_cycle.csv')
        with open(out, 'w') as f:
            f.write('case,stride_time_s,stride_length_m,speed_m_s,cot_stored_J_kg_m,cot_full_cycle_J_kg_m,diff_percent\n')
            for q in rows:
                f.write('%s,%.5f,%.5f,%.4f,%.5f,%.5f,%.3f\n' % q)
        dv = np.array([q[6] for q in rows])
        print('%d cases written to %s' % (len(rows), out))
        print('full-cycle minus stored COT: min %.2f%%, median %.2f%%, max %.2f%%' % (dv.min(), np.median(dv), dv.max()))
    for c, why in skipped:
        print('skipped', c, '-', why)
