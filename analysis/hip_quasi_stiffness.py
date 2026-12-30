"""Quasi-stiffness of the hip in rotation during stance (Supplementary Section S1, TR).

Slope of the least-squares regression of the hip rotation moment on the hip rotation
angle (right leg) in early-to-mid stance (15-45 % of the gait cycle) and late stance
(45-60 %), for the reference inverse dynamics and for simulated cases.  A negative
slope means that the net joint moment opposes the rotation (restoring); the value
includes active and passive contributions.

Usage (from the repository root):
    python analysis/hip_quasi_stiffness.py [case ...]      (default: 0 203 214 302 330 399)
"""
import sys
import numpy as np

RES = 'Results/optimaltrajectories.npy'
EXP = 'OpenSimModel/Hamner_modified/experimentalData.npy'
WINDOWS = ((15, 45), (45, 60))
D = np.load(RES, allow_pickle=True).item()
E = np.load(EXP, allow_pickle=True).item()['Hamner_modified']


def slope(gc, angle_deg, moment, lo, hi):
    s = (gc >= lo) & (gc <= hi)
    a = np.deg2rad(angle_deg[s])
    k = np.polyfit(a, moment[s], 1)[0]
    return k, np.corrcoef(a, moment[s])[0, 1], np.ptp(angle_deg[s])


def show(label, gc, angle_deg, moment):
    txt = []
    for lo, hi in WINDOWS:
        k, r, rng = slope(gc, angle_deg, moment, lo, hi)
        txt.append('%d-%d%%: %7.1f N m/rad (r %5.2f, angle range %4.1f deg)' % (lo, hi, k, r, rng))
    print('%-22s %s' % (label, ' | '.join(txt)))


kin, kt = E['kinematics']['positions'], E['kinetics']
gk = np.asarray(kin['GC_percent'], float).ravel()
gt = np.asarray(kt['GC_percent'], float).ravel()
show('reference (ID)', gk, np.asarray(kin['mean']['hip_rotation_r'], float),
     np.interp(gk, gt, np.asarray(kt['mean']['hip_rotation_r'], float)))
for c in (sys.argv[1:] or ['0', '203', '214', '302', '330', '399']):
    r = D[c]
    j = list(r['joints']).index('hip_rotation_r')
    show('case ' + c, np.asarray(r['GC_percent'], float).ravel(),
         np.asarray(r['coordinate_values'], float)[j], np.asarray(r['joint_torques'], float)[j])
