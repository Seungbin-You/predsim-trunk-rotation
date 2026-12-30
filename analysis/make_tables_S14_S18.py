"""Supplementary Tables S14-S18.

  S14  stride time imposed with AM present; pelvic-rotation penalty applied to the
       human-like solutions; grid of angular momentum weight x arm actuator weight
  S15  pelvic step (Thompson et al., 2021)
  S16  moment evaluated about a point near the centre of mass: AM weight
  S17  moment evaluated about a point near the centre of mass: factor combinations and speeds
  S18  pelvic-rotation penalty applied to the effort-minimising solution (nominal model)

Usage (from the repository root):
    python analysis/make_tables_S14_S18.py [out_dir]
Reads Results/optimaltrajectories.npy; writes <out_dir>/tables_S14_S18.tex (default analysis/out).
Cost of transport and stride length are full-cycle values (analysis/fullcycle.py).
The agreement between the penalised moment and the moment about the centre of mass quoted
in the captions of S16 and S17 comes from analysis/com_vs_pelvis.py and analysis/com_vs_ref.py.
"""
import os
import sys
import numpy as np

RES = 'Results/optimaltrajectories.npy'
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join('analysis', 'out')
os.makedirs(OUT, exist_ok=True)
D = np.load(RES, allow_pickle=True).item()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fullcycle import FullCycle  # noqa: E402
FC = FullCycle(D)
B = 2 * 0.08233069400586876      # distance between the hip joint centres of the scaled model (m)


def h1(x):
    n = len(x)
    return np.sum(x * np.exp(-2j * np.pi * np.arange(n) / n))


def met(c):
    v = D[c]
    J = list(v['joints'])
    Q = np.asarray(v['coordinate_values'], float)
    g = lambda name: Q[J.index(name)]
    pel, lum = g('pelvis_rotation'), g('lumbar_rotation')
    th = pel + lum
    t = np.asarray(v['time']).ravel()
    n = len(pel)
    T = t[-1] * n / (n - 1)                     # stride time (the last node is one interval short of the stride)
    fcy = FC.get(c)                              # full-cycle stride length, speed and cost of transport
    L, spd = fcy['L'], fcy['v']
    rom = lambda x: x.max() - x.min()
    G = np.asarray(v['GRF'], float)
    M = np.asarray(v['GRM'], float)
    fm = 0.0
    for o in (0, 3):                            # free moment of each foot, peak over stance (Fy > 50 N)
        F, Mo = G[o:o + 3], M[o:o + 3]
        Tf = (Mo * F).sum(0) / (F[1] + 10)
        fm = max(fm, np.abs(Tf[F[1] > 50]).max())
    td = []
    for fy, s in ((G[1], 1), (G[4], -1)):       # pelvic rotation at touchdown (Fy crossing 20 N, interpolated)
        on = fy > 20
        k = [i for i in range(n) if on[i] and not on[i - 1]][0]
        a = (20 - fy[k - 1]) / (fy[k] - fy[k - 1])
        td.append(s * (pel[k - 1] + a * (pel[k] - pel[k - 1])))
    td = np.mean(td)
    step = 2 * B * np.sin(np.deg2rad(td))
    return dict(v=spd, T=T, L=L, pel=rom(pel), tho=rom(th), lum=rom(lum),
                ph=abs(np.rad2deg(np.angle(h1(th) / h1(pel)))),
                lead=np.angle(h1(th) / h1(pel)) > 0,      # True: thorax leads the pelvis
                arm=rom(g('arm_flex_r')), fm=fm,
                cot=fcy['cot'], J=float(np.ravel(v['objective'])[0]),
                td=td, ps=100 * step, psp=100 * step / L)


HEAD = r"""\toprule
Case & Condition & $T$ & $L$ & Pel. & Tho. & Lum. & $\varphi$ & Arm & FM & COT & $J$ \\
 & & (s) & (m) & (deg) & (deg) & (deg) & (deg) & (deg) & (N\,m) & (J\,kg$^{-1}$\,m$^{-1}$) & \\
\midrule
"""


# Tables S16-S17: the objective is not comparable between reference points, so its column is
# replaced by the pelvic step (per stride, and as a percentage of stride length).
HEAD_STEP = r"""\toprule
Case & Condition & $T$ & $L$ & Pel. & Tho. & Lum. & $\varphi$ & Arm & FM & COT & \multicolumn{2}{c}{Pelvic step} \\
 & & (s) & (m) & (deg) & (deg) & (deg) & (deg) & (deg) & (N\,m) & (J\,kg$^{-1}$\,m$^{-1}$) & (cm) & (\% of $L$) \\
\midrule
"""


def sgn(x, fmt):
    """Number for a table cell, with a typographic minus sign."""
    t = fmt % x
    return '$-$' + t[1:] if t.startswith('-') else t


def row(c, lab, step=False):
    m = met(c)
    last = f"{sgn(m['ps'], '%.2f')} & {sgn(m['psp'], '%.2f')}" if step else f"{m['J']:.1f}"
    return (f"{c} & {lab} & {m['T']:.3f} & {m['L']:.2f} & {m['pel']:.1f} & {m['tho']:.1f} & {m['lum']:.1f} & "
            f"{m['ph']:.0f} & {m['arm']:.1f} & {m['fm']:.1f} & {m['cot']:.3f} & {last} \\\\\n")


def table(cap, label, blocks, step=False):
    ncol = 13 if step else 12
    s = ("\\begin{table}[!ht]\n\\caption{" + cap + "}\n\\label{" + label + "}\n\\centering\\footnotesize\n"
         "\\begin{tabular}{@{}rl" + "r" * (ncol - 2) + "@{}}\n" + (HEAD_STEP if step else HEAD))
    for i, (t, rs) in enumerate(blocks):
        if i:
            s += "\\addlinespace\n"
        s += ("\\multicolumn{%d}{@{}l}{\\textit{%s}}\\\\\n" % (ncol, t)
              + ''.join(row(c, l, step) for c, l in rs))
    return s + "\\bottomrule\n\\end{tabular}\n\\end{table}\n\n"


TS = ['0.95', '1.00', '1.036', '1.08', '1.12', '1.17']
b14 = [
    ("Stride time imposed with AM, nominal model (TR+AM)",
     [(c, '$T$ = %s\\,s' % t) for c, t in zip(['439', '438', '302', '440', '441', '442'], TS)] + [('329', 'free')]),
    ("Stride time imposed with AM, arm-matched model (AM)",
     [(c, '$T$ = %s\\,s' % t) for c, t in zip(['444', '443', '410', '445', '446', '447'], TS)] + [('408', 'free')]),
    ("TR+C+AM, nominal model, $w_\\mathrm{pel}$",
     [('302', '0'), ('448', '1000'), ('462', '3000'), ('450', '10\\,000'), ('451', '30\\,000')]),
    ("C+AM, arm-matched model, $w_\\mathrm{pel}$",
     [('410', '0'), ('452', '1000'), ('453', '3000'), ('454', '10\\,000'), ('455', '30\\,000')]),
    ("TR+C+AM, $w_4\\times0.5$, $w_\\mathrm{AM}$", [('457', '1'), ('456', '3'), ('458', '10')]),
    ("TR+C+AM, $w_4\\times1$, $w_\\mathrm{AM}$", [('369', '1'), ('302', '3'), ('370', '10')]),
    ("TR+C+AM, $w_4\\times2$, $w_\\mathrm{AM}$", [('429', '1'), ('399', '3'), ('430', '10')]),
    ("TR+C+AM, $w_4\\times4$, $w_\\mathrm{AM}$", [('459', '1'), ('400', '3'), ('460', '10')]),
]
m462, m461, m449 = met('462'), met('461'), met('449')
out = "%% ---- Tables S14-S18; \\input before the bibliography of the supplementary file ----\n"
out += table(
    r"Stride time imposed with AM present, pelvic-rotation penalty ($w_\mathrm{pel}$) applied to the human-like "
    r"solutions, and the grid of angular momentum weight ($w_\mathrm{AM}$) and arm actuator weight ($w_4$, factor "
    r"relative to nominal). 1.33\,m\,s$^{-1}$. Arm, range of shoulder flexion (reference 11.7\,deg). "
    r"For $w_\mathrm{pel}$ = 3000 in TR+C+AM, the problem was solved from three initial guesses "
    r"and the solution with the lowest objective is given ($J$ = %.1f; the others, %.1f and %.1f, had pelvic "
    r"rotations of %.1f and %.1f\,deg and costs of transport of %.3f and %.3f)."
    % (m462['J'], m461['J'], m449['J'], m461['pel'], m449['pel'], m461['cot'], m449['cot']), "tab:S14", b14)

ps = [("Effort-minimising", ['294', '24', '0', '292', '296']),
      ("TR+C", ['383', '384', '214', '385', '386']),
      ("TR+C+AM", ['316', '318', '302', '320', '391', '322']),
      ("Factorial at 1.33\\,m\\,s$^{-1}$ (TR, C, AM, TR+AM, C+AM)", ['203', '212', '328', '329', '330']),
      ("Arm-matched model (none, C+AM, TR+C+AM)", ['404', '410', '399'])]
out += r"""\begin{table}[!ht]
\caption{Pelvic step. $\theta_\mathrm{TD}$, pelvic rotation at touchdown of the leading foot (positive, leading hip forward; mean of both sides); pelvic step, $2B\sin\theta_\mathrm{TD}$ with $B = 0.165$\,m the distance between the hip joint centres, per stride and as a percentage of stride length.}
\label{tab:S15}
\centering\footnotesize
\begin{tabular}{@{}rrrrrrr@{}}
\toprule
Case & $v$ & $L$ & Pel. & $\theta_\mathrm{TD}$ & Pelvic step & Pelvic step \\
 & (m\,s$^{-1}$) & (m) & (deg) & (deg) & (cm) & (\% of $L$) \\
\midrule
"""
for i, (t, cs) in enumerate(ps):
    if i:
        out += "\\addlinespace\n"
    out += "\\multicolumn{7}{@{}l}{\\textit{%s}}\\\\\n" % t
    for c in cs:
        m = met(c)
        out += (f"{c} & {m['v']:.2f} & {m['L']:.2f} & {m['pel']:.1f} & {sgn(m['td'], '%.1f')} & "
                f"{sgn(m['ps'], '%.1f')} & {sgn(m['psp'], '%.1f')} \\\\\n")
out += "\\bottomrule\n\\end{tabular}\n\\end{table}\n\n"

P = "moment about the pelvis origin"
G = "moment about a point near the centre of mass"
b16 = [
    ("TR+C+AM, nominal model, " + P + ", $w_\\mathrm{AM}$",
     [('214', '0'), ('369', '1'), ('302', '3'), ('370', '10'), ('371', '30')]),
    ("TR+C+AM, nominal model, " + G + ", $w_\\mathrm{AM}$",
     [('469', '1'), ('463', '3'), ('466', '3$^\\ast$'), ('467', '10'), ('470', '10$^\\ast$'), ('468', '30')]),
    ("TR+C+AM, arm-matched model, " + P + ", $w_\\mathrm{AM}$",
     [('407', '0'), ('429', '1'), ('399', '3'), ('430', '10'), ('431', '30')]),
    ("TR+C+AM, arm-matched model, " + G + ", $w_\\mathrm{AM}$",
     [('473', '1'), ('465', '3'), ('471', '10'), ('472', '30')]),
    ("C+AM, arm-matched model, " + P + ", $w_\\mathrm{AM}$", [('410', '3')]),
    ("C+AM, arm-matched model, " + G + ", $w_\\mathrm{AM}$", [('464', '3'), ('474', '10')]),
]
out += table(
    r"Sensitivity to the point about which the penalised vertical moment was evaluated: weight of the angular "
    r"momentum term. 1.33\,m\,s$^{-1}$. In the rows headed `near the centre of mass', the reference point was "
    r"displaced posteriorly from the pelvis origin by the mean anteroposterior distance to the centre of mass of the "
    r"corresponding pelvis-referenced solution (7.35, 6.94 and 7.12\,cm for the three series); the penalised moment "
    r"then differed from the moment about the centre of mass by 0.25--0.30\,N\,m (root-mean-square; $r$ = 0.94--1.00 "
    r"for $w_\mathrm{AM} \leq 10$, and 0.28 and 0.48 for $w_\mathrm{AM}$ = 30, where the moment itself was "
    r"0.2\,N\,m), compared with 1.1--1.3\,N\,m ($r$ = 0.69--0.87) for the pelvis-referenced solutions at "
    r"$w_\mathrm{AM}$ = 3. $^\ast$Same problem solved from a different initial guess (the solution without AM for "
    r"$w_\mathrm{AM}$ = 3; the pelvis-referenced solution for $w_\mathrm{AM}$ = 10). Pelvic step as in Table~\ref{tab:S15}.", "tab:S16", b16, step=True)

SP = ['0.8', '1.0', '1.33', '1.45', '1.52', '1.6']
b17 = [
    ("Factor combinations at 1.33\\,m\\,s$^{-1}$, " + P,
     [('328', 'AM'), ('329', 'TR+AM'), ('330', 'C+AM'), ('302', 'TR+C+AM')]),
    ("Factor combinations at 1.33\\,m\\,s$^{-1}$, " + G,
     [('475', 'AM'), ('476', 'TR+AM'), ('477', 'C+AM'), ('463', 'TR+C+AM')]),
    ("TR+C+AM across speeds, " + P,
     [(c, v + '\\,m\\,s$^{-1}$') for c, v in zip(['316', '318', '302', '320', '391', '322'], SP)]),
    ("TR+C+AM across speeds, " + G,
     [(c, v + '\\,m\\,s$^{-1}$') for c, v in zip(['478', '479', '463', '480', '481', '482'], SP)]),
]
out += table(
    r"Sensitivity to the point about which the penalised vertical moment was evaluated: factor combinations and "
    r"speeds. Nominal model, $w_\mathrm{AM}$ = 3. The reference point was displaced posteriorly from the pelvis "
    r"origin by 7.35\,cm in all conditions (the mean distance to the centre of mass was 6.6--7.9\,cm across "
    r"conditions); the penalised moment differed from the moment about the centre of mass by 0.27--0.39\,N\,m "
    r"(root-mean-square; $r$ = 0.93--1.00). Pelvic step as in Table~\ref{tab:S15}.", "tab:S17", b17, step=True)

# ---- S18: diagnostic pelvic-rotation penalty on the effort-minimising solution ----
b18 = [("1.33\\,m\\,s$^{-1}$, nominal objective", ['0', '90', '275', '91', '276', '92', '277']),
       ("0.8\\,m\\,s$^{-1}$, nominal objective", ['294', '283', '284', '285', '286']),
       ("1.6\\,m\\,s$^{-1}$, nominal objective", ['296', '297', '298', '299', '300']),
       ("1.33\\,m\\,s$^{-1}$, $w_\\mathrm{acc}$ = 2000", ['82', '278', '279', '280', '281', '282'])]
out += r"""\begin{table}[!ht]
\caption{Pelvic-rotation penalty ($w_\mathrm{pel}$) applied to the effort-minimising solution of the nominal model (continuation from the unrestricted solution; Figs~3A and 6D of the main text). $\Delta$COT, change in cost of transport relative to the unrestricted solution of the same series. $^\dagger$The thorax led the pelvis; in all other rows it lagged. The corresponding series of the arm-matched model is in Table~\ref{tab:S12}, and those starting from the human-like solutions in Table~\ref{tab:S14}.}
\label{tab:S18}
\centering\footnotesize
\begin{tabular}{@{}rrrrrrrrrrr@{}}
\toprule
Case & $w_\mathrm{pel}$ & $T$ & $L$ & Pel. & Tho. & Lum. & $\varphi$ & FM & COT & $\Delta$COT \\
 & & (s) & (m) & (deg) & (deg) & (deg) & (deg) & (N\,m) & (J\,kg$^{-1}$\,m$^{-1}$) & (\%) \\
\midrule
"""
DAGGER = '$^\\dagger$'    # kept outside the f-string: a backslash inside an f-string expression needs Python 3.12
SET = None
try:
    import importlib.util
    _sp = importlib.util.spec_from_file_location('settings', 'settings.py')
    _st = importlib.util.module_from_spec(_sp)
    _sp.loader.exec_module(_st)
    SET = {str(k): v for k, v in _st.getSettings().items()}
except Exception:            # weights are then left blank
    pass
for i, (t, cs) in enumerate(b18):
    if i:
        out += "\\addlinespace\n"
    out += "\\multicolumn{11}{@{}l}{\\textit{%s}}\\\\\n" % t
    c0 = met(cs[0])['cot']
    for c in cs:
        m = met(c)
        w = SET[c].get('pelvisRotTerm', 0) if SET else ''
        w = '{:,}'.format(int(w)).replace(',', '\\,') if (w != '' and w >= 10000) else ('%d' % w if w != '' else '')
        out += (f"{c} & {w} & {m['T']:.3f} & {m['L']:.2f} & {m['pel']:.1f} & {m['tho']:.1f} & {m['lum']:.1f} & "
                f"{m['ph']:.0f}{DAGGER if m['lead'] else ''} & {m['fm']:.1f} & {m['cot']:.3f} & "
                f"{100 * (m['cot'] / c0 - 1):.2f} \\\\\n")
out += "\\bottomrule\n\\end{tabular}\n\\end{table}\n\n"

path = os.path.join(OUT, 'tables_S14_S18.tex')
with open(path, 'w') as f:
    f.write(out)
print('written', path)
