# Reproducing "What limits pelvic rotation in human walking? A predictive simulation study"

Simulation framework: Falisse et al. (2019) predictive simulation (OpenSimAD, CasADi, IPOPT), Python 3.9, OpenSim 4.4, NumPy 1.x.
Analyses: OpenSim 4.6 (segment angular momentum), matplotlib.

## Running a condition
```
python main.py <case>  > Results\log_<case>.txt 2>&1
```
One case per process (pandas insert conflict in bounds.py). All settings are in `settings.py`; case numbers below are those keys.
Results accumulate in `Results/optimaltrajectories.npy`. `analysis/export_cases.py <cases>` writes a subset to `Results/export_cases.npy`.

## Additions to the original implementation (main.py, settings keys)
| key | meaning |
|---|---|
| `hipRotStiffness`, `subtalarStiffness` | linear springs (N m rad-1) on hip rotation / subtalar, both legs (factor TR) |
| `fixedStrideTime` | stride time imposed within +-0.1% (factor C) |
| `GRMzTerm` + `GRMzMode: 'pelvis_sum'` | cost on the net external vertical moment about the pelvis origin, both feet (factor AM) |
| `GRMzRefOffsetX` | fore-aft offset (m) of the reference point of the `pelvis_*` modes from the pelvis origin (default 0); about -0.07 places it at the mean position of the whole-body centre of mass (sensitivity analysis, Tables S16-S17) |
| `freeMomentTerm` | cost on the free moment of each foot (factor FM) |
| `pelvisRotTerm` | diagnostic penalty on pelvic rotation (energetic cost curves only) |
| `jointAccelerationTerm` | joint-acceleration weight w_acc (nominal 50 000) |
| `armExcitationTerm` | weight w_4 of the arm actuator excitations (nominal 1e6; arm-matched model 2e6) |
| `lumbarRotStiffness` | linear spring (N m rad-1) on lumbar rotation (robustness test) |
| `lockJoints`, `lockTolDeg` | bound coordinates to +-tol around the guess mean |
| `polynomialTag` | load refitted muscle-geometry polynomials (abductor moment arm; analysis/glut_poly.py) |
| `stepStabTerm`, `stepStabLength` | lateral-stability (step-time) cost (Supplementary S1) |
| `initialGuessFromCase` | warm start from a stored solution |
| model `Hamner_modified_stifferContacts` | contact stiffness x10 (variant of the original repository) |

Bug fixes to the original code: bounds.py (pandas duplicate insert above 1.33 m s-1), guesses.py (DataFrame.append removed in pandas 2).

## Figures and supplementary tables
```
python analysis\make_fig1.py                 # Fig. 1 (needs figures/fig1a_model.png)
python analysis\make_figures_paper.py figures  # Figs 2-6, S1, S2
python analysis\make_tables_paper.py           # Tables S10-S13 and additions to Table S4 (analysis/out)
python analysis\make_tables_S14_S18.py         # Tables S14-S18 (analysis/out)
python analysis\fullcycle.py                   # full-cycle cost of transport and stride length of every case (analysis/out/cot_full_cycle.csv)
python analysis\hip_quasi_stiffness.py         # quasi-stiffness of the hip in rotation (Supplementary Section S1)
python analysis\com_vs_pelvis.py <cases>       # penalised (pelvis-referenced) moment vs moment about the centre of mass (needs OpenSim 4.6)
python analysis\com_vs_ref.py <cases>          # same for cases that use GRMzRefOffsetX
```
`Results/optimaltrajectories.npy` contains every solution listed below, so figures and tables can be regenerated without re-running the simulations.

### Cost of transport and stride length
`main.py` stores each solution at the 50 mesh points of a gait cycle; its post-processing (unchanged from the original framework) integrates metabolic power and measures distance between the first and the last point, i.e. over 49 of the 50 intervals, so the stored `COT` and `stride_length` are not full-cycle values. `analysis/fullcycle.py` recomputes both over the complete cycle from the stored muscle states (activations, normalised fibre lengths, fibre velocities), after checking that it reproduces the stored value of the case to a relative error of 1e-6 (the 422 cases with unmodified muscle parameters agree to 1e-9; cases 158 and 178-180, exploratory runs with modified muscle strength, are skipped). The full-cycle cost of transport is 0.24-0.97 % lower than the stored value. The figure and table scripts above use the full-cycle values, as do the main text and Tables S1-S18. Tables S1-S9 were assembled at earlier stages of the project; their cost-of-transport and stride-length columns were replaced by the full-cycle values of the same cases.

## Case map (main text)
| content | cases |
|---|---|
| effort-minimising solution, 0.8/1.0/1.33/1.45/1.6 m s-1 | 294, 24, 0, 292, 296 |
| joint-acceleration weight 500 ... 100 000 | 61, 83, 82, 60, 81, 80, 0, 84; metabolic x10: 64 |
| cost of limiting pelvic rotation (w_pel continuation; Table S18) | 1.33: 0, 90, 275, 91, 276, 92, 277; w_acc 2000: 82, 278-282; 0.8: 294, 283-286; 1.6: 296, 297-300 |
| factorial TR / C / AM (1.33) | 0, 203, 212, 214, 328, 329, 330, 302 |
| AM weight 0/1/3/10/30 (TR+C) | 214, 369, 302, 370, 371 |
| TR+C+AM, w_acc 10 000 / 1000 | 326, 327 |
| TR+C+AM speeds | 316, 318, 302, 320, 322 |
| TR+FM+C+AM speeds | 239, 240, 216, 245, 246 |
| TR+FM+C speeds (Supplementary) | 236, 237, 211, 244, 301 |
| earlier factorial TR / FM / C (Supplementary) | 0, 203, 213, 212, 198, 214, 215, 211; w_acc 10 000: 81, 232-235; 1000: 83, 228-231; TR stiffness 10/20: 226, 227 |
| initial guess / mesh | 269, 272; 270, 273; 323, 324, 325; 271, 274 |
| abductor moment arm | 262, 263, 258; 266, 267, 261 |
| locking arms / lumbar / both | 306-308; 303-305 |
| imposed stride time | 309, 310, 212, 311, 312, 313, 314 |
| lateral-stability cost | 331-342, 346-349 |
| contact stiffness x10 | 343-345, 351-358 (selected: 355, 352, 345, 353, 354); with TR+AM 344, 350, 359-368 |
| TR+C without AM, speeds (Fig. 6) | 383, 384, 214, 385, 386 |
| TR+C+AM at 1.52 m s-1 (Figs 4D, 6) | 391 |
| C only, speeds | 252, 253, 212, 254, 255 |
| C+AM / TR+AM at 1.0 and 1.45 m s-1 | 387, 388, 389, 390 |
| speed diagnostics, 1.6 m s-1 (Table S10) | C from 296: 372; stride-time sweep: 372, 378, 373, 374; scaled w_acc: 375, 376, 377 (1.45); other guess: 321; scaled w_AM: 379-382 |
| TR at one joint; lumbar spring (Table S11) | 392 (hip), 393 (subtalar); 397 (20), 398 (50 N m rad-1) |
| arm actuator weight (Table 1, Table S11) | TR+C+AM: 394 (x0.1), 302 (x1), 399 (x2), 400 (x4), 395/401/402 (x10, three guesses); TR+C: 396 (x0.1), 403 (x10) |

## Case map (additional analyses at 1.33 m s-1 unless stated; Tables S14-S18, Fig. 5D)
| content | cases |
|---|---|
| stride time imposed with AM, 0.95/1.00/1.08/1.12/1.17 s | nominal: 439, 438, 440, 441, 442 (1.036 s: 302; free: 329); arm-matched: 444, 443, 445, 446, 447 (1.036 s: 410; free: 408) |
| pelvic-rotation penalty on the human-like solutions (w_pel 1000/3000/10 000/30 000) | TR+C+AM: 448, 462, 450, 451 (3000 from other initial guesses: 449, 461); arm-matched C+AM: 452, 453, 454, 455 |
| AM weight 1/3/10 x arm actuator weight | x0.5: 457, 456, 458; x1: 369, 302, 370; x2: 429, 399, 430; x4: 459, 400, 460 |
| moment about a point near the centre of mass (`GRMzRefOffsetX`), AM weight 1/3/10/30 | TR+C+AM: 469, 463, 467, 468 (other initial guesses: 466 for 3, 470 for 10); arm-matched TR+C+AM: 473, 465, 471, 472; arm-matched C+AM: 464 (3), 474 (10) |
| same, AM / TR+AM / C+AM | 475, 476, 477 |
| same, TR+C+AM at 0.8/1.0/1.45/1.52/1.6 m s-1 | 478, 479, 480, 481, 482 |

## Case map (arm-matched model, w_4 x2; Table 2, Tables S12-S13)
| content | cases |
|---|---|
| factorial TR / C / AM (1.33) | 404 (none), 405 (TR), 406 (C), 407 (TR+C), 408 (AM), 409 (TR+AM), 410 (C+AM), 399 (TR+C+AM) |
| AM weight 0/1/3/10/30 (TR+C) | 407, 429, 399, 430, 431 |
| free moment: TR+FM+C+AM, TR+FM+C | 432, 433 |
| cost of limiting pelvic rotation (w_pel 0/1000/3000/10 000/30 000) | 404, 434, 435, 436, 437 |
| effort-minimising, 0.8/1.0/1.33/1.45/1.6 | 411, 412, 404, 413, 414 |
| TR+C, 0.8/1.0/1.33/1.45/1.6 | 425, 426, 407, 427, 428 |
| C+AM, 0.8/1.0/1.33/1.45/1.52/1.6 | 420, 421, 410, 422, 423, 424 |
| TR+C+AM, 0.8/1.0/1.33/1.45/1.52/1.6 | 415, 416, 399, 417, 418, 419 |

Solver status: `optimaltrajectories.npy` stores the IPOPT return status of each case (`Solve_Succeeded` for every case used in the manuscript). Ten early cases (24, 60, 64, 80-83, 90-92) were run before the status was written to this file and carry only the iteration count; their status in the per-case `stats.npy` files is `Solve_Succeeded` as well, with the same iteration counts.

Cases not listed are exploratory runs from earlier stages of the project and are kept in `settings.py` for completeness; they are not used in the manuscript.

Note: the Windows external function (OpenSimModel/*/Model/*.dll) is the one distributed with the original implementation. If it fails to load on your system, regenerate it from the .osim model with OpenSimAD; the simulations in this study used a local rebuild of the same, unmodified model.
