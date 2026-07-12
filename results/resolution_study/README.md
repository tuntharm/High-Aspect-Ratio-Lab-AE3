# Resolution study

`output_results.csv` was produced by an earlier automation sweep.

Columns (historical naming):

| Column | Meaning |
| --- | --- |
| Panel Each Side | Chordwise panels on each aerofoil surface |
| Panel Chord | Spanwise panels per semi-span (legacy column name) |
| Time | Wall / combo time [s] |
| Cl Sec1–3 | Sectional lift at the three tap stations |

Newer sweeps from `automation/automaterun.py --sweep` use clearer headers (`Panel Spanwise`, separate combo/wall times).
