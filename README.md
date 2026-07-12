# High Aspect Ratio Wing Lab — Aerodynamics 3

Imperial College London · **AERO60001 Aerodynamics 3** · 2023/24  
Lab: *Low Speed Flow Past a High Aspect Ratio Swept Wing*  
Supervisor: Dr Oliver Buxton

Panel-method prediction of \(C_p\) and sectional lift on a tapered swept half-wing, compared with wind-tunnel pressure taps. This repo packages the course panel codes, a Python automation for the resolution study, MATLAB post-processing, and selected results/figures.

<p align="center">
  <img src="results/figures/comparisons/CL_alpha_experiment.png" width="420" alt="Experimental CL vs alpha">
</p>

## What this project does

1. Build the lab wing geometry with `geowing` (GA(W)-1 section, \(\Lambda_{LE}=36.9^\circ\), taper 0.42, twist −1.5°).
2. Solve potential flow with `combo` (vortex-ring + constant-source 3D panel method, Willden).
3. Sweep panel density to see how section \(C_l\) and runtime change (`automation/automaterun.py`).
4. Compare panel \(C_p\) to manometer data with `analysis/data_processor.m`.

## Repository layout

```text
.
├── README.md
├── requirements.txt
├── docs/                      handout, theory notes, lecture captions
├── panel_code/
│   ├── src/                   geowing.f, combo.f
│   ├── bin/windows|unix/      prebuilt executables
│   ├── inputs/                aerofoil + stream/mesh seeds
│   ├── run/                   working directory for solves
│   └── panel_run*.m(lx)       quick MATLAB viewers
├── automation/
│   └── automaterun.py         interactive prompt driver + resolution sweep
├── analysis/
│   ├── data.xlsx              tunnel readings
│   ├── tapping_locations.txt
│   └── data_processor.m       experiment vs panel comparison
└── results/
    ├── resolution_study/      panel-count sweep CSV
    ├── panel_runs/deg*/       saved combo outputs by incidence
    ├── example_run/           sample sect_* / force.dat
    └── figures/               Cp and CL comparison plots
```

## Wing model (from lab handout)

| Quantity | Value |
| --- | --- |
| Semi-span \(s\) | 600 mm |
| Root chord \(c_0\) | 225 mm |
| Tip chord | 95 mm |
| Leading-edge sweep | 36.9° |
| Twist (root → tip) | −1.5° |
| Section | 17% GA(W)-1 |
| Tap stations \(y\) | 115 / 300 / 531 mm |

Target \(Re_{c_0} = 4\times 10^5\).

## Quick start

### Python resolution study

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# single solve (default 14 chordwise × 2 spanwise)
python automation/automaterun.py

# full sweep used for the preliminary oral work
python automation/automaterun.py --sweep
```

Binaries are invoked from `panel_code/run/` (Linux ELF under `bin/unix/`, or Windows `.exe`). On macOS, rebuild with `gfortran` first (see below).  
Sweep results write to `results/resolution_study/output_results.csv`.

### MATLAB experiment comparison

1. Close `analysis/data.xlsx` if open.
2. In MATLAB, `cd` into `analysis/`.
3. Run `data_processor.m`.

It loads panel outputs from `../results/panel_runs/deg<aoa>/`.

### Rebuilding Fortran (optional)

```bash
cd panel_code/src
gfortran -O2 -o ../bin/unix/geowing geowing.f
gfortran -O2 -o ../bin/unix/combo combo.f
```

Windows builds from the lab package live in `panel_code/bin/windows/` (needs `libgfortran-3.dll` beside the `.exe` files when run).

## Key results already in-repo

- **Resolution study:** `results/resolution_study/output_results.csv` — \(C_l\) at three stations vs panel count and wall time.
- **Incidence runs:** `results/panel_runs/deg0` … `deg16` (plus precision variants under some folders).
- **Figures:** best/worst \(C_p\) overlays and \(C_L(\alpha)\) curves under `results/figures/`.

## Course materials

See [`docs/NOTICE.md`](docs/NOTICE.md). Handout and theory PDFs are Imperial teaching materials included for portfolio reproducibility; rights remain with the college and original authors.

## Credits

- Lab design & teaching: Dr Oliver Buxton (Imperial Aeronautics)
- Panel solver lineage: R.H.J. Willden (`combo`)
- MATLAB processing base: Emilia Juda (Class of 2018); updates Francisco Oliveira (2023)
- Automation & packaging: Tharm (`tuntharm`)
