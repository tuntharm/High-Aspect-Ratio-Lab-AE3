# Automation

`automaterun.py` drives the interactive `geowing` prompts, runs `combo`, and optionally sweeps panel density.

```bash
pip install -r ../requirements.txt
python automaterun.py --chord 14 --span 8
python automaterun.py --sweep
```

Working directory for the Fortran codes: `../panel_code/run/`.
