# Panel code

3D panel package used in the AE3 high-aspect-ratio wing lab.

| Path | Role |
| --- | --- |
| `src/geowing.f` | Interactive wing geometry / mesh generator |
| `src/combo.f` | Vortex-ring + source panel solver (Willden) |
| `bin/unix/` | Linux x86_64 ELF binaries (as provided; rebuild on macOS) |
| `bin/windows/` | `.exe` + `libgfortran-3.dll` |
| `inputs/` | Canonical `aerofoil.dat`, `stream.dat`, … |
| `run/` | Working directory used by `automation/automaterun.py` |

Copy fresh inputs into `run/` before a clean solve if files have been overwritten:

```bash
cp inputs/* run/
ln -sfn ../bin/unix/geowing run/geowing
ln -sfn ../bin/unix/combo run/combo
```
