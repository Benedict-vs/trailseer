# TrailSeer

*Trail* + *seeing*: streak tomography — Turbulence profiling (C_n²(h), jet-level wind) from the wobble of satellite streaks in ordinary long-exposure images.

![feasibility](figures/streak_feasibility.png)

- Full write-up: [`docs/HANDOFF.md`](docs/HANDOFF.md)
- Claude Code briefing: [`CLAUDE.md`](CLAUDE.md)

## Quick start

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/feasibility.py      # regenerates figures/streak_feasibility.png
python scripts/aperture_scan.py    # wobble / corner freq / defocus vs aperture (~1 min)
```

## First prompt for Claude Code

> Read CLAUDE.md and docs/HANDOFF.md. Then plan Stage 1 (end-to-end JAX simulation) as described in CLAUDE.md: propose the module interfaces and the validation test that checks the phase-screen PSD against the analytic forward model, and ask me anything you need before writing code.
