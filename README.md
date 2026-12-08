# Joint Loss

A saved-result inspector for correlated two-atom loss, matched marginals and reset-sensitive observables, based on PPVM research by Xiu-Zhe Luo, David Plankensteiner and collaborators including Stefan Krastanov.

The website opens a real saved case, compares all three channels, steps through loss/reset operations, exposes marginal/joint/population/observable values and exports provenance-bearing JSON or filtered CSV. It does not run a quantum simulator in the browser. Start with case 1747, then compare the retained higher-error case 2007.

## Reproduce

Python 3.12 or later and NumPy 2.4.4; Rust/Cargo with the pinned dependency's supported compiler (original run used rustc/cargo 1.96.0). Cargo needs network access to resolve the pinned official source and registry dependencies.

```sh
python3 -m pip install -r requirements.txt
python3 research/check.py
python3 research/controls.py --skip-replay
python3 research/fresh_check.py
python3 build_site.py
python3 -m http.server 8000 --directory website
```

`fresh_check.py` builds the locked native adapter, runs two fresh dense/native studies in temporary directories, checks same-environment bytes, independently validates fresh outputs and compares every fresh study scalar to the preserved originals at absolute tolerance 1e-11. Saved raw outputs are never overwritten. A standalone new dense run uses `python3 research/study.py --output /new/empty/path`. Run the native binary with the cohort path and desired output path to produce the companion operator file. `research/check.py --results /path --report /path/report.json` validates that result bundle against the exact-rational oracle.

The original protocol/cohort seal predates scoring. `research/freeze.py` documents construction; do not overwrite frozen inputs for routine reproduction. Original macOS Python 3.14.7/NumPy 2.4.4 timings are execution records, not speed benchmarks.

See FINDINGS.md, PROTOCOL.md, SOURCES.md, DEVIATIONS.md, QA.md and NOTICE.md. The scientific counts describe an authored finite domain; they do not establish real-device fidelity, an improved quantum algorithm or a full paper reproduction.
