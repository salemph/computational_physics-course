# Computational Physics — course notes with runnable programs

Website: <https://salemph.github.io/computational_physics-course/> (introduction) ·
<https://salemph.github.io/computational_physics-course/docs/index.html> (the notes)

Three courses, each organised as **subjects** (parts / chapters, one folder each) and
**sub-subjects** (sections, one page each):

| Course | Manuscript (source of truth) | Programs |
|---|---|---|
| Numerov method | `lecture/Numerov/Numerov_codes/numerov-special-functions/vol1_numerov/docs/{course,solutions}/*.md` | `vol1_numerov/{python,fortran,exercises}` |
| Special functions | `lecture/Numerov/Numerov_codes/numerov-special-functions/vol2_special_functions/docs/part*.md` | `vol2_special_functions/{python,fortran}` |
| Monte Carlo and deterministic methods | `lecture/MonteCarlo_Deterministic_Methods/manuscript/mc_course.md` | `lecture/MonteCarlo_Deterministic_Methods/lecture_codes/code` |

Every program listing on the site has a **▶ Run** button: Python runs in the browser with
[Pyodide](https://pyodide.org) (NumPy, SciPy, Matplotlib, mpmath), Fortran is compiled with
gfortran and run on [Compiler Explorer](https://godbolt.org). Listings can be edited before
running, and the recorded reference output is shown under each program.

## Build

```bash
pip install -r docs/requirements.txt
python3 scripts/build_docs.py              # manuscripts -> docs/<course>/..., docs/_static/code, site/index.html
sphinx-build -W -b html docs site/docs     # -> site/docs
python3 -m http.server -d site             # preview at http://localhost:8000
```

`docs/<course>/` and `docs/_static/code/` are generated — edit the manuscripts and programs in
`lecture/`, then re-run `build_docs.py`. In a manuscript, `{{CODE:python:path}}` inserts a runnable
program and `![caption](path){width=80%}` a figure; `[@key]` citations are numbered from the
`refs*.py` bibliographies. The GitHub Action `build-and-deploy.yml` does all of this on every push
to `main`.

The Monte Carlo manuscript was converted once from the Word file with
`scripts/convert_mc_docx.py`; it is now edited as Markdown.

## Running the programs locally

```bash
cd lecture/MonteCarlo_Deterministic_Methods/lecture_codes/code/mc
gfortran -O2 -ffp-contract=off rng_mod.f90 mc_keff.f90 -o mc_keff && ./mc_keff     # no arguments: documented example
python3 mc_keff.py slab 2.256751 PUb 2000 50 250
```

All programs run without arguments (they then use the example from their header), and the
Python and Fortran versions print the same numbers.
