# Computational Physics — Course Portal

This repository contains course material, numerical examples and scientific-computing resources.

## Published course website

- Course home: https://salemph.github.io/computational_physics-course/
- Course overview: https://salemph.github.io/computational_physics-course/course/
- Numerov method: https://salemph.github.io/computational_physics-course/course/numerov.html
- Special functions: https://salemph.github.io/computational_physics-course/course/special-functions.html
- Exercises and solutions: https://salemph.github.io/computational_physics-course/course/exercises.html
- Code library: https://salemph.github.io/computational_physics-course/course/resources.html

## Course content

### Volume I — Numerov method and quantum problems
Theory, recurrence relation, free-particle and bound-state calculations, scattering from a square barrier, harmonic oscillator, convergence, stability and worked exercises.

### Volume II — Special functions
Computational examples involving Laguerre, Legendre, Bessel and spherical Bessel functions, with applications to hydrogenic states, the rigid rotor and well problems.

## Running the examples locally

```bash
git clone https://github.com/salemph/computational_physics-course.git
cd computational_physics-course
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Run scripts from the corresponding Python source directory. For Fortran examples, use a compatible Fortran 90 compiler and consult source comments.

## Repository layout

- `PT724_drali/` — original course notes, PDFs, exercises, Python and Fortran source files.
- `course/` — static HTML course pages published through GitHub Pages.
- `assets/` — styles and navigation script.
- `archive/` — preserved previous homepage and retired JupyterLite entry page.

The interactive JupyterLite runtime is no longer the primary course delivery method. The static course site does not require a browser kernel or server-side execution.
