# Monte Carlo lessons

The lesson notebook is a teaching layer; it is not a rewrite of the numerical engine.

## Lesson 02: Monte Carlo criticality of a bare slab

- \`02_mc_keff.ipynb\`: student-facing interactive lesson.
- \`02_mc_keff.py\`: Jupytext percent-format source for version control and editing.
- \`mc_keff.py\`: supplied to the JupyterLite lesson directory by the publisher from the canonical engine at \`lecture_codes/code/mc/mc_keff.py\`.
- \`rng.py\`: supplied beside the engine from \`lecture_codes/code/mc/rng.py\`.

The publisher copies the two dependencies byte-for-byte into
\`files/monte-carlo-deterministic-methods/lessons/\`. The notebook therefore
uses a normal import:

\`\`\`python
from mc_keff import run, MATERIALS
\`\`\`

Do not convert or edit the engine to make it notebook-aware. Its command-line
entry point remains protected by \`if __name__ == "__main__"\`, so importing it
does not execute the CLI. Keep the canonical engine in \`lecture_codes/code/mc\`;
the publisher makes the browser-workspace copies during deployment.

## Rebuild the notebook from the editable lesson source

From the repository root:

\`\`\`bash
python -m pip install jupytext
jupytext --to ipynb lecture/MonteCarlo_Deterministic_Methodds/lessons/02_mc_keff.py
\`\`\`

To test the engine locally, run from the engine directory or put that directory
on Python's import path. The JupyterLite publisher stages the imports beside
the notebook automatically.
