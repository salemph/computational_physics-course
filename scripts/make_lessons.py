#!/usr/bin/env python3
"""Build Jupyter notebooks from Jupytext lesson sources and execute-test them.

Lesson notebooks are generated from pedagogical percent-format Python files.
Numerical engines remain ordinary importable modules and are staged beside the
notebook for execution. Executed outputs are deliberately not committed.
"""
from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import jupytext
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
LECTURE = ROOT / "lecture"


def dependencies_for(course: Path, lesson_dir: Path, temp_dir: Path) -> None:
    # Optional helper modules stored with a lesson.
    for helper in lesson_dir.glob("*.py"):
        if helper.name.startswith("_"):
            continue
        shutil.copy2(helper, temp_dir / helper.name)

    # The Monte Carlo lesson imports the canonical engine and RNG. Copy these
    # unchanged from their source-of-truth location; do not patch either file.
    if course.name == "MonteCarlo_Deterministic_Methodds":
        engine_dir = course / "lecture_codes" / "code" / "mc"
        for name in ("mc_keff.py", "rng.py"):
            source = engine_dir / name
            if not source.is_file():
                raise FileNotFoundError(f"Missing required lesson dependency: {source}")
            shutil.copy2(source, temp_dir / name)


def main() -> None:
    if not LECTURE.is_dir():
        raise SystemExit(f"Missing lecture source directory: {LECTURE}")

    sources = sorted(LECTURE.glob("**/lessons/*.py"))
    sources = [
        p for p in sources
        if p.is_file() and not p.name.startswith("_")
        and p.name not in {"mc_keff.py", "rng.py"}
    ]
    if not sources:
        print("No Jupytext lesson sources found; nothing to build.")
        return

    for source in sources:
        course = source.parents[1]
        notebook_path = source.with_suffix(".ipynb")

        # Keep the notebook in sync with the editable Jupytext source.
        notebook = jupytext.read(source)
        notebook.metadata.setdefault("kernelspec", {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
        })
        jupytext.write(notebook, notebook_path)

        # Execute a temporary copy with the required imports beside it. This
        # verifies every cell without committing bulky or machine-specific
        # output, execution counts, or generated figures to the source notebook.
        with tempfile.TemporaryDirectory(prefix="course-lesson-") as temp:
            temp_dir = Path(temp)
            shutil.copy2(notebook_path, temp_dir / notebook_path.name)
            dependencies_for(course, source.parent, temp_dir)
            staged = jupytext.read(temp_dir / notebook_path.name)
            NotebookClient(
                staged,
                timeout=900,
                kernel_name="python3",
                allow_errors=False,
            ).execute(cwd=str(temp_dir))

        print(f"Built and executed: {source.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
