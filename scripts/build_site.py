#!/usr/bin/env python3
"""Build the complete site: publish -> split -> sidebar -> search index."""
from __future__ import annotations
import sys
from pathlib import Path
from publish_lecture_courses import main as publish
from build_lesson_pages import main as build_lessons, inject_sidebar_into_course_pages, generate_search_index
from build_notebook_lessons import build_notebook_pages 
SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))

from publish_lecture_courses import main as publish              # noqa: E402
from build_lesson_pages import (                                 # noqa: E402
    main as build_lessons,
    inject_sidebar_into_course_pages,
    generate_search_index,
)


def main() -> None:
  
    print("==> 1/5 Publishing course content")
    publish()
    
    print("==> 2/5 Splitting legacy lessons (if any)")
    build_lessons()
    
    print("==> 3/5 Injecting lesson sidebar")
    inject_sidebar_into_course_pages()
    
    print("==> 4/5 Building Interactive Notebook Pages")
    build_notebook_pages()
    
    print("==> 5/5 Writing search index")
    generate_search_index()
    print("==> Done.")

if __name__ == "__main__":
    main()

