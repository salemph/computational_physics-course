from publish_lecture_courses import main as publish
from build_lesson_pages import main as build_lessons, inject_sidebar_into_course_pages, generate_search_index

def main():
    publish()
    build_lessons()
    inject_sidebar_into_course_pages()
    generate_search_index()