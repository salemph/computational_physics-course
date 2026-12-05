# Adding a course to the Computational Physics website

The course directory is generated from metadata. You do not edit the public course catalogue by hand.

## Add a course

1. Create a folder under `courses/` using a lowercase kebab-case ID, for example `courses/finite-elements/`.
2. Copy `courses/_template/course.json.example` to `courses/finite-elements/course.json`.
3. Edit the metadata: title, description, level, tags, modules and the JupyterLite workspace folder.
4. Add the course notebooks and supporting files to the JupyterLite preloaded workspace source (see the repository's JupyterLite build source and deployment process). The public browser lab is served at `/computational_physics-course/lab/`.
5. Add or update the course's teaching page under `course/` if the course needs a dedicated theory page.
6. Commit and push the new `courses/<id>/course.json` to `main`.

## What updates automatically

A GitHub Actions workflow scans every `courses/*/course.json`, validates required fields and unique IDs, generates `course/catalog.json`, and commits the updated catalogue to the `gh-pages` publishing branch. The course overview reads that catalogue dynamically, so new courses appear without editing the homepage navigation or catalogue HTML.

## Course metadata

Required: `slug`, `title`, `description`, `workspace_url`.

Recommended: `subtitle`, `level`, `category`, `tags`, `modules`, and `workspace_path`.

The JupyterLite workspace is browser-local. Students should download or export notebooks they want to keep; browser storage is not a shared student account or central submission system.
