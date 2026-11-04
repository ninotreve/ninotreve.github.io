# Yuejia Zhang's personal website

An academic homepage built with Jekyll and the [Minimal theme](https://github.com/pages-themes/minimal), hosted on GitHub Pages at [yuejiazhang.com](https://yuejiazhang.com).

## Editing content

- `index.md`: the handwritten research introduction.
- `_data/cv.yml`: shared education, publications, talks, awards, teaching, service, and skills for the homepage and PDF.
- `_includes/academic-cv.html`: homepage presentation of the shared records.
- `cv/main.tex.j2`: the moderncv template for the PDF.
- `cv/*.tex`: the CV's handwritten research profile, interests, and detailed research descriptions.
- `other.md`: interests outside research.
- `_config.yml`: name, contact details, photo, site description, and domain.
- `attachment/`: slides, posters, and other downloadable documents.
- `_layouts/default.html`: shared page layout and homepage section navigation.
- `assets/css/style.scss`: custom styles and responsive layout.

Keep the section IDs in `_includes/academic-cv.html` in sync with the navigation links in `_layouts/default.html`.

## Building the CV

The homepage and PDF read the same facts from `_data/cv.yml`. Keep this file as the source of truth;
the older copy in `postdoc-applications/CV` is not automatically synchronized.
The personal introduction and detailed CV prose can still be edited independently.

One-time prerequisites:

- Python 3.10 or newer, with the packages in `cv/requirements.txt`.
- TeX Live with `latexmk`, XeLaTeX, `moderncv`, `enumitem`, `needspace`, and `fontspec`.
- Fonts: Linux Libertine O, Linux Biolinum O, and Inconsolata.

Install the Python dependencies in a virtual environment if needed:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r cv/requirements.txt
```

After editing the shared data, run:

```sh
make cv
```

This compiles `attachment/CV_Yuejia_Zhang.pdf` and records its source fingerprint and update date
in `_data/cv_build.yml`. The homepage reads the YAML directly when Jekyll builds, and links to the PDF.
The source files are included in this repository; a checkout no longer needs the separate applications directory.
The original CV's moderncv banking style, colors, fonts, and research descriptions are retained.

For publications, use `status: preprint`, `accepted`, or `published`. The homepage groups them by status,
and both outputs derive the publication wording from that status. Add a unique `id` and `cv_number`
for each new paper; keep existing numbers stable. Research descriptions refer to the mCDFCI paper
through a generated reference, rather than a separately maintained number.

For awards, `homepage: true` selects those shown on the homepage; the CV includes all awards.
For talks, `cv: true` selects a talk for the CV, and each event has separate `homepage` and `cv` visibility flags.
Event dates use `YYYY-MM-DD` (or `YYYY-MM` when only the month is known); city and country are shared.
An optional `short_name` provides the conference abbreviation used in the CV, while the homepage uses the full name.
Skills have similar visibility flags and a `cv_order` for the PDF. An entry in `teaching` can reference an award's
`id` through `award_id`, so the award name is maintained once.

Compilation failures leave the last successful public PDF unchanged. Temporary LaTeX files are ignored
under `.cv-build/`; failed builds retain logs there. Builds with unchanged inputs skip compilation.
To rebuild anyway, run `python3 script/build-cv.py --force`.

Before publishing, check that the committed PDF matches the shared data:

```sh
make check-cv
make test
```

Commit `_data/cv.yml`, the relevant templates, `attachment/CV_Yuejia_Zhang.pdf`, and `_data/cv_build.yml`
together. GitHub Pages does not compile the LaTeX sources by itself; `make cv` produces the PDF locally.

## Previewing locally

With Ruby and Bundler installed, run these commands from the repository root:

```sh
bundle install
make serve
```

Open the local URL printed by Jekyll (usually `http://localhost:4000`).
Restart Jekyll after changing `_config.yml`.

To build without starting a server:

```sh
make build
```

Both commands build the CV first, so the PDF matches the shared data used by Jekyll.
The generated website is written to `_site/`, which is ignored by Git.
Publishing is controlled by this repository's GitHub Pages settings; local edits do not update the live site.

## Images

The homepage loads `assets/img/photo-web.jpg`, a compressed 540 × 405 JPEG.
The original photograph is retained as `assets/img/photo.jpg`.
If replacing the displayed image, update `photo`, `photo_width`, and `photo_height` in `_config.yml` to match it.
Use a web-sized copy rather than loading a full-resolution original.

## Theme attribution

The site uses the Minimal theme by [orderedlist](https://github.com/orderedlist) and the GitHub Pages theme maintainers.
The original theme license is retained in `LICENSE`.
