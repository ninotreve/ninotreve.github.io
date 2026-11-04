#!/usr/bin/env python3
"""Build the public CV from the same facts that Jekyll reads for the homepage."""

import argparse
from datetime import date, datetime
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zoneinfo import ZoneInfo

try:
    import yaml
    from jinja2 import Environment, FileSystemLoader, StrictUndefined, TemplateError
except ImportError as exc:
    raise SystemExit(
        "Install the CV dependencies first: python3 -m pip install -r cv/requirements.txt"
    ) from exc


ROOT = Path(__file__).resolve().parent.parent
PDF_PATH = Path("attachment/CV_Yuejia_Zhang.pdf")
BUILD_INFO = Path("_data/cv_build.yml")
MONTHS = (
    "January", "February", "March", "April", "May", "June",
    "July", "August", "September", "October", "November", "December",
)


def tex(value):
    """Escape plain shared data; only the handwritten .tex files contain TeX."""
    replacements = {
        "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
        "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
        "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
    }
    return "".join(replacements.get(char, char) for char in str(value))


def month_year(value):
    parsed = date.fromisoformat(value + "-01" if len(value) == 7 else value)
    return f"{MONTHS[parsed.month - 1]} {parsed.year}"


def long_date(value):
    parsed = date.fromisoformat(value)
    return f"{MONTHS[parsed.month - 1]} {parsed.day}, {parsed.year}"


def years(entry):
    end = entry.get("expected_degree", entry["end"])
    return f"{entry['start'][:4]}--{end[:4] if end != 'present' else 'present'}"


def load_data(root):
    data = yaml.safe_load((root / "_data/cv.yml").read_text())
    if not isinstance(data, dict):
        raise ValueError("_data/cv.yml must contain a mapping")
    if not isinstance(data.get("person"), dict):
        raise ValueError("Missing person in _data/cv.yml")
    for section in (
        "experiences", "publications", "software", "talks", "awards",
        "teaching", "service", "skills",
    ):
        if not isinstance(data.get(section), list):
            raise ValueError(f"{section} must be a list in _data/cv.yml")
    for section in ("experiences", "publications", "awards"):
        ids = [entry["id"] for entry in data[section]]
        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate IDs in {section}")
    experiences = {entry["id"]: entry for entry in data["experiences"]}
    for required in ("phd", "epfl", "bsc"):
        if required not in experiences:
            raise ValueError(f"The CV template requires the experience ID {required}")
    for entry in data["experiences"]:
        if len(entry["start"]) == 4:
            date(int(entry["start"]), 1, 1)
        else:
            date.fromisoformat(entry["start"])
        for key in ("end", "expected_degree", "defended"):
            if key in entry and entry[key] != "present":
                date.fromisoformat(entry[key])
    numbers = [paper["cv_number"] for paper in data["publications"]]
    if any(type(number) is not int or number < 1 for number in numbers):
        raise ValueError("Publication cv_number values must be positive integers")
    if len(numbers) != len(set(numbers)):
        raise ValueError("Duplicate publication cv_number values")
    if "mcdfci" not in {paper["id"] for paper in data["publications"]}:
        raise ValueError("The research descriptions reference publication ID mcdfci")
    for paper in data["publications"]:
        if paper["status"] not in ("preprint", "accepted", "published"):
            raise ValueError(f"Unknown publication status: {paper['status']}")
        if paper["status"] != "preprint" and not paper.get("venue"):
            raise ValueError(f"Missing venue for {paper['id']}")
    awards = {award["id"] for award in data["awards"]}
    for entry in data["teaching"]:
        if entry.get("award_id") and entry["award_id"] not in awards:
            raise ValueError(f"Unknown teaching award: {entry['award_id']}")
    return data


def render(data, root):
    environment = Environment(
        loader=FileSystemLoader(root / "cv"),
        undefined=StrictUndefined,
        autoescape=False,
        block_start_string="<%", block_end_string="%>",
        variable_start_string="<<", variable_end_string=">>",
        trim_blocks=True, lstrip_blocks=True,
        keep_trailing_newline=True,
    )
    environment.filters.update(tex=tex, month_year=month_year, long_date=long_date, years=years)
    return environment.get_template("main.tex.j2").render(
        cv=data,
        experiences={entry["id"]: entry for entry in data["experiences"]},
        numbers={paper["id"]: paper["cv_number"] for paper in data["publications"]},
    )


def source_digest(root):
    sources = [root / "_data/cv.yml", root / "script/build-cv.py"]
    sources.extend(sorted((root / "cv").glob("*")))
    digest = hashlib.sha256()
    for source in sources:
        if source.is_file():
            digest.update(source.relative_to(root).as_posix().encode())
            digest.update(b"\0")
            digest.update(source.read_bytes())
            digest.update(b"\0")
    return digest.hexdigest()


def current(root, digest):
    pdf, info = root / PDF_PATH, root / BUILD_INFO
    if not pdf.is_file() or not info.is_file():
        return False
    metadata = yaml.safe_load(info.read_text())
    if not isinstance(metadata, dict):
        return False
    return (
        metadata.get("source_sha256") == digest
        and metadata.get("pdf_sha256") == hashlib.sha256(pdf.read_bytes()).hexdigest()
    )


def atomic_write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(content)
        temporary.chmod(0o644)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def build(root=ROOT, check=False, force=False):
    data = load_data(root)
    document = render(data, root)
    digest = source_digest(root)
    if current(root, digest) and not force:
        print(f"CV is up to date: {PDF_PATH}")
        return
    if check:
        raise ValueError("CV is missing or out of date. Run make cv before publishing.")
    compiler = shutil.which("latexmk")
    if compiler is None or shutil.which("xelatex") is None:
        raise ValueError("Install TeX Live with latexmk, XeLaTeX, moderncv, and the fonts listed in README.md.")
    build_root = root / ".cv-build"
    build_root.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="cv-", dir=build_root))
    (work / "main.tex").write_text(document)
    for source in (root / "cv").glob("*.tex"):
        shutil.copyfile(source, work / source.name)
    result = subprocess.run(
        [compiler, "-norc", "-xelatex", "-interaction=nonstopmode", "-halt-on-error",
         "-file-line-error", "-no-shell-escape", "main.tex"],
        cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if result.returncode:
        print("\n".join(result.stdout.splitlines()[-35:]), file=sys.stderr)
        raise ValueError(f"CV compilation failed; the previous public PDF is unchanged. Logs: {work}")
    pdf = (work / "main.pdf").read_bytes()
    if not pdf.startswith(b"%PDF-"):
        raise ValueError(f"Compiler did not produce a PDF. Logs: {work}")
    if source_digest(root) != digest:
        raise ValueError("CV sources changed during compilation. Please run make cv again.")
    updated = datetime.now(ZoneInfo("Asia/Shanghai")).date().isoformat()
    metadata = yaml.safe_dump({
        "updated": updated, "source_sha256": digest,
        "pdf_sha256": hashlib.sha256(pdf).hexdigest(),
    }, sort_keys=False).encode()
    atomic_write(root / PDF_PATH, pdf)
    atomic_write(root / BUILD_INFO, metadata)
    warnings = [line for line in result.stdout.splitlines() if "Overfull" in line]
    if warnings:
        print("Layout warnings:\n" + "\n".join(warnings), file=sys.stderr)
        print(f"Build log: {work / 'main.log'}", file=sys.stderr)
    else:
        shutil.rmtree(work)
    print(f"Built {PDF_PATH} ({len(pdf):,} bytes); updated {updated}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="fail if the shared data and PDF differ")
    mode.add_argument("--force", action="store_true", help="recompile even when sources are unchanged")
    args = parser.parse_args()
    try:
        build(check=args.check, force=args.force)
    except (ValueError, KeyError, TypeError, OSError, yaml.YAMLError, TemplateError) as exc:
        parser.exit(1, f"CV build error: {exc}\n")


if __name__ == "__main__":
    main()
