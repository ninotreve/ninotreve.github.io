"""Checks for shared-data integrity and safe PDF publication."""

import hashlib
import importlib.util
import io
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import yaml

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("build_cv", ROOT / "script/build-cv.py")
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)


class CVBuildTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        for directory in ("cv", "_data", "script"):
            shutil.copytree(ROOT / directory, self.root / directory)
        self.data = builder.load_data(self.root)

    def write_data(self):
        (self.root / "_data/cv.yml").write_text(yaml.safe_dump(self.data))

    def test_plain_text_is_escaped_for_latex(self):
        self.data["publications"][0]["title"] = "R&D: 50% of $x_1$ costs #1 {test} ~ ^ " + chr(92)
        document = builder.render(self.data, self.root)
        self.assertIn(
            r"R\&D: 50\% of \$x\_1\$ costs \#1 \{test\} \textasciitilde{} \textasciicircum{} \textbackslash{}",
            document,
        )

    def test_duplicate_publication_numbers_are_rejected(self):
        self.data["publications"][0]["cv_number"] = self.data["publications"][1]["cv_number"]
        self.write_data()
        with self.assertRaisesRegex(ValueError, "Duplicate publication cv_number"):
            builder.load_data(self.root)

    def test_unknown_award_reference_is_rejected(self):
        self.data["teaching"][0]["award_id"] = "nonexistent-award"
        self.write_data()
        with self.assertRaisesRegex(ValueError, "Unknown teaching award"):
            builder.load_data(self.root)

    def test_build_fingerprint_detects_data_and_pdf_changes(self):
        pdf = b"%PDF-1.7\nexisting CV\n%%EOF\n"
        path = self.root / builder.PDF_PATH
        builder.atomic_write(path, pdf)
        digest = builder.source_digest(self.root)
        builder.atomic_write(self.root / builder.BUILD_INFO, yaml.safe_dump({
            "updated": "2026-11-04", "source_sha256": digest,
            "pdf_sha256": hashlib.sha256(pdf).hexdigest(),
        }).encode())
        self.assertTrue(builder.current(self.root, digest))
        self.data["publications"][0]["title"] += " (updated)"
        self.write_data()
        self.assertFalse(builder.current(self.root, builder.source_digest(self.root)))
        path.write_bytes(pdf + b"modified")
        self.assertFalse(builder.current(self.root, digest))

    def test_compiler_failure_preserves_previous_pdf_and_metadata(self):
        pdf, info = self.root / builder.PDF_PATH, self.root / builder.BUILD_INFO
        builder.atomic_write(pdf, b"previous PDF")
        builder.atomic_write(info, b"previous metadata")
        failure = subprocess.CompletedProcess(args=[], returncode=1, stdout="LaTeX error")
        with patch.object(builder.shutil, "which", return_value="latexmk"):
            with patch.object(builder.subprocess, "run", return_value=failure), patch.object(builder.sys, "stderr", io.StringIO()):
                with self.assertRaisesRegex(ValueError, "previous public PDF is unchanged"):
                    builder.build(self.root)
        self.assertEqual(pdf.read_bytes(), b"previous PDF")
        self.assertEqual(info.read_bytes(), b"previous metadata")


if __name__ == "__main__":
    unittest.main()
