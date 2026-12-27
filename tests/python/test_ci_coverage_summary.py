"""
Unit Tests for ``.github/scripts/summarize_matlab_coverage.py``.

Covers Cobertura XML deduplication, Markdown summary generation, graceful
degradation on missing reports, and Shields.io endpoint JSON badge generation.

Author: Lukas von Erdmannsdorff
"""

import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import load_coverage_summary_module


class TestMatlabCoverageSummary(unittest.TestCase):
    """Tests Cobertura coverage aggregation, Markdown reporting, and badge generation."""

    def test_cobertura_deduplication_and_markdown_summary(self) -> None:
        """Verifies duplicate class merging, NaN branch attrs, interactive exclusion, and Markdown output."""
        mod = load_coverage_summary_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cov_xml = tmp / "coverage.xml"
            junit_xml = tmp / "testResults.xml"
            issues_json = tmp / "code_issues.json"
            summary_md = tmp / "summary.md"

            # Cobertura XML mirroring MATLAB's real <source>.../+HERA/</source> layout, 'NaN' branch attrs,
            # Windows/POSIX paths, duplicate class entries for one file, and a 0-line file
            cov_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<coverage lines-covered="3" lines-valid="4" line-rate="0.75" branches-covered="NaN" branches-valid="NaN" branch-rate="NaN">
  <sources>
    <source>/work/+HERA/</source>
  </sources>
  <packages>
    <package name="HERA">
      <classes>
        <class name="calculate_ranking" filename="calculate_ranking.m">
          <lines>
            <line number="10" hits="1"/>
            <line number="11" hits="0"/>
          </lines>
        </class>
        <class name="calculate_ranking_local" filename="C:\\work\\+HERA\\calculate_ranking.m">
          <lines>
            <line number="11" hits="3"/>
            <line number="12" hits="0"/>
          </lines>
        </class>
        <class name="cliffs_delta" filename="+stats/cliffs_delta.m">
          <lines>
            <line number="5" hits="4"/>
          </lines>
        </class>
        <class name="empty_helper" filename="+run/empty_helper.m">
          <lines/>
        </class>
        <class name="MainConfig" filename="+start/MainConfig.m">
          <lines>
            <line number="1" hits="0"/>
            <line number="2" hits="0"/>
          </lines>
        </class>
      </classes>
    </package>
  </packages>
</coverage>
""",
                encoding="utf-8",
            )
            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="30" failures="0" errors="0" skipped="0" time="12.5">
    <testcase classname="HERA.test.UnitTests" name="test_example" time="0.1"/>
  </testsuite>
</testsuites>
""",
                encoding="utf-8",
            )
            issues_json.write_text(
                json.dumps(
                    {
                        "release": "R2025b",
                        "file_count": 96,
                        "error_count": 0,
                        "warning_count": 0,
                        "info_count": 0,
                        "passed": True,
                    }
                ),
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(cov_xml),
                        "--junit-xml",
                        str(junit_xml),
                        "--code-issues-json",
                        str(issues_json),
                        "--trigger",
                        "v1.6.0",
                        "--summary-file",
                        str(summary_md),
                    ]
                )
            self.assertEqual(rc, 0)
            out = summary_md.read_text(encoding="utf-8")
            self.assertIn("`v1.6.0`", out)
            self.assertIn("**30/30** passed", out)
            self.assertIn("**0** errors, **0** warnings", out)
            # Overall: 3 covered / 6 valid = 50.0% across 4 files; Non-Interactive (excl. MainConfig.m): 3/4 = 75.0%
            self.assertIn("**50.0%** (3 / 6 executable lines across 4 production files", out)
            self.assertIn("Non-Interactive Code Coverage", out)
            self.assertIn("**75.0%** (3 / 4 executable lines across 3 files; excludes 1 interactive CLI menu file)", out)
            self.assertIn("`+HERA (core)`", out)
            self.assertIn("`+HERA/+stats`", out)
            self.assertIn("`+HERA/+run/empty_helper.m` | 0 / 0 | N/A |", out)

    def test_missing_reports_degrade_gracefully(self) -> None:
        """Verifies missing XML/JSON artifacts produce warning rows and exit code 0."""
        mod = load_coverage_summary_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            summary_md = tmp / "missing_summary.md"
            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(tmp / "nope_cov.xml"),
                        "--junit-xml",
                        str(tmp / "nope_junit.xml"),
                        "--code-issues-json",
                        str(tmp / "nope_issues.json"),
                        "--summary-file",
                        str(summary_md),
                    ]
                )
            self.assertEqual(rc, 0)
            out = summary_md.read_text(encoding="utf-8")
            self.assertIn("`testResults.xml` not found", out)
            self.assertIn("`coverage.xml` not found", out)

    def test_badge_json_generation_and_color_scale(self) -> None:
        """Verifies Shields.io endpoint JSON badge generation and industry-standard color tiers."""
        mod = load_coverage_summary_module()

        # Verify HERA-harmonized industry-standard color thresholds
        self.assertEqual(mod.coverage_badge_color(95.0), "219653")
        self.assertEqual(mod.coverage_badge_color(85.0), "27AE60")
        self.assertEqual(mod.coverage_badge_color(75.0), "97CA00")
        self.assertEqual(mod.coverage_badge_color(65.0), "F2C94C")
        self.assertEqual(mod.coverage_badge_color(55.0), "F2994A")
        self.assertEqual(mod.coverage_badge_color(40.0), "EB5757")
        self.assertEqual(mod.coverage_badge_color(None), "828282")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cov_xml = tmp / "coverage.xml"
            junit_xml = tmp / "testResults.xml"
            summary_md = tmp / "summary.md"
            badge_dir = tmp / "badges"

            # 8 covered / 10 valid across all production files = 80.0% (includes interactive CLI file)
            cov_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<coverage>
  <sources><source>/work/+HERA/</source></sources>
  <packages>
    <package name="HERA">
      <classes>
        <class name="core" filename="calculate_ranking.m">
          <lines>
            <line number="1" hits="1"/><line number="2" hits="1"/>
            <line number="3" hits="1"/><line number="4" hits="1"/>
            <line number="5" hits="1"/><line number="6" hits="1"/>
            <line number="7" hits="1"/><line number="8" hits="1"/>
          </lines>
        </class>
        <class name="menu" filename="+start/MainConfig.m">
          <lines>
            <line number="1" hits="0"/><line number="2" hits="0"/>
          </lines>
        </class>
      </classes>
    </package>
  </packages>
</coverage>
""",
                encoding="utf-8",
            )
            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="85" failures="0" errors="0" skipped="0" time="42.0"/>
</testsuites>
""",
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(cov_xml),
                        "--junit-xml",
                        str(junit_xml),
                        "--summary-file",
                        str(summary_md),
                        "--badge-dir",
                        str(badge_dir),
                    ]
                )
            self.assertEqual(rc, 0)

            cov_badge = json.loads((badge_dir / "coverage.json").read_text(encoding="utf-8"))
            self.assertEqual(cov_badge["schemaVersion"], 1)
            self.assertEqual(cov_badge["label"], "Coverage")
            self.assertEqual(cov_badge["message"], "80.0%")
            self.assertEqual(cov_badge["color"], "27AE60")
            self.assertEqual(cov_badge["labelColor"], "333333")
            self.assertEqual(cov_badge["style"], "flat-square")
            self.assertIn("xmlns='http://www.w3.org/2000/svg'", cov_badge["logoSvg"])
            self.assertGreaterEqual(cov_badge["cacheSeconds"], 300)

            tests_badge = json.loads((badge_dir / "tests.json").read_text(encoding="utf-8"))
            self.assertEqual(tests_badge["schemaVersion"], 1)
            self.assertEqual(tests_badge["label"], "MATLAB Tests")
            self.assertEqual(tests_badge["message"], "85/85 passing")
            self.assertEqual(tests_badge["color"], "27AE60")
            self.assertEqual(tests_badge["labelColor"], "333333")
            self.assertEqual(tests_badge["namedLogo"], "githubactions")
            self.assertEqual(tests_badge["logoColor"], "FFFFFF")
            self.assertNotIn("isError", tests_badge)

    def test_badge_json_failing_tests_and_missing_reports(self) -> None:
        """Verifies failing test suites emit an error badge and missing inputs never write N/A badges."""
        mod = load_coverage_summary_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            junit_xml = tmp / "testResults.xml"
            badge_dir = tmp / "badges"
            summary_md = tmp / "summary.md"

            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="10" failures="1" errors="1" skipped="0" time="3.2">
    <testcase classname="HERA.test.UnitTests" name="test_fail"><failure message="boom"/></testcase>
    <testcase classname="HERA.test.UnitTests" name="test_err"><error message="err"/></testcase>
  </testsuite>
</testsuites>
""",
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(tmp / "missing_cov.xml"),
                        "--junit-xml",
                        str(junit_xml),
                        "--summary-file",
                        str(summary_md),
                        "--badge-dir",
                        str(badge_dir),
                    ]
                )
            self.assertEqual(rc, 0)
            self.assertFalse((badge_dir / "coverage.json").exists())
            tests_badge = json.loads((badge_dir / "tests.json").read_text(encoding="utf-8"))
            self.assertEqual(tests_badge["message"], "2/10 failing")
            self.assertEqual(tests_badge["color"], "EB5757")
            self.assertTrue(tests_badge["isError"])


if __name__ == "__main__":
    unittest.main()
