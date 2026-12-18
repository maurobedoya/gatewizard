#!/usr/bin/env python3
"""
Packmol hydration test suite.

Unit tests for gatewizard.tools.packmol_hydration plus documentation example runners.
"""

from __future__ import annotations

import io
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

from tests.example_runner import (
    parametrize_example_scripts,
    remove_tree,
    run_example_script,
)

sys.path.insert(0, str(Path(__file__).parent.parent))

from gatewizard.tools.packmol_hydration import (
    _resolve_tip3p_template,
    build_hydrate_inp_text,
    check_packmol_available,
    detect_hydrogen_status,
    estimate_cavity_volume,
    exclusion_radius,
    hydrate_cavity,
    prepare_hydration_job,
    run_packmol,
    vdw_radius,
)
from gatewizard.core.structure_manager import Atom

PDB_6RV3 = Path(__file__).parent / "6RV3_AB.pdb"
BOX_MIN = (-13.03, -49.98, 18.67)
BOX_MAX = (6.97, -29.98, 38.67)

MINI_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       1.251   2.389   0.000  1.00  0.00           O
END
"""


class _FakePackmol:
    def __init__(self, output: bytes):
        self.stdout = io.BytesIO(output)
        self.stderr = None
        self.returncode = 0

    def wait(self, timeout=None):
        return self.returncode

    def kill(self):
        self.returncode = -9


class _TimeoutPackmol(_FakePackmol):
    def __init__(self, output: bytes):
        super().__init__(output)
        self.returncode = None

    def wait(self, timeout=None):
        if self.returncode is None:
            raise subprocess.TimeoutExpired(["packmol"], 1 if timeout is None else timeout)
        return self.returncode


@pytest.fixture
def mini_pdb(tmp_path):
    path = tmp_path / "mini.pdb"
    path.write_text(MINI_PDB, encoding="utf-8")
    return str(path)


class TestPackmolHydrationUnit:
    def test_check_packmol_available_shape(self):
        info = check_packmol_available()
        assert "available" in info
        assert "version" in info
        assert "resolved_path" in info
        assert isinstance(info["available"], bool)

    def test_detect_hydrogen_status_none(self, mini_pdb):
        assert detect_hydrogen_status(pdb_file=mini_pdb) == "none"

    def test_detect_hydrogen_status_full(self):
        atoms = [
            Atom(1, "N", "N", (0, 0, 0), "ALA", 1, "A"),
            Atom(2, "HN", "H", (0, 0, 0), "ALA", 1, "A"),
            Atom(3, "CA", "C", (1, 0, 0), "ALA", 1, "A"),
            Atom(4, "HA", "H", (1, 0, 0), "ALA", 1, "A"),
        ]
        assert detect_hydrogen_status(atoms=atoms) == "full"

    def test_vdw_radius_heavy_atom_safe_inflation(self):
        explicit_c = vdw_radius("C", "explicit")
        safe_c = vdw_radius("C", "heavy_atom_safe")
        assert safe_c > explicit_c
        assert vdw_radius("O", "heavy_atom_safe") > vdw_radius("O", "explicit")

    def test_exclusion_radius_includes_solute(self):
        atom = Atom(1, "CA", "C", (0, 0, 0), "ALA", 1, "A")
        r = exclusion_radius(atom, "heavy_atom_safe", 2.5)
        assert r > 2.5

    def test_estimate_cavity_volume_mini(self, mini_pdb):
        result = estimate_cavity_volume(
            mini_pdb,
            box_min=(-5, -5, -5),
            box_max=(5, 5, 5),
        )
        assert result.box_volume_A3 == pytest.approx(1000.0)
        assert result.free_volume_A3 >= 0
        assert result.free_volume_A3 <= result.box_volume_A3
        assert result.hydrogen_status == "none"
        assert result.exclusion_mode == "heavy_atom_safe"
        assert result.suggested_waters >= 0

    @pytest.mark.skipif(not PDB_6RV3.is_file(), reason="6RV3_AB.pdb not found")
    def test_estimate_cavity_volume_6rv3(self):
        result = estimate_cavity_volume(
            str(PDB_6RV3),
            box_min=BOX_MIN,
            box_max=BOX_MAX,
        )
        assert result.free_volume_A3 > 0
        assert result.suggested_waters > 0

    def test_build_hydrate_inp_text(self, mini_pdb):
        text = build_hydrate_inp_text(
            protein_path=mini_pdb,
            tip3p_path="TIP3P.pdb",
            output_pdb="out.pdb",
            box_min=(0, 0, 0),
            box_max=(10, 10, 10),
            n_waters=5,
            solute_radius=2.5,
        )
        assert "tolerance 2.0" in text
        assert "fixed 0. 0. 0. 0. 0. 0." in text
        assert "avoid_overlap no" in text
        assert "radius 2.5" in text
        assert "number 5" in text
        assert "inside box" in text

    def test_build_hydrate_inp_text_no_windows_backslashes(self, tmp_path):
        job = tmp_path / "job"
        job.mkdir()
        text = build_hydrate_inp_text(
            protein_path=str(job / "protein.pdb"),
            tip3p_path=str(job / "TIP3P.pdb"),
            output_pdb=str(job / "out.pdb"),
            box_min=(0, 0, 0),
            box_max=(10, 10, 10),
            n_waters=3,
            job_dir=str(job),
        )
        assert "\\" not in text
        assert "output out.pdb" in text
        assert "structure protein.pdb" in text

    def test_prepare_hydration_job(self, mini_pdb, tmp_path):
        job = prepare_hydration_job(
            pdb_file=mini_pdb,
            job_dir=str(tmp_path / "job"),
            box_min=(0, 0, 0),
            box_max=(10, 10, 10),
            n_waters=3,
        )
        assert Path(job["packmol_inp_path"]).is_file()
        assert Path(job["tip3p_path"]).is_file()
        assert "inp_text" in job
        inp_body = Path(job["packmol_inp_path"]).read_text(encoding="utf-8")
        assert "\\" not in inp_body
        assert "output " in inp_body

    def test_tip3p_template_pdb_columns(self):
        tip3p = (
            Path(__file__).parent.parent / "gatewizard" / "resources" / "water" / "TIP3P.pdb"
        )
        lines = tip3p.read_text(encoding="utf-8").splitlines()
        atom_lines = [ln for ln in lines if ln.startswith("ATOM")]
        assert len(atom_lines) == 3
        for ln in atom_lines:
            assert ln[17:20].strip()  # 3-char residue name
            assert ln[22:26].strip().isdigit()  # residue number in cols 23-26
        o_line = atom_lines[0]
        assert o_line[12:16].strip() == "OH2"
        ox, oy, oz = (float(o_line[30:38]), float(o_line[38:46]), float(o_line[46:54]))
        assert ox == pytest.approx(0.0)
        assert oy == pytest.approx(0.0)
        assert oz == pytest.approx(0.0)

    def test_resolve_tip3p_template_finds_bundled_file(self):
        """Installed wheels must ship resources/water/TIP3P.pdb (MANIFEST.in)."""
        tip3p = _resolve_tip3p_template()
        assert tip3p.is_file()
        assert tip3p.name.upper() == "TIP3P.PDB"
        body = tip3p.read_text(encoding="utf-8")
        assert "OH2" in body

    def test_estimate_cavity_volume_returns_free_grid_points(self, mini_pdb):
        result = estimate_cavity_volume(
            mini_pdb,
            box_min=(-5, -5, -5),
            box_max=(5, 5, 5),
        )
        assert isinstance(result.free_grid_points, list)
        assert len(result.free_grid_points) > 0
        assert len(result.free_grid_points) <= 3000
        x, y, z = result.free_grid_points[0]
        assert -5 <= x <= 5 and -5 <= y <= 5 and -5 <= z <= 5

    def test_run_packmol_mocked(self, tmp_path):
        inp = tmp_path / "packmol.inp"
        inp.write_text("tolerance 2.0\n", encoding="utf-8")
        out_pdb = tmp_path / "out.pdb"
        out_pdb.write_text("END\n", encoding="utf-8")

        def fake_popen(cmd, cwd=None, stdin=None, stdout=None, stderr=None, env=None):
            assert cmd == ["/usr/bin/packmol"]
            assert getattr(stdin, "mode", "") == "rb"
            assert env["GFORTRAN_UNBUFFERED_PRECONNECTED"] == "1"
            return _FakePackmol(b"SUCCESS\n")

        with patch(
            "gatewizard.tools.packmol_hydration.resolve_executable",
            return_value="/usr/bin/packmol",
        ), patch("subprocess.Popen", side_effect=fake_popen):
            ok, log = run_packmol(str(inp), cwd=str(tmp_path))
        assert ok is True
        assert "SUCCESS" in log

    def test_run_packmol_timeout_writes_log(self, tmp_path):
        inp = tmp_path / "packmol.inp"
        inp.write_text("tolerance 2.0\n", encoding="utf-8")
        log_path = tmp_path / "packmol.log"

        def fake_popen(cmd, cwd=None, stdin=None, stdout=None, stderr=None, env=None):
            return _TimeoutPackmol(b"still packing\n")

        with patch(
            "gatewizard.tools.packmol_hydration.resolve_executable",
            return_value="/usr/bin/packmol",
        ), patch("subprocess.Popen", side_effect=fake_popen):
            ok, log = run_packmol(str(inp), cwd=str(tmp_path), timeout=1, log_path=str(log_path))
        assert ok is False
        assert "still packing" in log
        assert "timed out after 1 seconds" in log
        saved = log_path.read_text(encoding="utf-8")
        assert "still packing" in saved
        assert "timed out" in saved

    @pytest.mark.skipif(not PDB_6RV3.is_file(), reason="6RV3_AB.pdb not found")
    def test_hydrate_cavity_mocked(self, tmp_path):
        def fake_popen(cmd, cwd=None, stdin=None, stdout=None, stderr=None, env=None):
            out = Path(cwd) / "6RV3_AB_hydrated.pdb"
            out.write_text("END\n", encoding="utf-8")
            return _FakePackmol(b"SUCCESS\n")

        with patch(
            "gatewizard.tools.packmol_hydration.resolve_executable",
            return_value="/usr/bin/packmol",
        ), patch("subprocess.Popen", side_effect=fake_popen):
            result = hydrate_cavity(
                pdb_file=str(PDB_6RV3),
                working_dir=str(tmp_path),
                output_folder_name="hydration_test",
                box_min=BOX_MIN,
                box_max=BOX_MAX,
                n_waters=5,
            )
        assert result.success is True
        assert Path(result.output_pdb).is_file()

    def test_invalid_box_raises(self, mini_pdb):
        with pytest.raises(ValueError):
            estimate_cavity_volume(mini_pdb, (5, 5, 5), (1, 1, 1))


class TestHydrationExamples:
    """Run each hydration_example_*.py script once."""

    @pytest.fixture(autouse=True)
    def cleanup_job_dirs(self):
        yield
        examples_dir = Path(__file__).parent / "hydration_examples"
        for target in examples_dir.glob("hydration_*"):
            if target.is_dir():
                remove_tree(target)
        for target in Path(".").glob("hydration_*"):
            if target.is_dir():
                remove_tree(target)

    @parametrize_example_scripts(
        Path(__file__).parent / "hydration_examples",
        "hydration_example_*.py",
    )
    def test_example_script(self, script):
        run_example_script(script)
