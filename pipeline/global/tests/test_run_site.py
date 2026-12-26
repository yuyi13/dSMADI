#!/usr/bin/env python3
"""
Script: test_run_site.py
Objective: Check the steps that run_site.py and its PBS template start, without running a step.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-27
Last updated: 2026-12-25
Inputs: run_site.py, pbs/run_site.pbs, the step scripts, and a stand-in for Rscript.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_run_site.py
Dependencies: pytest, bash
"""

import os
from pathlib import Path
import re
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import run_site  # noqa: E402


TEMPLATE = ROOT / "pbs" / "run_site.pbs"
# Variables of a job that could be set in the shell that runs the tests.
JOB_VARIABLES = {
    "DSMADI_PYTHON",
    "DSMADI_REPO",
    "DSMADI_SETUP",
    "NDVI_SOURCE",
    "OVERWRITE",
    "PBS_NCPUS",
    "PBS_O_WORKDIR",
    "SCALE",
    "SITE_ID",
    "STAGE",
}


def all_commands(scale: str, ndvi_source: str = "modis") -> list[list[str]]:
    """Return the commands of all stages in their order."""
    stages = run_site.site_commands("US-Mo3", scale, ndvi_source)
    assert tuple(stages) == run_site.STAGES
    return [command for commands in stages.values() for command in commands]


@pytest.mark.parametrize("scale", run_site.SCALES)
def test_each_stage_runs_the_steps_with_its_number(scale):
    stages = run_site.site_commands("US-Mo3", scale)
    for number, commands in enumerate(stages.values(), start=1):
        for step, *_ in commands:
            assert step.startswith(f"step{number}."), step
            assert (ROOT / step).is_file(), step


def test_the_largest_scale_runs_every_step_but_the_site_table():
    steps = {path.name for path in ROOT.glob("step*")}
    used = {command[0] for command in all_commands("tower")}
    assert steps - used == {"step1.1_prepare_site_table.py"}


@pytest.mark.parametrize("scale", run_site.SCALES)
@pytest.mark.parametrize("ndvi_source", ["modis", "viirs"])
def test_the_steps_know_every_option(scale, ndvi_source):
    help_texts = {}
    for step, *options in all_commands(scale, ndvi_source):
        if step not in help_texts:
            source = (ROOT / step).read_text(encoding="utf-8")
            source += (ROOT / "functions" / "global_helpers.R").read_text(encoding="utf-8")
            help_texts[step] = source
        for option in options:
            if option.startswith("--"):
                assert option in help_texts[step], f"{step} {option}"


def test_the_5_km_index_needs_no_landsat_tower_or_fusion_grid():
    commands = [" ".join(command) for command in all_commands("moderate")]
    text = "\n".join(commands)
    assert len(commands) == 9
    assert "landsat" not in text and "fluxnet" not in text and "0.001" not in text
    assert text.count("--without-fusion-grid") == 3


def test_the_ndvi_source_reaches_every_step_that_depends_on_it():
    text = "\n".join(" ".join(command) for command in all_commands("tower", "viirs"))
    assert "modis_ndvi" not in text and "--ndvi-source modis" not in text
    assert text.count("viirs_ndvi") == 4


def run_main(monkeypatch, *options: str) -> int:
    monkeypatch.setattr(sys, "argv", ["run_site.py", "--site-id", "US-Mo3", *options])
    return run_site.main()


@pytest.fixture
def paths_file(tmp_path, name_paths_file):
    """Write a paths file whose folders exist nowhere else."""
    folders = {
        "scratch_root": str(tmp_path / "work"),
        "result_root": str(tmp_path / "results"),
        "figure_root": str(tmp_path / "figures"),
        "fluxnet_root": str(tmp_path / "archives"),
    }
    return lambda **entries: name_paths_file(**(folders | entries))


def test_missing_requirements_are_named_before_the_first_step(monkeypatch, capsys, paths_file):
    paths_file()
    monkeypatch.setattr(run_site.subprocess, "run", lambda *_: pytest.fail("a step was started"))
    assert run_main(monkeypatch, "--scale", "tower") == 2
    messages = capsys.readouterr().err
    assert messages.count("ERROR: ") == 3
    for text in ("earth_engine.project", "paths.ubestarfm_repo", "No FLUXNET archive of US-Mo3"):
        assert text in messages
    # The 5 km index needs none of them once the downloads exist.
    monkeypatch.setattr(run_site.shutil, "which", lambda name: name)
    monkeypatch.setattr(
        run_site.subprocess, "run", lambda command: subprocess.CompletedProcess(command, 0)
    )
    assert run_main(monkeypatch, "--stage", "prepare", "fill", "index", "audit") == 0


def test_the_emissivity_of_a_new_tower_reaches_its_step():
    commands = run_site.site_commands("US-Mo3", "tower", emissivity=0.97)["prepare"]
    assert ["step2.3_prepare_tower_data.py", "--site-id", "US-Mo3", "--emissivity", "0.97"] in commands


def test_the_run_stops_at_the_first_step_that_fails(monkeypatch, capsys, paths_file):
    paths_file()
    monkeypatch.setattr(run_site.shutil, "which", lambda name: name)
    started = []

    def fake_run(command):
        started.append(Path(command[1]).name)
        return subprocess.CompletedProcess(command, 3 if len(started) == 2 else 0)

    monkeypatch.setattr(run_site.subprocess, "run", fake_run)
    assert run_main(monkeypatch, "--stage", "fill", "index") == 3
    assert len(started) == 2
    output = capsys.readouterr()
    assert "[2/4] fill: step3.1_fill_temporal_gaps.py" in output.out
    assert "ended with status 3" in output.err


def test_a_dry_run_starts_nothing(monkeypatch, capsys):
    monkeypatch.setattr(run_site.subprocess, "run", lambda *_: pytest.fail("a step was started"))
    assert run_main(monkeypatch, "--scale", "highres", "--dry-run") == 0
    assert capsys.readouterr().out.count("\n") == len(all_commands("highres"))


@pytest.fixture
def stand_in(tmp_path):
    """Write an interpreter that prints its arguments."""
    path = tmp_path / "interpreter.sh"
    path.write_text("#!/usr/bin/env bash\nprintf 'RUN'; printf ' [%s]' \"$@\"; echo\n")
    path.chmod(0o755)
    return str(path)


def run_template(**variables: str) -> subprocess.CompletedProcess:
    """Run the PBS template with only the given job variables."""
    environment = {
        key: value for key, value in os.environ.items() if key not in JOB_VARIABLES
    }
    return subprocess.run(
        ["bash", str(TEMPLATE)],
        capture_output=True,
        text=True,
        env=environment | variables,
    )


def test_the_job_starts_the_stages_that_it_is_given(stand_in, tmp_path):
    result = run_template(
        DSMADI_PYTHON=stand_in,
        PBS_O_WORKDIR="/home/user/dSMADI",
        SITE_ID="US-Mo3",
        STAGE="index audit",
    )
    assert result.stdout == (
        "RUN [/home/user/dSMADI/pipeline/global/run_site.py] [--site-id] [US-Mo3] "
        "[--scale] [moderate] [--ndvi-source] [modis] [--stage] [index] [audit]\n"
    ), result.stderr

    setup = tmp_path / "setup.sh"
    setup.write_text(f"DSMADI_PYTHON={stand_in}\n")
    result = run_template(
        DSMADI_SETUP=str(setup),
        DSMADI_REPO="/repo",
        PBS_O_WORKDIR="/home/user",
        SITE_ID="CH-Oe2",
        STAGE="fuse",
        SCALE="tower",
        NDVI_SOURCE="viirs",
        OVERWRITE="true",
    )
    assert result.stdout == (
        "RUN [/repo/pipeline/global/run_site.py] [--site-id] [CH-Oe2] [--scale] [tower] "
        "[--ndvi-source] [viirs] [--stage] [fuse] [--overwrite]\n"
    ), result.stderr


def test_the_job_names_a_missing_variable():
    result = run_template(STAGE="fill")
    assert result.returncode != 0 and "Set SITE_ID" in result.stderr
    result = run_template(SITE_ID="US-Mo3")
    assert result.returncode != 0 and "Set STAGE" in result.stderr


def test_the_job_leaves_project_storage_and_logs_to_the_user():
    directives = re.findall(r"^#PBS (.*)$", TEMPLATE.read_text(encoding="utf-8"), re.M)
    assert any(line.startswith("-l walltime=") for line in directives)
    for line in directives:
        assert not line.startswith(("-P", "-o", "-e")) and "storage" not in line
