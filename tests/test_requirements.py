"""mini_app.py's PEP 723 header (for uv) and requirements-local.txt (for a
plain venv or conda) must install the same packages at the same versions.

    python -m pytest tests/test_requirements.py
"""
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).parent.parent


def header():
    text = (ROOT / "mini_app.py").read_text(encoding="utf-8")
    block = re.search(r"^# /// script\n((?:#.*\n)*?)# ///$", text, re.M).group(1)
    return tomllib.loads("".join(line[2:] if line.startswith("# ") else line[1:]
                                 for line in block.splitlines(keepends=True)))


def requirements(name):
    out = []
    for line in (ROOT / name).read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line.startswith("-r "):
            out += requirements(line[3:].strip())
        elif line:
            out.append(line)
    return out


def normalise(reqs):
    return {re.split(r"[=<>!~ ]", r, maxsplit=1)[0].lower().replace("_", "-"): r.replace(" ", "") for r in reqs}


def test_header_and_requirements_local_agree():
    assert normalise(header()["dependencies"]) == normalise(requirements("requirements-local.txt"))


def test_requirements_txt_is_part_of_both():
    server = normalise(requirements("requirements.txt"))
    assert server.items() <= normalise(header()["dependencies"]).items()


def test_requires_python():
    assert header()["requires-python"] == ">=3.13"  # anndata 0.14.0 needs 3.13
