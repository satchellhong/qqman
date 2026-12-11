"""Audit exact wheel and sdist contents and scientific-source identity."""
import base64
import csv
from email.parser import BytesParser
import hashlib
import io
from pathlib import Path
import sys
import tarfile
import tomllib
import zipfile

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name


ROOT = Path(__file__).resolve().parents[1]


def check_metadata(raw, project, readme):
    m = BytesParser().parsebytes(raw)
    assert m["Name"] == project["name"], m["Name"]
    assert m["Version"] == project["version"]
    assert m["Requires-Python"] == project["requires-python"]
    assert m["Description-Content-Type"].startswith("text/markdown")
    assert m.get_payload(decode=True).decode("utf-8").strip() == readme.strip()
    expected = {Requirement(r) for r in project["dependencies"]}
    actual = {Requirement(r) for r in m.get_all("Requires-Dist", [])}
    assert {r for r in actual if r.marker is None} == expected, actual
    assert {r.name for r in expected} == {"numpy", "pandas", "matplotlib"}
    assert "Development Status :: 5 - Production/Stable" in m.get_all("Classifier", [])
    assert "TENSAXIS" in m["Summary"]
    assert "Homepage, https://tensaxis.com/" in m.get_all("Project-URL", [])
    assert "TENSAXIS, https://tensaxis.com/" in m.get_all("Project-URL", [])
    assert "Zenodo (all versions), https://doi.org/10.5281/zenodo.25078518" in m.get_all("Project-URL", [])
    assert "https://doi.org/10.5281/zenodo.25078518" in readme
    return m


def main():
    dist = Path(sys.argv[1]).resolve()
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    version = project["version"]
    assert version == "2.0.3"
    wheel = dist / ("qqman-" + version + "-py3-none-any.whl")
    sdist = dist / ("qqman-" + version + ".tar.gz")
    assert set(dist.iterdir()) == {wheel, sdist}, "Unexpected distribution files"

    sources = {p.relative_to(ROOT).as_posix(): p.read_bytes()
               for p in (ROOT / "qqman").rglob("*.py")}
    assert {"qqman/qqman.py", "qqman/legacy.py", "qqman/_science.py",
            "qqman/biostats.py", "qqman/__init__.py"} <= set(sources)

    with zipfile.ZipFile(wheel) as w:
        names = w.namelist()
        assert len(set(names)) == len(names), "Duplicate wheel members"
        assert {p for p in names if p.startswith("qqman/") and p.endswith(".py")} == set(sources)
        for name, data in sources.items():
            assert w.read(name) == data, name
        prefix = "qqman-" + version + ".dist-info/"
        wm = check_metadata(w.read(prefix + "METADATA"), project, readme)
        record = prefix + "RECORD"
        entries = list(csv.reader(io.StringIO(w.read(record).decode("utf-8"))))
        assert {r[0] for r in entries} == {n for n in names if not n.endswith("/")}
        for name, digest, size in entries:
            if name == record:
                assert not digest and not size
                continue
            data = w.read(name)
            expected = "sha256=" + base64.urlsafe_b64encode(
                hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")
            assert digest == expected and int(size) == len(data), name
        license_files = [n for n in names if n.startswith(prefix) and n.endswith("/LICENSE")]
        assert license_files and any(w.read(n) == (ROOT / "LICENSE").read_bytes()
                                     for n in license_files)
    with tarfile.open(sdist, "r:gz") as s:
        root = "qqman-" + version + "/"
        files = {m.name: m for m in s.getmembers() if m.isfile()}
        assert all(n.startswith(root) for n in files)
        for name, data in sources.items():
            assert s.extractfile(files[root + name]).read() == data, name
        gallery = sorted((ROOT / "static/images/v2").glob("*.png"))
        assert len(gallery) == 5
        for png in gallery:
            name = png.relative_to(ROOT).as_posix()
            assert s.extractfile(files[root + name]).read() == png.read_bytes(), name
        for name in ("README.md", "pyproject.toml", "LICENSE", "docs/generate_gallery.py", "docs/MIGRATION_2.md", "CITATION.cff", "docs/BRANDING_RELEASE.md"):
            assert s.extractfile(files[root + name]).read() == (ROOT / name).read_bytes(), name
        sm = check_metadata(s.extractfile(files[root + "PKG-INFO"]).read(), project, readme)
        for key in ("Name", "Version", "Requires-Python", "Requires-Dist",
                    "Description-Content-Type", "Classifier"):
            assert sorted(wm.get_all(key, [])) == sorted(sm.get_all(key, [])), key
    print("Exact wheel/sdist source, version, Python/dependency metadata, README, license and RECORD integrity PASS")
    for p in (wheel, sdist):
        print(hashlib.sha256(p.read_bytes()).hexdigest(), p.name, p.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
