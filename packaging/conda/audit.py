"""Verify the official Conda build against immutable qqman source and tests."""
import hashlib
import importlib.metadata as metadata
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def source_hashes(root):
    return {p.relative_to(root).as_posix(): sha(p)
            for p in sorted(root.rglob("*.py"))}

def main():
    action = sys.argv[1]
    if action == "package":
        from conda_package_handling.api import extract
        baseline, channel, audit = map(Path, sys.argv[2:5])
        version = sys.argv[5]
        specs = json.loads(Path(__file__).with_name("releases.json").read_text())
        expected = specs[version]
        assert subprocess.check_output(["git", "-C", str(baseline), "rev-parse", "HEAD"], text=True).strip() == expected["commit"]
        files = list((channel / "noarch").glob("qqman-" + version + "-py_0.*"))
        assert len(files) == 1, files
        package = files[0]
        hashes = source_hashes(baseline / "qqman")
        assert len(hashes) == (3 if version.startswith("1.") else 5)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            extract(str(package.resolve()), dest_dir=tmp)
            index = json.loads((root / "info/index.json").read_text())
            assert index["name"] == "qqman" and index["version"] == version
            assert index["build"] == "py_0" and index["build_number"] == 0
            assert index["subdir"] == "noarch" and index.get("noarch") == "python", index
            assert index["license"] == "MIT"
            actual = source_hashes(root / "site-packages/qqman")
            assert actual == hashes, (actual, hashes)
            assert (root / "info/licenses/LICENSE").read_bytes() == (baseline / "LICENSE").read_bytes()
            required = {"python": ">=3.8", "numpy": ">=1.23.5,<3.0.0",
                        "pandas": ">=1.5.3,<4.0.0", "matplotlib": ">=3.7.0,<4.0.0"}
            deps = {d.split()[0]: "".join(d.split()[1:]) for d in index["depends"]}
            for name, constraint in required.items():
                assert deps.get(name) == constraint, (name, deps)
        audit.mkdir(parents=True, exist_ok=True)
        shutil.copytree(baseline / "tests", audit / "tests")
        shutil.copy2(Path(__file__), audit / "audit.py")
        data = dict(expected, version=version, package=package.name,
                    package_sha256=sha(package), source_hashes=hashes)
        (audit / "expected.json").write_text(json.dumps(data, indent=2) + "\n")
        print("Exact baseline Python source, MIT license, noarch metadata and dependencies PASS")
        print(package.name, data["package_sha256"])
    elif action == "installed":
        data = json.loads(Path(__file__).with_name("expected.json").read_text())
        dist = metadata.distribution("qqman")
        assert dist.version == data["version"], dist.version
        root = Path(dist.locate_file("qqman")).resolve()
        assert Path(sys.prefix).resolve() in root.parents, root
        assert source_hashes(root) == data["source_hashes"]
        print("Installed Conda Python implementation matches the published baseline:", data["version"])
    else:
        raise ValueError(action)

if __name__ == "__main__":
    main()
