"""Publish the exact audited packages to tensaxis; never replace existing builds."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from urllib.error import HTTPError
from urllib.request import urlopen

OWNER = "tensaxis"

def public_sha(filename):
    url = "https://conda.anaconda.org/" + OWNER + "/noarch/" + filename
    try:
        with urlopen(url, timeout=30) as response:
            return hashlib.sha256(response.read()).hexdigest()
    except HTTPError as exc:
        if exc.code == 404:
            return None
        raise

def main():
    token = os.environ.get("ANACONDA_ORG_TOKEN")
    if not token:
        raise SystemExit("Missing repository secret ANACONDA_ORG_TOKEN")
    root = Path(sys.argv[1]).resolve()
    packages = []
    for version in ("1.1.3", "2.0.3"):
        base = root / ("conda-" + version)
        data = json.loads((base / "audit/expected.json").read_text())
        assert data["version"] == version
        package = base / "channel/noarch" / data["package"]
        assert package.name in {"qqman-" + version + "-py_0.conda",
                                "qqman-" + version + "-py_0.tar.bz2"}
        digest = hashlib.sha256(package.read_bytes()).hexdigest()
        assert digest == data["package_sha256"]
        old = public_sha(package.name)
        if old is not None and old != digest:
            raise SystemExit("Different existing public build; refusing to overwrite " + package.name)
        packages.append((package, digest, old))
    for package, digest, old in packages:
        if old == digest:
            print("Identical public build already present:", package.name)
        else:
            # Pass the secret only to the authenticated upload command, not to any build/test step.
            # Suppress subprocess output on failure to avoid accidental credential disclosure.
            result = subprocess.run(["anaconda", "-t", token, "org", "upload", "-u", OWNER,
                                     "-l", "main", str(package)],
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if result.returncode:
                raise SystemExit("Anaconda upload failed for " + package.name +
                                 " (exit " + str(result.returncode) + "); check token permissions and registry state.")
        for _ in range(12):
            if public_sha(package.name) == digest:
                print("Public Conda distribution SHA-256 verified:", package.name, digest)
                break
            time.sleep(5)
        else:
            raise SystemExit("Public file not yet verified: " + package.name)

if __name__ == "__main__":
    main()
