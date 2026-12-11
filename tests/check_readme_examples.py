"""Check PyPI long-description metadata and execute every Python README example."""
from email.parser import BytesParser
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile


def main():
    readme = Path(sys.argv[1]).read_text(encoding="utf-8")
    wheel = Path(sys.argv[2]).resolve()
    with zipfile.ZipFile(wheel) as archive:
        name, = [p for p in archive.namelist() if p.endswith(".dist-info/METADATA")]
        metadata = BytesParser().parsebytes(archive.read(name))
    assert metadata["Description-Content-Type"].startswith("text/markdown")
    payload = metadata.get_payload(decode=True).decode("utf-8")
    assert payload.strip() == readme.strip(), "Wheel long description differs from README"
    examples = re.findall(r"^```python\n(.*?)^```\s*$", readme, flags=re.M | re.S)
    assert examples, "No README Python examples"
    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"
    env.pop("PYTHONPATH", None)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for i, example in enumerate(examples):
            path = root / ("example_%d.py" % i)
            path.write_text(example, encoding="utf-8")
            subprocess.check_call([sys.executable, str(path)], cwd=tmp, env=env)
        for name, magic in [
            ("manhattan.png", b"\x89PNG"),
            ("qqplot.png", b"\x89PNG"),
            ("manhattan-from-file.png", b"\x89PNG"),
            ("combined.svg", b"<?xml"),
            ("extreme-qq.png", b"\x89PNG"),
            ("log-manhattan.png", b"\x89PNG"),
            ("censored-qq.png", b"\x89PNG"),
            ("legacy.png", b"\x89PNG"),
            ("legacy-manhattan.png", b"\x89PNG"),
            ("legacy-qqplot.png", b"\x89PNG"),
            ("legacy-file.png", b"\x89PNG"),
            ("legacy-qq.png", b"\x89PNG"),
            ("subplot-gallery.png", b"\x89PNG"),
        ]:
            assert (root / name).read_bytes().startswith(magic), name
    print("README metadata and %d runnable examples PASS" % len(examples))


if __name__ == "__main__":
    main()
