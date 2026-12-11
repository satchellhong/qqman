"""Validate the five version-pinned public PNG links embedded in README.md."""
from pathlib import Path
import hashlib
import re
import struct
import time
import urllib.request
import urllib.error


ROOT = Path(__file__).resolve().parents[1]
NAMES = {"manhattan-bp.png", "qqplot.png", "bp-vs-rank.png",
         "extreme-and-censored.png", "subplot-gallery.png"}


def main():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    pattern = (r"!\[[^\]]+\]\((https://raw\.githubusercontent\.com/"
               r"satchellhong/qqman/([0-9a-f]{40})/static/images/v2/([\w.-]+\.png))\)")
    matches = re.findall(pattern, readme)
    assert len(matches) == 5 and {name for _, _, name in matches} == NAMES
    assert len({ref for _, ref, _ in matches}) == 1
    for url, ref, name in matches:
        data = (ROOT / "static/images/v2" / name).read_bytes()
        assert data.startswith(b"\x89PNG\r\n\x1a\n")
        width, height = struct.unpack(">II", data[16:24])
        assert width >= 500 and height >= 300, (name, width, height)
        for attempt in range(4):
            try:
                request = urllib.request.Request(url, headers={"User-Agent": "qqman-documentation-validation"})
                with urllib.request.urlopen(request, timeout=30) as response:
                    assert response.headers.get_content_type() == "image/png"
                    remote = response.read()
                assert remote == data, "Public gallery bytes differ: " + name
                break
            except (urllib.error.URLError, TimeoutError):
                if attempt == 3:
                    raise
                time.sleep(3)
        print("Public README image PASS:", name, width, height, hashlib.sha256(data).hexdigest())
    print("All five public PNG links and bytes verified")


if __name__ == "__main__":
    main()
