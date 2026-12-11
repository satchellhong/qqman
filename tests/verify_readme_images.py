"""Check the two existing 1.x README plot images against pinned Git bytes."""
import re
import struct
import hashlib
from pathlib import Path
from urllib.request import urlopen

root = Path(__file__).resolve().parents[1]
text = (root / "README.md").read_text(encoding="utf-8")
urls = re.findall(r"!\[[^\]]*\]\((https://raw\.githubusercontent\.com/satchellhong/qqman/[0-9a-f]{40}/static/images/[^)]+\.png)\)", text)
assert len(urls) == 2
for url in urls:
    path = root / "static/images" / url.rsplit("/", 1)[-1]
    with urlopen(url, timeout=30) as response:
        assert response.headers.get_content_type() == "image/png"
        data = response.read()
    assert data == path.read_bytes(), path
    assert data.startswith(b"\x89PNG\r\n\x1a\n")
    width, height = struct.unpack(">II", data[16:24])
    assert width > 0 and height > 0
    print("Public README image PASS:", path.name, width, height, hashlib.sha256(data).hexdigest())
print("Both public 1.x PNG links and bytes verified")
