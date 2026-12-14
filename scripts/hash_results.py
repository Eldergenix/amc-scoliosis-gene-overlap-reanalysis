"""Write SHA-256 of every file under results/ (except gate records) and data/processed/ to a JSON file.
Usage: python scripts/hash_results.py out.json ; python scripts/hash_results.py --compare a.json b.json"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def snapshot():
    out = {}
    for base in ("results", "data/processed"):
        for p in sorted((ROOT / base).rglob("*")):
            if p.is_file() and "gates" not in p.parts and not p.name.startswith("."):
                out[str(p.relative_to(ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        a, b = (json.loads(Path(x).read_text()) for x in sys.argv[2:4])
        same = sorted(k for k in a if b.get(k) == a[k])
        diff = sorted(k for k in a if k in b and b[k] != a[k])
        print(json.dumps({"identical": len(same), "changed": diff, "missing_after": sorted(set(a) - set(b)),
                          "new_after": sorted(set(b) - set(a))}, indent=1))
    else:
        Path(sys.argv[1]).write_text(json.dumps(snapshot(), indent=1))
