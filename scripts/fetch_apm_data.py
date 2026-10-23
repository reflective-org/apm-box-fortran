"""Fetch the pinned APM tables, or verify existing files with --verify-only."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "inputs/apm-tables.json").read_text())
    for entry in manifest["files"]:
        path = ROOT / "inputs" / entry["path"]
        valid = False
        if path.is_file():
            with path.open("rb") as stream:
                valid = hashlib.file_digest(stream, "md5").hexdigest() == entry["md5"]
        if not valid:
            if args.verify_only:
                raise SystemExit(f"Missing or incorrect table: {path}")
            path.parent.mkdir(parents=True, exist_ok=True)
            temporary = path.with_suffix(".download")
            print(f"Downloading {entry['path']}", flush=True)
            with urllib.request.urlopen(manifest["source"] + entry["path"], timeout=120) as response:
                with temporary.open("wb") as stream:
                    shutil.copyfileobj(response, stream)
            with temporary.open("rb") as stream:
                digest = hashlib.file_digest(stream, "md5").hexdigest()
            if digest != entry["md5"] or temporary.stat().st_size != entry["bytes"]:
                raise SystemExit(f"Checksum/size mismatch: {temporary}")
            temporary.replace(path)
    print(f"Verified {len(manifest['files'])} pinned APM tables.")


if __name__ == "__main__":
    main()
