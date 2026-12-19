"""Stage pinned Move-r sources for the portable HLA replay. No remote execution."""
import hashlib
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import time
import urllib.request

PINS = Path(__file__).resolve().parents[1] / "data/move_replay_pins.json"


def fetch(dest):
    """Use a fresh source tree because upstream CMake applies patches in place."""
    dest.mkdir(parents=True, exist_ok=False)
    hashes = {}
    for project, revision, subdir in json.loads(PINS.read_text()):
        url = f"https://codeload.github.com/{project}/tar.gz/{revision}"
        print("Fetching", project, revision, flush=True)
        with tempfile.TemporaryDirectory(dir=dest.parent) as td:
            path = Path(td) / "src.tgz"
            for attempt in range(4):
                try:
                    urllib.request.urlretrieve(url, path)
                    break
                except OSError:
                    if attempt == 3:
                        raise
                    time.sleep(2 ** attempt)
            hashes[project] = hashlib.sha256(path.read_bytes()).hexdigest()
            with tarfile.open(path, "r:gz") as tar:
                tar.extractall(td, filter="data")
            tree, = Path(td).glob("*-" + revision)
            target = dest / subdir
            target.mkdir(parents=True, exist_ok=True)
            for item in tree.iterdir():
                item.rename(target / item.name)
    return hashes


if __name__ == "__main__":
    print(json.dumps(fetch(Path(sys.argv[1])), indent=2))
