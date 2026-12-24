"""Refresh the README using the lockfiles at three published release tags."""
import re
import subprocess
import sys
import tomllib
from pathlib import Path


def engine(tag, lockfile):
    if not re.fullmatch(r"(?:r-|studio-)?v\d+\.\d+\.\d+", tag):
        raise ValueError(f"Unexpected release tag {tag!r}")
    data = subprocess.check_output(["git", "show", f"refs/tags/{tag}:{lockfile}"])
    packages = tomllib.loads(data.decode())["package"]
    version, = [p["version"] for p in packages if p["name"] == "connectivity-core"]
    print(f"{tag} uses connectivity-core {version}")
    return version


def update(text, python, r, studio):
    for directory, tag, lockfile in [
        ("python/", python, "Cargo.lock"),
        ("r/connectivity/", r, "r/connectivity/src/rust/Cargo.lock"),
        ("studio/", studio, "studio/Cargo.lock"),
    ]:
        version = engine(tag, lockfile)
        link = re.escape(f"[`{directory}`]({directory})")
        pattern = rf"^(\| [^|]+ \| )`[^|`]+`( \| {link} \| )"
        text, count = re.subn(pattern, rf"\g<1>`{version}`\g<2>", text, flags=re.M)
        if count != 1:
            raise ValueError(f"Expected one Packages row for {directory}")
    return text


if __name__ == "__main__":
    readme = Path("README.md")
    original = readme.read_text()
    updated = update(original, *sys.argv[1:])
    if updated != original:
        readme.write_text(updated)
