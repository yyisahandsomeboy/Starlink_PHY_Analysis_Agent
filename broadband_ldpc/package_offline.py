"""Build a reproducible offline catalog ZIP from the release source tree."""
import argparse
import hashlib
import os
from pathlib import Path
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parent
PACKAGE_DIRS = {"families", "tests", "data", "docs", "vendor"}
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache", ".venv"}


def package_files(root, wheel_dir):
    files = {}
    for path in root.iterdir():
        if path.name in PACKAGE_DIRS:
            for directory, dirs, names in os.walk(path):
                dirs[:] = [d for d in dirs if d not in SKIP_DIRS and not d.startswith(".")]
                for name in names:
                    item = Path(directory) / name
                    if not name.startswith(".") and item.suffix not in {".pyc", ".pyo", ".tmp"}:
                        files[item.relative_to(root).as_posix()] = item
        elif (path.is_file() and not path.name.startswith(".") and
              (path.suffix in {".py", ".md"} or path.name in {"requirements.txt", "pyproject.toml"}
               or path.name.startswith(("LICENSE", "NOTICE")))):
            files[path.name] = path
    if wheel_dir is not None:
        wheels = sorted(wheel_dir.glob("*.whl"))
        if not {"numpy", "scipy"}.issubset(p.name.split("-", 1)[0].lower() for p in wheels):
            raise ValueError("wheel directory needs NumPy and SciPy wheels for the target Python")
        files.update({f"wheels/{p.name}": p for p in wheels})
    return files


def entry(name):
    # Normalize metadata; wheel contents are already compressed.
    info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
    info.create_system = 3
    info.external_attr = 0o100644 << 16
    info.compress_type = zipfile.ZIP_STORED if name.endswith(".whl") else zipfile.ZIP_DEFLATED
    return info


def build(output, wheel_dir=None):
    output = Path(output).resolve()
    if output.suffix.lower() != ".zip":
        raise ValueError("output path must have a .zip suffix")
    files = package_files(ROOT, Path(wheel_dir) if wheel_dir is not None else None)
    if any(p.resolve() == output for p in files.values()):
        raise ValueError("choose a ZIP destination outside the input directories")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix=".tmp", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        hashes = []
        with zipfile.ZipFile(temporary, "w") as archive:
            for name, path in sorted(files.items()):
                if path.is_symlink():
                    raise ValueError(f"unexpected symlink: {path}")
                digest = hashlib.sha256()
                with path.open("rb") as source, archive.open(entry(name), "w") as dest:
                    for chunk in iter(lambda: source.read(1024 * 1024), b""):
                        digest.update(chunk)
                        dest.write(chunk)
                hashes.append(f"{digest.hexdigest()}  {name}\n")
            archive.writestr(entry("SHA256SUMS"), "".join(hashes).encode("utf-8"))
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--wheel-dir", type=Path, help="directory of wheels for the intended offline host")
    args = parser.parse_args()
    try:
        print(build(args.output, args.wheel_dir))
    except (ValueError, OSError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
