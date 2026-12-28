"""Build the desktop bundle from the repository files."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "dist"


def find_executable(name):
    found = shutil.which(name)
    if found:
        return Path(found)
    candidate = Path(sys.executable).with_name(name + (".exe" if os.name == "nt" else ""))
    if candidate.is_file():
        return candidate
    raise FileNotFoundError(f"Install {name} and make it available on PATH")


def main():
    OUTPUT.mkdir(exist_ok=True)
    subprocess.run([sys.executable, "-m", "pip", "install", "pyinstaller==6.17.0", "uv==0.9.26"], check=True)
    uv = find_executable("uv")
    required = ["app.py", "engine.py", "config.py", "biology.py", "utils.py", "models.py",
                "analysis.py", "references.py", "operations.py", "catalog.json",
                "reference.json", "index.html", "style.css", "atlas.js", "atlas.svg"]
    missing = [name for name in required if not (ROOT / name).is_file()]
    if missing:
        raise FileNotFoundError("Missing repository files: " + ", ".join(missing))
    with tempfile.TemporaryDirectory(prefix="protein-atlas-") as temp:
        temp_root = Path(temp)
        source = temp_root / "source"
        source.mkdir()
        for path in ROOT.iterdir():
            if path.is_file() and path.suffix in {".py", ".json", ".html", ".css", ".js", ".svg"}:
                shutil.copy2(path, source / path.name)
        uv_name = "uv.exe" if os.name == "nt" else "uv"
        shutil.copy2(uv, source / uv_name)
        args = [sys.executable, "-m", "PyInstaller", "--onefile", "--windowed", "--noconfirm",
                "--noupx", "--name", "ProtPrism", "--distpath", str(OUTPUT),
                "--workpath", str(temp_root / "work"), "--specpath", str(temp_root / "spec"),
                "--add-binary", f"{source / uv_name}{os.pathsep}."]
        for path in source.iterdir():
            if path.is_file() and path.name not in {"app.py", uv_name}:
                args += ["--add-data", f"{path}{os.pathsep}."]
        subprocess.run(args + [str(source / "app.py")], cwd=source, check=True)
    output = OUTPUT / ("ProtPrism.exe" if os.name == "nt" else "ProtPrism")
    print("Built", output)


if __name__ == "__main__":
    main()
