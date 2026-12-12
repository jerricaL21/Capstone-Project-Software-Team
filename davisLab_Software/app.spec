# -*- mode: python ; coding: utf-8 -*-
#
# PyInstaller spec for a Streamlit + PyMOL + OpenMM app (Windows, conda env).
#
# Build from the project folder, with the env activated:
#     conda activate pymol-env
#     pyinstaller app.spec --noconfirm
#
# Output: dist\MyApp\MyApp.exe   (one-folder build)

import os
from PyInstaller.utils.hooks import collect_all
import openmm.version

APP_NAME = "MyApp"

# ---------------------------------------------------------------------------
# 1. Your own files. gui.py is shipped as a DATA file because Streamlit runs it
#    from source. Add any other folders the app reads at runtime.
# ---------------------------------------------------------------------------
datas = [
    ("gui.py", "."),
    # ("pages", "pages"),          # Streamlit multipage folder
    # ("assets", "assets"),        # images, example PDBs, etc.
    # (".streamlit", ".streamlit") # config.toml / theme
]
binaries = []
hiddenimports = [
    # Because gui.py is data, PyInstaller does NOT scan its imports,
    # so the local modules it imports are listed here.
    "logic",
    "logic2",
    "logic3",
    "logic4",
    "logic5",
    "install_pymol",
    "logic6",          # imported by logic5 (PyMOL session helper)
]

# ---------------------------------------------------------------------------
# 2. Third-party packages: grab code, data files, DLLs and metadata.
#    Add anything else that gui.py imports (e.g. "scipy", "pandas", "matplotlib"
#    if PyInstaller misses them).
# ---------------------------------------------------------------------------
packages = [
    "streamlit",
    "altair",
    "pydeck",
    "pymol",
    "pymol2",
    "chempy",
    "openmm",
    "pdbfixer",
    "Bio",
    "parmed",
    "osprey",   # OSPREY's Python side (includes its Java .jar files)
    "jpype",    # the Python-to-Java bridge OSPREY uses
    "_jpype",
]
# PRPPI is a command-line tool from a Python package. Find which package
# provides the "prppi" command, and pack that package plus its metadata
# (run_app.py needs the metadata to start the tool inside the app).
from importlib.metadata import entry_points
from PyInstaller.utils.hooks import copy_metadata
_prppi = [ep for ep in entry_points(group="console_scripts") if ep.name == "prppi"]
if _prppi:
    ep = _prppi[0]
    print(f"[spec] prppi found: module '{ep.module}' from package '{ep.dist.name}'")
    packages.append(ep.module.split(".")[0])
    hiddenimports.append(ep.module)
    datas += copy_metadata(ep.dist.name)
else:
    print("[spec] WARNING: no 'prppi' command found in this Python environment!")

for pkg in packages:
    try:
        d, b, h = collect_all(pkg)
        datas += d
        binaries += b
        hiddenimports += h
    except Exception as exc:  # package not installed / not used
        print(f"[spec] skipping {pkg}: {exc}")

# ---------------------------------------------------------------------------
# 3. OpenMM native libraries + platform plugins. These live outside
#    site-packages (in %CONDA_PREFIX%\Library\lib), so collect_all misses them.
# ---------------------------------------------------------------------------
omm_lib = openmm.version.openmm_library_path
omm_plugins = os.path.join(omm_lib, "plugins")

for f in os.listdir(omm_lib):
    if f.lower().endswith(".dll"):
        binaries.append((os.path.join(omm_lib, f), "."))

if os.path.isdir(omm_plugins):
    for f in os.listdir(omm_plugins):
        if f.lower().endswith(".dll"):
            binaries.append((os.path.join(omm_plugins, f), "openmm_plugins"))

# ---------------------------------------------------------------------------
# 3b. Java runtime for OSPREY. Finds the Java that JPype uses on this PC
#     (e.g. C:\Program Files\Java\jdk-17.0.12) and copies it into the app as
#     a "jre" folder, so the client doesn't need Java installed.
#     run_app.py points JAVA_HOME at this folder at startup.
# ---------------------------------------------------------------------------
import jpype
jvm_dll = jpype.getDefaultJVMPath()                    # ...\jdk-17.0.12\bin\server\jvm.dll
java_home = os.path.dirname(os.path.dirname(os.path.dirname(jvm_dll)))
print(f"[spec] bundling Java from: {java_home}")
datas.append((java_home, "jre"))

# ---------------------------------------------------------------------------
# 4. Build
# ---------------------------------------------------------------------------
a = Analysis(
    ["run_app.py"],
    pathex=["."],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    runtime_hooks=[],
    excludes=[],  # see notes: e.g. ["tkinter"] can shrink the build if unused
    noarchive=False,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name=APP_NAME,
    console=True,   # keep True while testing so you can see errors; False later
    upx=False,      # UPX tends to break CUDA / MKL DLLs
    # icon="icon.ico",
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name=APP_NAME,
)
