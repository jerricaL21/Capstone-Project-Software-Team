"""
Launcher for the Streamlit app when it is frozen with PyInstaller.

PyInstaller can't build `streamlit run app.py` directly, so this script
starts Streamlit's own CLI and points it at the bundled copy of app.py.
"""
import os
import sys
import multiprocessing


def resource_path(rel_path: str) -> str:
    """Path to a bundled file. Works both frozen and when run as a normal script."""
    base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, rel_path)


def _run_as_python(args):
    """Handle `MyApp.exe script.py ...`, `-c code` and `-m module` like python.exe would."""
    import runpy

    # Skip harmless interpreter flags such as -u (unbuffered output)
    while args and args[0] in ("-u", "-B", "-E", "-s", "-I", "-O"):
        args = args[1:]
    if not args:
        return  # nothing left: start the app normally

    first = args[0]

    # Run a command-line tool that came with a Python package (e.g. prppi),
    # using the package's own "console_scripts" entry point.
    if first == "--entry-point" and len(args) > 1:
        from importlib.metadata import entry_points
        name = args[1]
        eps = [ep for ep in entry_points(group="console_scripts") if ep.name == name]
        if not eps:
            print(f"Tool '{name}' is not bundled in this app.", file=sys.stderr)
            sys.exit(1)
        sys.argv = [name] + args[2:]
        result = eps[0].load()()
        sys.exit(result if isinstance(result, int) else 0)

    if first == "-c" and len(args) > 1:
        sys.argv = ["-c"] + args[2:]
        exec(compile(args[1], "<string>", "exec"), {"__name__": "__main__"})
        sys.exit(0)

    if first == "-m" and len(args) > 1:
        if args[1] in ("pip", "ensurepip", "venv"):
            print(f"'{args[1]}' is not available inside the packaged app.", file=sys.stderr)
            sys.exit(1)
        sys.argv = args[1:]
        runpy.run_module(args[1], run_name="__main__", alter_sys=True)
        sys.exit(0)

    if first.lower().endswith(".py") and os.path.isfile(first):
        script = os.path.abspath(first)
        sys.argv = [script] + args[1:]
        sys.path.insert(0, os.path.dirname(script))
        runpy.run_path(script, run_name="__main__")
        sys.exit(0)

    # Anything else (e.g. a Streamlit flag): fall through and start the app.


if __name__ == "__main__":
    multiprocessing.freeze_support()

    if getattr(sys, "frozen", False):
        # OpenMM: point it at the bundled platform plugins (CPU / CUDA / OpenCL).
        # This must happen BEFORE openmm is imported anywhere.
        os.environ.setdefault("OPENMM_PLUGIN_DIR", resource_path("openmm_plugins"))

        # PyMOL: point it at its bundled data folder.
        pymol_data = resource_path(os.path.join("pymol", "data"))
        if os.path.isdir(pymol_data):
            os.environ.setdefault("PYMOL_DATA", pymol_data)

        # OSPREY runs on Java. If a Java runtime was bundled in a "jre" folder,
        # use it, so the client doesn't need Java installed.
        bundled_jre = resource_path("jre")
        if os.path.isdir(bundled_jre):
            os.environ["JAVA_HOME"] = bundled_jre
            os.environ["PATH"] = (
                os.path.join(bundled_jre, "bin") + os.pathsep + os.environ.get("PATH", "")
            )

        # ── "Act like python.exe" mode ───────────────────────────────────────
        # In the packaged app, sys.executable is MyApp.exe, not python.exe.
        # Code that runs  [sys.executable, "some_script.py", ...]  (for example
        # to run an OSPREY script) would otherwise start a second copy of the
        # whole app. Instead, run the requested script and exit.
        if len(sys.argv) > 1:
            _run_as_python(sys.argv[1:])

    from streamlit.web import cli as stcli

    sys.argv = [
        "streamlit",
        "run",
        resource_path("gui.py"),           # main Streamlit file
        "--global.developmentMode=false",  # required, or Streamlit errors out when frozen
        "--server.headless=false",         # open the browser automatically
        "--server.fileWatcherType=none",   # no source files to watch in a bundle
        "--browser.gatherUsageStats=false",
        # "--server.port=8501",            # uncomment to pin a port
    ]
    sys.exit(stcli.main())
