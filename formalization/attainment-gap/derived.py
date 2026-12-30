"""Shared by the drivers that run another program of the directory with other parameters.

The source file of that program stays as it is on disk.  A driver names each change as a triple (old, new, count); the old text
must occur exactly `count` times, so a change that no longer applies stops the run.
"""

import platform
import subprocess
from pathlib import Path

FLAGS = ["-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off"]


def substitute(text, changes):
    """Apply the changes to the text; each old string must occur exactly as often as stated."""
    for old, new, count in changes:
        found = text.count(old)
        if found != count:
            raise ValueError(f"{old!r} occurs {found} times, expected {count}")
        text = text.replace(old, new)
    return text


def build(source, changes, directory, compiler="c++"):
    """Compile the changed copy of a C++ source in `directory`; returns the path of the binary."""
    directory = Path(directory)
    copy = directory / Path(source).name
    copy.write_text(substitute(Path(source).read_text(), changes))
    binary = directory / "cover"
    subprocess.run([compiler, *FLAGS, str(copy), "-o", str(binary)], check=True)
    return binary


def banner(*modules, compiler="c++"):
    """One line with the versions of Python and the given modules, one with the compiler and its flags."""
    parts = ["Python", platform.python_version()]
    for module in modules:
        parts += [module.__name__, module.__version__]
        if module.__name__ == "flint":
            parts += ["FLINT", module.__FLINT_VERSION__]
    print(*parts, platform.platform(), flush=True)
    version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    print(version, " ".join(FLAGS), flush=True)
