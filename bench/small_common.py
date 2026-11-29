"""Paths and tool binaries shared by compare_tools_small_sets.py, external_oracles.py and compare_tools_published_sets.py.

Sequence helpers are in dna.py.
"""

import os

from config import PATHS

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


TEMP_DIR = os.path.join(ROOT, "temp")

BIN = {
    "optik": os.path.join(ROOT, "target/release/optik"),
    "sshash": str(PATHS["sshash"]),
    "sbwt": str(PATHS["sbwt"]),
    "fmsi": str(PATHS["fmsi"]),
    "kmercamel": str(PATHS["kmercamel"]),
    "cuttlefish": str(PATHS["cuttlefish"]),
    "bifrost": str(PATHS["bifrost"]),
    "minimap2": str(PATHS["minimap2"]),
    "wfmash": str(PATHS["wfmash"]),
    "kmc": os.path.join(TEMP_DIR, "KMC/bin/kmc"),
    "kmc_dump": os.path.join(TEMP_DIR, "KMC/bin/kmc_dump"),
    "kmc_tools": os.path.join(TEMP_DIR, "KMC/bin/kmc_tools"),
}

# The files `cargo build --release` compiles into optik.
OPTIK_SOURCE_DIRS = ("src", "include", "tools/src")
OPTIK_SOURCE_EXTS = (".rs", ".cpp", ".hpp", ".h")
OPTIK_BUILD_FILES = ("build.rs", "Cargo.toml")


def optik_stale():
    """The newest optik source, relative to the repository, when target/release/optik is missing or older than it, else None.

    Only modification times are compared, so a copy or checkout that rewrites them after a build also counts as stale."""
    srcs = [
        os.path.join(root, fname)
        for top in OPTIK_SOURCE_DIRS
        for root, _, files in os.walk(os.path.join(ROOT, top))
        for fname in files
        if fname.endswith(OPTIK_SOURCE_EXTS)
    ] + [os.path.join(ROOT, name) for name in OPTIK_BUILD_FILES]
    newest = max(srcs, key=os.path.getmtime)
    exe = BIN["optik"]

    if os.path.exists(exe) and os.path.getmtime(exe) >= os.path.getmtime(newest):
        return None

    return os.path.relpath(newest, ROOT)

DATA = os.path.join(TEMP_DIR, "sshash/data")
