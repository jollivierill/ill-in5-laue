"""Shared pytest set-up: Agg backend, repository on the path, test data files.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os
import sys

import matplotlib
import pytest

matplotlib.use("Agg")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

DATA = os.path.join(ROOT, "tests", "data")

# Experimental images are not stored in the git repository (size). Put them in
# tests/data or in the folder named by the LAUE_TEST_DATA environment variable;
# the tests that need them are skipped otherwise.
EXTERNAL_DATA = ("009105.nxs", "009106.nxs", "Silicon_crystal.jpg")


def data(name):
    """Path of a test file; skip the test if an experimental image is missing."""
    if name not in EXTERNAL_DATA:
        return os.path.join(DATA, name)
    for folder in (os.environ.get("LAUE_TEST_DATA"), DATA):
        if folder and os.path.isfile(os.path.join(folder, name)):
            return os.path.join(folder, name)
    pytest.skip(f"experimental test data {name} not available "
                "(see tests/data/README.md)")
