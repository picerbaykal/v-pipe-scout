import sys

import pytest
import pandas as pd
from pathlib import Path

# The worker imports the app's modules (api, process, utils) from /app_shared,
# where the app folder is mounted in its container. Outside the container
# (the CI runner, a laptop) that folder does not exist: use the repository's
# app/ instead, first on the path as /app_shared is in the container.
_APP = Path(__file__).resolve().parents[2] / "app"
if not Path("/app_shared").is_dir() and _APP.is_dir() and str(_APP) not in sys.path:
    sys.path.insert(0, str(_APP))


# Fixtures for the deconvolution test

@pytest.fixture(scope="session")
def mutation_counts_df():
    """Fixture to load the mutation counts DataFrame."""
    file_path = Path(__file__).parent / "data/deconvolution/mutation_counts_coverage.csv"
    return pd.read_csv(file_path)

@pytest.fixture(scope="session")
def mutation_variant_matrix_df():
    """Fixture to load the mutation variant matrix DataFrame."""
    file_path = Path(__file__).parent / "data/deconvolution/mutation_variant_matrix.csv"
    return pd.read_csv(file_path)

@pytest.fixture(scope="session")
def expected_output_df():
    """Fixture to load the expected output DataFrame."""
    file_path = Path(__file__).parent / "data/deconvolution/deconvolution_expected.json"
    return pd.read_json(file_path)