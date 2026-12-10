import pytest

import buildamol as bam


@pytest.fixture(autouse=True)
def load_all_compounds():
    # Some tests unload compounds; reload them so tests don't depend on run order.
    bam.load_all_compounds()
