import pytest
from boututils.run_wrapper import launch_safe


@pytest.mark.serial
def test_runtest():
    launch_safe("timeout 3s ./test-coordinates-initialization", nproc=3, mthread=1)
