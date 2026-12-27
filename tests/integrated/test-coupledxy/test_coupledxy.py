import pytest
from boututils.run_wrapper import launch_safe


@pytest.mark.parametrize("mat_type", ["aij", "baij"])
@pytest.mark.parametrize("ranks,nxpe", [(1, 1), (2, 1), (2, 2)])
def test_coupledxy(ranks, nxpe, mat_type):
    launch_safe(
        f"./test-coupledxy NXPE={nxpe} coupledxy:petsc:mat_type={mat_type}",
        nproc=ranks,
        mthread=1,
    )
