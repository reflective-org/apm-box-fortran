import ctypes as ct
import subprocess
import sys

import numpy as np
import pytest

from les.config.apm_intercomparison import DATA_ROOT, ROOT
from les.physics.apm.box import APM


@pytest.fixture(scope="session")
def apm():
    subprocess.run(["make"], cwd=ROOT, check=True)
    return APM()


@pytest.fixture(scope="session")
def reference(tmp_path_factory):
    """Compile the byte-identical original coagulation module separately."""
    build = tmp_path_factory.mktemp("upstream_reference")
    init = (ROOT / "les/config/apm_init_mod.F90").read_text()
    # Original unused sea-salt/BC/scavenging branches require these declarations.
    extra = """
  integer, parameter :: nsea=20, ndstb=15, ntyp=5, nbcoc=15
  real*8 :: vsalt(nsea), vbcoc(nbcoc), rdst(ndstb)
  real*8 :: coagparss(nsea,nsea,nsea), coagpbcoc(nbcoc,nbcoc,nbcoc)
"""
    (build / "apm_init_mod.F90").write_text(init.replace("contains\n", extra + "contains\n", 1))
    library = build / ("reference.dylib" if sys.platform == "darwin" else "reference.so")
    subprocess.run([
        "gfortran", "-O2", "-fPIC", "-cpp", "-DAPM", "-ffixed-line-length-none", "-ffree-line-length-none",
        "-dynamiclib" if sys.platform == "darwin" else "-shared", f"-J{build}", f"-I{build}",
        str(ROOT / "les/config/apm_constants.F90"), str(build / "apm_init_mod.F90"),
        str(ROOT / "tests/reference/apm_coag_mod.F90"),
        str(ROOT / "les/physics/apm/upstream/apm_grow_mod.F"),
        str(ROOT / "tests/reference_driver.F90"), "-o", str(library),
    ], check=True, cwd=build)
    lib = ct.CDLL(str(library))
    lib.reference_initialize.argtypes = [ct.c_char_p, ct.c_int]
    lib.reference_initialize.restype = None
    lib.reference_process.argtypes = [np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")]*2 + [
                                      ct.POINTER(ct.c_double)] + [ct.c_double] * 4 + [ct.c_int]
    lib.reference_process.restype = None
    root = (str(DATA_ROOT) + "/").encode()
    lib.reference_initialize(root, len(root))
    return lib
