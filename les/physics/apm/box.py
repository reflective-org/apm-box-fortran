"""NumPy/ctypes I/O for the Fortran library; all microphysics runs in Fortran."""

import ctypes as ct
from dataclasses import astuple, dataclass
from functools import cache
import json
import sys

import numpy as np

from les.config.apm_intercomparison import (
    CONDITIONS, DATA_ROOT, MANIFEST, MECHANISM, MECHANISMS, NBINS, PROCESSES, ROOT,
)

_array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
_double_ref = ct.POINTER(ct.c_double)


@cache
def _load_library():
    manifest = json.loads(MANIFEST.read_text())
    for entry in manifest["files"]:
        path = DATA_ROOT / entry["path"]
        if not path.is_file() or path.stat().st_size != entry["bytes"]:
            raise FileNotFoundError(f"Missing/incomplete APM tables: {path}. Run scripts/fetch_apm_data.py.")
    suffix = "dylib" if sys.platform == "darwin" else "so"
    path = ROOT / "build" / f"libapm_box.{suffix}"
    if not path.is_file():
        raise FileNotFoundError(f"Build {path} first with make.")
    lib = ct.CDLL(str(path))
    signatures = {
        "apm_initialize": [ct.c_char_p, ct.c_int],
        "apm_grid": [_array, _array, _double_ref],
        "apm_rates": [ct.c_double] * 6 + [_array],
        "apm_kernel": [ct.c_double] * 3 + [_array],
        "apm_step": [_array, _array, _double_ref] + [ct.c_double] * 8 + [ct.c_int] * 4
                    + [_double_ref, _double_ref, ct.POINTER(ct.c_int)],
    }
    for name, args in signatures.items():
        function = getattr(lib, name)
        function.argtypes = args
        function.restype = None
    # READJTIMN requires a trailing separator; the coagulation reader adds one.
    root = (str(DATA_ROOT.resolve()) + "/").encode()
    if len(root) > 255:
        raise ValueError("APM's upstream data-root buffer is limited to 255 bytes.")
    lib.apm_initialize(root, len(root))
    return lib


@dataclass
class State:
    number_cm3: np.ndarray
    acid_cm3: float
    volume_cm3_cm3: np.ndarray


@dataclass
class StepResult(State):
    nucleated_cm3: float
    condensed_molecules_cm3: float


class APM:
    """One sulfate population on the original 40-bin grid; independent states."""

    def __init__(self):
        self._lib = _load_library()
        self.radius_m = np.empty(NBINS)
        self.volume_cm3 = np.empty(NBINS)
        molecular_volume = ct.c_double()
        self._lib.apm_grid(self.radius_m, self.volume_cm3, ct.byref(molecular_volume))
        self.molecular_volume_cm3 = molecular_volume.value

    def state(self, number_cm3, acid_cm3):
        """Initialize volume at bin centers; carry both arrays thereafter."""
        number = np.array(number_cm3, dtype=np.float64, order="C", copy=True)
        if number.shape != (NBINS,) or not np.isfinite(number).all() or np.any(number < 0.):
            raise ValueError(f"number_cm3 must be a finite nonnegative array of shape ({NBINS},)")
        if not np.isfinite(acid_cm3) or acid_cm3 < 0.:
            raise ValueError("acid_cm3 must be finite and nonnegative")
        return State(number, float(acid_cm3), number * self.volume_cm3)

    def step(self, state, dt_s, conditions=CONDITIONS,
             processes=PROCESSES, mechanism=MECHANISM):
        """Return a new state. Diagnostics are integrated amounts over dt_s."""
        unknown = set(processes) - set(PROCESSES)
        if unknown:
            raise ValueError(f"Unknown processes: {unknown}")
        if mechanism not in MECHANISMS:
            raise ValueError(f"Unknown nucleation mechanism: {mechanism}")
        number = np.array(state.number_cm3, dtype=np.float64, order="C", copy=True)
        volume = np.array(state.volume_cm3_cm3, dtype=np.float64, order="C", copy=True)
        if number.shape != (NBINS,) or volume.shape != (NBINS,):
            raise ValueError(f"Number and volume arrays must have shape ({NBINS},)")
        acid = ct.c_double(state.acid_cm3)
        nucleated, condensed, status = ct.c_double(), ct.c_double(), ct.c_int()
        self._lib.apm_step(number, volume, ct.byref(acid), dt_s, *astuple(conditions),
                           *(int(p in processes) for p in PROCESSES), MECHANISMS[mechanism],
                           ct.byref(nucleated), ct.byref(condensed), ct.byref(status))
        if status.value:
            raise ValueError(f"Invalid box state or conditions (Fortran status {status.value})")
        return StepResult(number, acid.value, volume, nucleated.value, condensed.value)

    def rates(self, acid_cm3, area_um2_cm3, conditions=CONDITIONS):
        """BHN, BIMN, THN, TIMN in #/cm3/s; zero below APM's acid threshold."""
        c = conditions
        if not np.isfinite([acid_cm3, area_um2_cm3, *astuple(c)]).all():
            raise ValueError("Conditions must be finite")
        if min(acid_cm3, area_um2_cm3, c.ion_pairs_cm3_s, c.ammonia_cm3) < 0:
            raise ValueError("Concentrations, ionization, and surface area must be nonnegative")
        if not 0 < c.rh_percent < 100 or c.temperature_k <= 0:
            raise ValueError("Temperature must be positive and RH strictly between 0 and 100")
        rates = np.empty(4)
        self._lib.apm_rates(acid_cm3, c.rh_percent, c.temperature_k, c.ion_pairs_cm3_s,
                            area_um2_cm3, c.ammonia_cm3, rates)
        return dict(zip(MECHANISMS, rates))

    def kernel(self, conditions=CONDITIONS):
        c = conditions
        if not np.isfinite([c.temperature_k, c.pressure_pa, c.wet_growth_factor]).all() or \
                min(c.temperature_k, c.pressure_pa) <= 0 or c.wet_growth_factor < 1:
            raise ValueError("Invalid conditions for coagulation kernel")
        kernel = np.empty((NBINS, NBINS))
        self._lib.apm_kernel(c.temperature_k, c.pressure_pa, c.wet_growth_factor, kernel)
        return kernel
