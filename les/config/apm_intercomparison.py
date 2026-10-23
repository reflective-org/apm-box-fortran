"""Prescribed conditions and initial state for the Fortran demonstration."""

from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NBINS = 40
DATA_ROOT = ROOT / "inputs"
MANIFEST = ROOT / "inputs" / "apm-tables.json"


@dataclass(frozen=True)
class Conditions:
    temperature_k: float = 278.0
    pressure_pa: float = 101325.0
    rh_percent: float = 50.0
    ion_pairs_cm3_s: float = 5.0
    ammonia_cm3: float = 1.0e8
    wet_growth_factor: float = 1.0
    acid_production_cm3_s: float = 0.0


CONDITIONS = Conditions()
DURATION_S = 600.0
DT_S = 1.0
OUTPUT_EVERY_S = 60.0
INITIAL_ACID_CM3 = 1.0e7
INITIAL_NUMBER_CM3 = 1000.0
INITIAL_MEDIAN_RADIUS_M = 20.0e-9
INITIAL_GEOMETRIC_SIGMA = 1.6
MECHANISM = "TIMN"
MECHANISMS = {"BHN": 1, "BIMN": 2, "THN": 3, "TIMN": 4}
PROCESSES = ("coagulation", "condensation", "nucleation")
