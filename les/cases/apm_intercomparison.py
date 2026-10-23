"""Run: python -m les.cases.apm_intercomparison [all|none|process-name]."""

import argparse
import csv

import numpy as np

from les.config import apm_intercomparison as cfg
from les.physics.apm.box import APM


def initial_number(model):
    radius = model.radius_m
    edges = np.empty(len(radius) + 1)
    edges[1:-1] = np.sqrt(radius[:-1] * radius[1:])
    edges[0] = radius[0] ** 2 / edges[1]
    edges[-1] = radius[-1] ** 2 / edges[-2]
    widths = np.diff(np.log(edges))
    weights = np.exp(-0.5 * (np.log(radius / cfg.INITIAL_MEDIAN_RADIUS_M)
                            / np.log(cfg.INITIAL_GEOMETRIC_SIGMA)) ** 2) * widths
    return cfg.INITIAL_NUMBER_CM3 * weights / weights.sum()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", choices=("all", "none", *cfg.PROCESSES), default="all", nargs="?")
    args = parser.parse_args()
    processes = cfg.PROCESSES if args.process == "all" else (() if args.process == "none" else (args.process,))
    model = APM()
    state = model.state(initial_number(model), cfg.INITIAL_ACID_CM3)
    budget0 = state.acid_cm3 + state.volume_cm3_cm3.sum() / model.molecular_volume_cm3
    output = cfg.ROOT / "runs" / args.process
    output.mkdir(parents=True, exist_ok=True)
    nucleated = condensed = time = 0.0
    max_error = 0.0
    with (output / "summary.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("time_s", "number_cm3", "acid_cm3", "particle_volume_cm3_cm3",
                         "nucleated_cm3", "condensed_molecules_cm3", "relative_budget_error"))
        next_output = 0.0
        while True:
            volume = state.volume_cm3_cm3.sum()
            expected = budget0 + cfg.CONDITIONS.acid_production_cm3_s * time
            error = (state.acid_cm3 + volume / model.molecular_volume_cm3 - expected) / expected
            max_error = max(max_error, abs(error))
            if time >= next_output or time >= cfg.DURATION_S:
                writer.writerow((time, state.number_cm3.sum(), state.acid_cm3, volume, nucleated, condensed, error))
                next_output += cfg.OUTPUT_EVERY_S
            if time >= cfg.DURATION_S:
                break
            dt = min(cfg.DT_S, cfg.DURATION_S - time)
            result = model.step(state, dt, cfg.CONDITIONS, processes, cfg.MECHANISM)
            state = result
            nucleated += result.nucleated_cm3
            condensed += result.condensed_molecules_cm3
            time += dt
    np.savetxt(output / "distribution.csv", np.column_stack((model.radius_m, state.number_cm3, state.volume_cm3_cm3)),
               delimiter=",", header="radius_m,number_cm3,volume_cm3_cm3", comments="")
    print(f"{args.process}: N={state.number_cm3.sum():.8g} cm^-3; H2SO4={state.acid_cm3:.8g} cm^-3")
    print(f"Maximum relative sulfate-equivalent budget error: {max_error:.3e}")
    print(f"Output: {output}")


if __name__ == "__main__":
    main()
