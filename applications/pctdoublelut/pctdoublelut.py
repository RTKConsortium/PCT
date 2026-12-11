#!/usr/bin/env python
import argparse
from multiprocessing import Pool
import os
import warnings

import numpy as np
from itk import PCT as pct
import uproot
import opengate as gate


def build_parser():
    parser = pct.PCTArgumentParser(
        description="Convert TOF to WEPL using a fit on Monte Carlo data",
    )

    parser.add_argument(
        "-o", "--output", help="Path of outputs", default="pctdoublelut"
    )
    parser.add_argument(
        "-n",
        "--number-of-particles",
        help="Number of generated particles",
        default=1000,
        type=int,
    )
    parser.add_argument("-m", "--material", help="Material", default="G4_WATER")
    parser.add_argument(
        "--wepl-step",
        help="Step between two WEPLs",
        default=1.0,
        type=float,
    )
    parser.add_argument(
        "--max-wepl",
        help="Maximum WEPL",
        default=260.0,
        type=float,
    )
    parser.add_argument(
        "-w",
        "--phantom-width",
        help="Phantom width",
        default=40.0,
        type=float,
    )
    parser.add_argument(
        "-e",
        "--initial-energy",
        help="Initial energy of the protons (in MeV)",
        default=200.0,
        type=float,
    )
    parser.add_argument("--seed", help="Seed for random number generator", type=int)

    return parser


epsilon_mm = 1e-5


def pv(verbose, *args, **kwargs):
    if verbose:
        print(*args, **kwargs)


def get_gate_output(output):
    return os.path.join(output, "gate")


def tof_fit_mc(
    wepl,
    output,
    material,
    phantom_width_cm,
    number_of_particles,
    initial_energy,
    seed,
    verbose,
):
    u = gate.g4_units
    nm, mm, cm, m, sec, MeV = u.nm, u.mm, u.cm, u.m, u.second, u.MeV

    # Simulation
    sim = gate.Simulation()

    sim.random_engine = "MersenneTwister"
    sim.run_timing_intervals = [[0.0 * sec, 1.0 * sec]]
    sim.check_volumes_overlap = False
    sim.g4_verbose = True
    sim.progress_bar = verbose
    sim.output_dir = get_gate_output(output)

    if seed is not None:
        sim.random_seed = seed

    # Misc
    yellow = [1, 1, 0, 1]
    blue = [0, 0, 1, 1]

    # Geometry
    sim.world.material = "G4_AIR"
    sim.world.size = [4 * m, 4 * m, 4 * m]
    sim.world.set_max_step_size(1.0 * mm)

    # Phantom
    if wepl > 0.0:
        phantom = sim.add_volume("Box", name="Phantom")
        phantom.size = [
            phantom_width_cm * cm,
            phantom_width_cm * cm,
            wepl * mm,
        ]
        phantom.material = material
        phantom.color = blue

    # Beam
    source = sim.add_source("GenericSource", "mybeam")
    source.particle = "proton"
    source.energy.mono = initial_energy * MeV
    source.energy.type = "mono"
    source.position.type = "box"
    source.position.size = [1 * nm, 1 * nm, 1 * nm]
    source.position.translation = [
        0 * mm,
        0 * mm,
        (-wepl / 2) * mm - 0.5 * nm,
    ]
    source.direction.type = "momentum"
    source.direction.momentum = [0, 0, 1]
    source.number_of_primaries = number_of_particles

    # Physics list
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"
    sim.physics_manager.user_limits_particles = "proton"

    # Phase spaces
    plane = sim.add_volume("Box", "PlanePhaseSpace")
    plane.size = [phantom_width_cm * cm, phantom_width_cm * cm, 1 * nm]
    plane.translation = [0.0 * mm, 0.0 * mm, (wepl / 2) * mm]
    plane.material = "G4_AIR"
    plane.color = yellow

    phase_space = sim.add_actor("PhaseSpaceActor", "PhaseSpace")
    phase_space.attached_to = plane.name
    phase_space.output_filename = f"wepl{wepl:.3f}_ps.root"
    phase_space.attributes = [
        "EventID",
        "TrackID",
        "Position",
        "LocalTime",
        "PostVelocity",
    ]
    F = gate.actors.filters.GateFilterBuilder()
    phase_space.filter = F.ParticleName == "proton"

    sim.run()


def process_wepl(wepl, output):
    data = uproot.open(
        os.path.join(get_gate_output(output), f"wepl{wepl:.3f}_ps.root:PhaseSpace"),
        library="np",
    )
    return wepl, np.mean(data["LocalTime"]), np.mean(data["PostVelocity"])


def tof_fit(wepls, output):

    results = []
    points = []

    with Pool() as pool:
        for wepl in wepls:
            result = pool.apply_async(
                process_wepl,
                (wepl, output),
            )
            results.append(result)
        pool.close()
        pool.join()
    for result in results:
        point = result.get()
        points.append(point)

    np.savetxt(os.path.join(output, "data.txt"), points)

    data = np.array(points)
    wepls = data[:, 0]
    tofs = data[:, 1]
    velocities = data[:, 2]

    degs = range(3, 10)

    for deg in degs:
        tof_coeffs = np.polyfit(wepls, tofs, deg)
        vel_coeffs = np.polyfit(wepls, velocities, deg)
        np.savetxt(os.path.join(output, f"tof_coeffs_{deg}.txt"), tof_coeffs)
        np.savetxt(os.path.join(output, f"vel_coeffs_{deg}.txt"), vel_coeffs)


def process(args_info: argparse.Namespace):
    wepls = np.arange(
        0.0, args_info.max_wepl + args_info.wepl_step, args_info.wepl_step
    )

    results = []

    # Catch DeprecationWarnings coming from opengate and making PCT tests fail
    # To be removed once the warnings are gone from opengate
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=DeprecationWarning)

        with Pool(maxtasksperchild=1) as pool:
            for wepl in wepls:
                result = pool.apply_async(
                    tof_fit_mc,
                    (
                        wepl,
                        args_info.output,
                        args_info.material,
                        args_info.phantom_width,
                        args_info.number_of_particles,
                        args_info.initial_energy,
                        args_info.seed,
                        args_info.verbose,
                    ),
                )
                results.append(result)
            pool.close()
            pool.join()
        for result in results:
            result.get()

    tof_fit(wepls, args_info.output)


def main(argv=None):
    parser = build_parser()
    args_info = parser.parse_args(argv)
    process(args_info)


if __name__ == "__main__":
    main()
