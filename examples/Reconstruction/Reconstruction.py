#!/usr/bin/env python

import os
import sys
import warnings
from itk import PCT as pct
from itk import RTK as rtk
import opengate
from opengate.contrib.protonct.protonct import protonct

if len(sys.argv) < 2:
    print("Usage: python Reconstruction.py <outputfolder>")
    sys.exit(1)

output_folder = sys.argv[1]

number_of_projections = 90

# Generate some data
gate_folder = os.path.join(output_folder, "gate")
protonct(gate_folder, projections=number_of_projections, verbose=False)

# opengate compatibility layer
# Can be removed starting from opengate>10.1.2
gate_output_folder = (
    gate_folder
    if int(opengate.utility.version("opengate").split(".")[2]) > 2
    else os.path.join("output", gate_folder)
)

# Add noise to generated data
for file in ["PhaseSpaceIn", "PhaseSpaceOut"]:
    pct.pctaddnoise(
        input=os.path.join(gate_output_folder, f"{file}.root"),
        output=os.path.join(gate_output_folder, f"{file}_noisy.root"),
        tree=file,
        material_budget=0.01,
        tracker_distance=10.0,
        noise_position=1.0,
        noise_energy=1.0,
        seed=1234,
    )

# Convert GATE data to PCT list-mode
pairs_folder = os.path.join(output_folder, "pairs")
os.makedirs(pairs_folder, exist_ok=True)
pct.pctpairprotons(
    input_in=os.path.join(gate_output_folder, "PhaseSpaceIn_noisy.root"),
    input_out=os.path.join(gate_output_folder, "PhaseSpaceOut_noisy.root"),
    output=os.path.join(pairs_folder, "pairs.mhd"),
    psin="PhaseSpaceIn",
    psout="PhaseSpaceOut",
    plane_in=-110.0,
    plane_out=110.0,
    verbose=True,
)

# TODO cut the pairs (pctpaircuts is not converted to Python yet)

# Bin the pairs into projections
projections_folder = os.path.join(output_folder, "projections")
os.makedirs(projections_folder, exist_ok=True)
for p in range(number_of_projections):
    pct.pctbinning(
        input=os.path.join(pairs_folder, f"pairs{p:04d}.mhd"),
        output=os.path.join(projections_folder, f"projections{p}.mhd"),
        source=-1000.0,
        size=[200, 1, 200],
        spacing=[2.0, 1.0, 1.0],
        verbose=True,
    )

# Build geometry
geometry = os.path.join(output_folder, "geometry.xml")
rtk.rtksimulatedgeometry(
    nproj=number_of_projections, output=geometry, sdd=1000.0 + 110.0, sid=1000.0
)

# Reconstruct
pct.pctfdk(
    geometry=geometry,
    path=projections_folder,
    regexp=r"projections.*\.mhd",
    output=os.path.join(output_folder, "recon.mhd"),
    size=[210, 1, 210],
    verbose=True,
)
