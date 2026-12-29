"""The network is not a fixed function for molecules with fewer than three heavy atoms.

The package writes each atom's density coefficients in a frame built from the directions to its two nearest heavy
atoms. With fewer than three heavy atoms it places dummy atoms at random positions instead (torch.randn in
mldft/ml/models/components/local_frames_module.py). This script sets small QM9 molecules up four times, evaluates the
network at the same Kohn-Sham density every time, and does the same for ethanol (three heavy atoms) as a control. The
random numbers are seeded here so that the output can be reproduced; the package does not seed them.

Run: python -m studies.small_molecules          (needs the QM9 file, see probe/paths.py)
Output: results/studies/small_molecules.json
"""
import json
import tempfile
from pathlib import Path

import numpy as np
import torch
from pyscf import gto

from probe.molecules import membership, qm9_entry
from probe.network import Network
from probe.paths import RESULTS
from probe.system import System

NAMES = {1: "methane", 2: "ammonia", 3: "water", 6: "formaldehyde", 7: "ethane", 8: "methanol", 14: "ethanol (control)"}
SET_UPS = 4

if __name__ == "__main__":
    network, rows = Network(), []
    folder = Path(tempfile.mkdtemp())
    print(
        "molecule | split (rebuilt) | network energy minus Kohn-Sham [mHa] at the same Kohn-Sham density, set up",
        SET_UPS, "times"
    )
    for number, name in NAMES.items():
        path = folder / f"gdb_{number}.xyz"
        path.write_text(qm9_entry(number)[0])
        system = System(network, str(path))
        errors = []
        for seed in range(SET_UPS):
            torch.manual_seed(seed)
            sample = network.gen.get_sample_from_mol(gto.M(atom=str(path), unit="Angstrom"))
            system.sample = sample  # new frames, same density: the raw coefficients are transformed again
            parts, _ = network.total(sample, system.vec(system.p_raw))
            errors.append(1000 * (parts["e_electronic"] + float(system.mol.energy_nuc()) - float(system.mf.e_tot)))
        rows.append(
            {
                "molecule": f"gdb_{number}", "name": name, "split_rebuilt": membership(f"gdb_{number}"),
                "errors_mHa": errors, "spread_mHa": float(np.ptp(errors))
            }
        )
        print(
            f"{name:20s} | {rows[-1]['split_rebuilt']:10s} | " + ", ".join(
                f"{e:+8.2f}" for e in errors
            ) + f"   spread {rows[-1]['spread_mHa']:.2e} mHa", flush=True
        )
    out = RESULTS / "studies"
    out.mkdir(parents=True, exist_ok=True)
    (out / "small_molecules.json").write_text(json.dumps(rows, indent=1) + "\n")
