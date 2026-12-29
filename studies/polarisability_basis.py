"""Is the network's large polarisability simply closer to the complete-basis PBE value than its reference is?

The reference basis 6-31G(2df,p) has no diffuse functions, which polarisabilities need, so the reference value itself is
too small. This script measures by how much: it computes the PBE polarisability of the same geometry by finite fields
(two signs, 0.001 a.u.) in 6-31G(2df,p), aug-cc-pVDZ and aug-cc-pVTZ. No network is involved.

Run: python -m studies.polarisability_basis [molecule] [basis]      with a basis name, only that basis is computed
Output: results/studies/polarisability_basis_<molecule>.json (updated basis by basis)
"""
import json
import sys
import time

import numpy as np
from pyscf import dft, gto

from probe.molecules import find_geometry
from probe.paths import RESULTS

FIELD = 1e-3
BASES = ("6-31G(2df,p)", "aug-cc-pVDZ", "aug-cc-pVTZ")


def polarisability(xyz, basis):
    mol = gto.M(atom=xyz, basis=basis, unit="Angstrom", verbose=0)
    x_ao = mol.intor_symmetric("int1e_r", comp=3)
    h0 = mol.intor_symmetric("int1e_kin") + mol.intor_symmetric("int1e_nuc")

    def run(extra, dm0=None):
        mf = dft.RKS(mol, xc="PBE").density_fit()  # Coulomb term by density fitting, for speed
        mf.grids.level, mf.conv_tol = 3, 1e-10
        mf.get_hcore = lambda *args, **kwargs: h0 + extra
        mf.kernel(dm0=dm0)
        assert mf.converged
        return np.asarray(mf.make_rdm1())

    dm0 = run(0 * h0)
    alpha = np.zeros(3)
    for a in range(3):
        alpha[a] = -float(
            np.einsum("ij,ij->", run(FIELD * x_ao[a], dm0) - run(-FIELD * x_ao[a], dm0), x_ao[a])
        ) / (2 * FIELD)
    return mol.nao, alpha


if __name__ == "__main__":
    xyz, name = find_geometry(sys.argv[1] if len(sys.argv) > 1 else "gdb_14")
    path = RESULTS / "studies" / f"polarisability_basis_{name}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    for basis in sys.argv[2:] or BASES:
        t0 = time.time()
        functions, alpha = polarisability(xyz, basis)
        out = json.loads(path.read_text()) if path.exists() else {}
        out[basis] = {"functions": int(functions), "alpha": alpha.tolist(), "mean": float(alpha.mean())}
        path.write_text(json.dumps(out, indent=1) + "\n")
        print(
            f"{name}  PBE/{basis:13s} ({functions:3d} functions): polarisability xx yy zz = {alpha.round(3)}, "
            f"mean {alpha.mean():.3f} a.u.   [{time.time() - t0:.0f} s]", flush=True
        )
