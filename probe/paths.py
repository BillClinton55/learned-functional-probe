"""Where things are.

Everything inside the repository is found relative to this file. Two things live outside it and are found
through environment variables:

  DFT_MODELS   folder that holds train/runs/trained-on-qm9 (the released checkpoint). Default: ~/dft_models
  DFT_DATA     folder the mldft package wants for its data. Default: ~/dft_data
  QM9_SDF      optional: the QM9 geometry file (gdb9.sdf), needed only for molecules that are not in
               geometries/. Default: $DFT_DATA/qm9/gdb9.sdf
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEOMETRIES = ROOT / "geometries"
RESULTS = ROOT / "results"
CACHE = ROOT / ".cache"          # per-atom vectors written by probe.run for probe.library; not committed

DFT_DATA = Path(os.environ.setdefault("DFT_DATA", str(Path.home() / "dft_data")))
DFT_MODELS = Path(os.environ.setdefault("DFT_MODELS", str(Path.home() / "dft_models")))
CHECKPOINT = DFT_MODELS / "train" / "runs" / "trained-on-qm9"
QM9_SDF = Path(os.environ.get("QM9_SDF", str(DFT_DATA / "qm9" / "gdb9.sdf")))
