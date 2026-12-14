#!/usr/bin/env python3
"""Runs a session notebook part by part, each part in a kernel of its own, and stores the outputs in the notebook.

    python run_session.py session5/session5.ipynb                    every part, in the order of the notebook
    python run_session.py session2/session2.ipynb --parts 2C 2A 2B   only these parts, in this order

Each session notebook holds all the parts of its session (Parts A, B, C and so on). Every cell carries the key of
its part in its metadata ("unit"), and a cell added without one belongs to the part of the cell above it. Each part
is run in a new kernel, from the folder of the notebook, in the same way as when every part was a notebook of its
own. Part C of Session 2 needs the environment of requirements-ml.txt. It is run only when ML_KERNEL names the
Jupyter kernel of that environment, and otherwise it keeps the outputs stored in the notebook.
"""
import argparse
import os
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ap = argparse.ArgumentParser()
ap.add_argument("notebook")
ap.add_argument("--parts", nargs="*", help="keys of the parts to run, as in the metadata of the notebook")
args = ap.parse_args()

path = Path(args.notebook).resolve()
nb = nbformat.read(path, as_version=4)
kernels = {k: v.get("kernel", "python3") for k, v in nb.metadata.get("units", {}).items()}
groups, unit = {}, None
for i, cell in enumerate(nb.cells):
    unit = cell.metadata.get("unit", unit)
    groups.setdefault(unit, []).append(i)

for unit in args.parts or list(groups):
    if unit not in groups:
        raise SystemExit("%s has no part %s (parts: %s)" % (path.name, unit, ", ".join(map(str, groups))))
    index = groups[unit]
    if not any(nb.cells[i].cell_type == "code" for i in index):
        continue
    kernel = kernels.get(unit, "python3")
    if kernel != "python3":
        kernel = os.environ.get("ML_KERNEL")
        if not kernel:
            print("%s, part %s: needs the kernel of requirements-ml.txt (ML_KERNEL), stored outputs kept" % (path.name, unit))
            continue
    part = nbformat.v4.new_notebook(cells=[nb.cells[i] for i in index], metadata=nb.metadata)
    t0 = time.time()
    NotebookClient(part, timeout=7200, kernel_name=kernel, resources={"metadata": {"path": str(path.parent)}}).execute()
    for i, done in zip(index, part.cells):
        if done.cell_type == "code":
            nb.cells[i].outputs = done.outputs
            nb.cells[i].execution_count = done.execution_count
            nb.cells[i].metadata.pop("execution", None)
    print("%s, part %s: ran in %.0f s" % (path.name, unit, time.time() - t0))

nbformat.write(nb, path)
