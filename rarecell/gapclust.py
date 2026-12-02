"""Freeze upstream GapClust nominations without turning overlapping groups into a partition."""
import csv
from collections import defaultdict

import numpy as np
from scipy import io

from .data import digest
from .views import run_r


FAMILY = "rna_neighbour_gap"


def nominate(ds, pool, cfg, work, version):
    active = np.flatnonzero(np.diff(ds.x.indptr))
    k = min(cfg["gapclust_k"], max(0, len(active)-1))
    summary = dict(status="ok", k=k, n_informative=len(active), n_groups=0)
    if k < 5 or ds.x.shape[1] < 3:
        return dict(summary, reason="insufficient informative cells or genes")
    linear = ds.raw if ds.raw is not None else ds.linear_input
    if linear is None:
        if ds.info["layer"] != "log1p_normalized":
            raise ValueError("Missing linear expression for GapClust")
        linear = ds.x.copy()
        np.expm1(linear.data, out=linear.data)
    x = linear[active].astype(np.float64, copy=False)
    x = x[:, x.getnnz(axis=0) > 0]
    if x.shape[1] < 3:
        return dict(summary, reason="insufficient expressed genes")
    if not np.isfinite(x.data).all():
        raise ValueError("GapClust needs finite unlogged expression")
    io.mmwrite(str(work / "gap-input.mtx"), x.T.tocoo())
    run_r("gapclust", work, cfg, k, cfg["seed"])
    with (work / "gap-versions.tsv").open() as f:
        packages = {r["package"]: r["version"] for r in csv.DictReader(f, delimiter="\t")}
    groups = defaultdict(list)
    with (work / "gap-groups.tsv").open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != ["group", "anchor", "member", "skewness"]:
            raise ValueError("Invalid GapClust result header")
        for row in reader:
            groups[row["group"]].append((int(row["anchor"])-1, int(row["member"])-1, float(row["skewness"])))
    # Validate the whole response before adding even one nomination to the shared pool.
    nominations = []
    for group, rows in groups.items():
        anchors, members, skew = zip(*rows)
        if (len(set(anchors)) != 1 or len(set(skew)) != 1 or not np.isfinite(skew[0])
                or min(members) < 0 or max(members) >= len(active) or anchors[0] not in members
                or len(set(members)) != len(members) or len(members) != int(group) + 1):
            raise ValueError("Invalid native GapClust group " + group)
        indices = active[list(members)]
        anchor = pool.cells[active[anchors[0]]]
        source = dict(kind="gapclust", native_group=group, anchor=anchor, size=len(indices),
                      skewness=skew[0], evidence_family=FAMILY,
                      evidence_ref="gap/" + digest([version, anchor, sorted(pool.cells[i] for i in indices)])[:24])
        nominations.append((indices, source))
    for indices, source in nominations:
        pool.add(indices, source)
    return dict(summary, n_groups=len(nominations), packages=packages, n_expressed_genes=x.shape[1],
                normalization="unlogged median library size")
