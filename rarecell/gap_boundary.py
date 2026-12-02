"""Multi-anchor local distance steps, measured in the same RNA as candidate discovery."""
from functools import lru_cache

import numpy as np
from sklearn.preprocessing import normalize

from .config import fingerprint
from .gapclust import FAMILY


METHOD = "rna_gap_boundary/1"
STATES = ("uncertain", "inside", "outside")


def exclusive_cores(groups, n):
    counts = np.zeros(n, dtype=int)
    for group in groups:
        counts[group["members"]] += 1
    return {g["id"]: g["members"][counts[g["members"]] == 1] for g in groups}


class GapBoundary:
    """Bound memory by sorting one distance vector at a time and caching short neighbour lists."""
    def __init__(self, rows, cells, genes):
        self.rows = rows
        self.unit = normalize(rows, norm="l2", axis=1)
        self.valid = np.diff(self.unit.indptr) > 0
        self.cells = np.asarray(cells)
        self.genes = genes
        self.neighbours = lru_cache(maxsize=128)(self._neighbours)
        self.profile = lru_cache(maxsize=32)(self._profile)

    def _neighbours(self, anchor):
        # Self is excluded from the sort, then restored at rank one, even with exact ties.
        ids = np.flatnonzero(self.valid)
        ids = ids[ids != anchor]
        sim = (self.unit @ self.unit[anchor].T).toarray().ravel()
        ordered = ids[np.argsort(-sim[ids], kind="stable")[:201]]
        dist = np.sqrt(np.maximum(0., 2. - 2. * np.clip(sim[ordered], -1., 1.)))
        return np.r_[anchor, ordered], np.r_[0., dist]

    def _peak(self, anchor, core):
        ids, distances = self.neighbours(anchor)
        if len(ids) < 5:
            return None
        step = np.diff(distances)
        peer_steps = np.diff(self.neighbours(int(ids[1]))[1])
        smooth = (step + peer_steps) / 2.
        peak = 2*smooth[1:-1] - smooth[:-2] - smooth[2:]
        ranks = np.arange(2, len(distances)-1)
        med = np.median(peak)
        noise = max(1e-7, med + 3*1.4826*np.median(np.abs(peak-med)))
        hits = np.cumsum(np.isin(ids, core))[ranks-1]
        # A global separation elsewhere in the sample cannot establish this core's boundary.
        eligible = ((step[1:-1] > step[:-2]) & (step[1:-1] > step[2:]) & (peak > noise)
                    & (2*hits >= len(core)) & (2*hits >= ranks))
        ix = np.flatnonzero(eligible)
        if not len(ix):
            return None
        j = ix[np.argmax(peak[ix])]
        rank = int(ranks[j])
        return rank, float(peak[j]), ids

    def _profile(self, core):
        core = np.array(core, dtype=int)
        core = core[self.valid[core]]
        if len(core) < 2:
            return [], 0, "insufficient_core"
        if len(core) > 400:
            return [], 0, "core_outside_rank_range"
        center = np.asarray(self.unit[core].mean(axis=0)).ravel()
        order = np.argsort(-(self.unit[core] @ center), kind="stable")
        # Span central and peripheral core cells with deterministic tie breaking.
        selected = core[order[np.linspace(0, len(order)-1, min(5, len(order)), dtype=int)]]
        peaks = []
        for anchor in selected:
            peak = self._peak(int(anchor), core)
            if peak is not None:
                peaks.append((int(anchor), *peak))
        if not peaks:
            return [], len(selected), "no_stable_peak"
        median_rank = np.median([p[1] for p in peaks])
        agreed = [p for p in peaks if abs(p[1] - median_rank) <= max(1., .25*median_rank)]
        if len(agreed) < max(2, int(np.ceil(2*len(selected)/3))):
            return [], len(selected), "no_stable_peak"
        return agreed, len(selected), "supported"

    def assess(self, core, query, nomination_refs=()):
        core = tuple(int(i) for i in np.unique(core))
        query = np.asarray(query, dtype=int)
        peaks, tried, status = self.profile(core)
        state = np.zeros(len(query), dtype=np.int8)
        card = dict(method=METHOD, evidence_family=FAMILY, status=status, core_size=len(core),
                    core_sha256=fingerprint(self.cells[list(core)].tolist()), anchors_tested=tried,
                    anchors=[], nomination_refs=sorted(set(nomination_refs)))
        if peaks:
            votes = np.zeros(len(query), dtype=int)
            inner, outer = set(), set()
            for anchor, rank, prominence, ids in peaks:
                votes += np.isin(query, ids[:rank])
                card["anchors"].append(dict(cell=str(self.cells[anchor]), rank=rank, peak=round(prominence, 7)))
                inner.update(ids[max(0, rank-3):rank])
                outer.update(ids[rank:rank+3])
            required = max(2, int(np.ceil(2*len(peaks)/3)))
            state[self.valid[query] & (votes >= required)] = 1
            state[self.valid[query] & (len(peaks)-votes >= required)] = 2
            inner_only, outer_only = sorted(inner-outer), sorted(outer-inner)
            if inner_only and outer_only:
                left = np.asarray(self.rows[inner_only].mean(axis=0)).ravel()
                right = np.asarray(self.rows[outer_only].mean(axis=0)).ravel()
                delta = left - right
                # Features enriched on either side, plus mean expression in the proposed cells.
                chosen = [i for i in np.argsort(-np.abs(delta), kind="stable")[:4] if abs(delta[i]) > 1e-8]
                proposed = (np.asarray(self.rows[query][:, chosen].mean(axis=0)).ravel()
                            if len(query) and chosen else [])
                card["flank_markers"] = [dict(gene=self.genes[g], inside=round(float(left[g]), 4),
                                               outside=round(float(right[g]), 4),
                                               proposed=round(float(proposed[j]), 4) if len(proposed) else None)
                                         for j,g in enumerate(chosen)]
        card["counts"] = {name: int(np.count_nonzero(state == i)) for i,name in enumerate(STATES)}
        return card, state
