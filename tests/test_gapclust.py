import json

import numpy as np
import pytest
from scipy import io, sparse

from rarecell import annotation, gapclust, providers
from rarecell.config import fingerprint, read_json, write_json
from rarecell.contrast_panels import panels
from rarecell.data import Dataset
from rarecell.forced_replay import replay
from rarecell.gap_boundary import GapBoundary, exclusive_cores
from rarecell.prepare import Pool
from rarecell.run import discover, resume
from rarecell.single_choice import choose
from test_routed import setup_input


def test_native_group_import_is_atomic_and_preserves_overlaps(tmp_path, monkeypatch):
    cells = list("abcdefg")
    dense = np.eye(7)
    dense[1] = 0
    x = sparse.csr_matrix(dense)
    ds = Dataset(x, x, [{"cell_id": c} for c in cells], [], {"layer": "counts"})
    pool = Pool(cells)
    cid = pool.add([0, 2], {"kind": "partition", "view": "V_HVG"})
    body = ["1\t1\t1\t3", "1\t1\t2\t3", "2\t2\t2\t4", "2\t2\t3\t4", "2\t2\t4\t4"]

    def run(mode, work, cfg, k, seed):
        assert (mode, k, seed) == ("gapclust", 5, 1009)
        assert io.mmread(work / "gap-input.mtx").shape == (6, 6)
        (work / "gap-versions.tsv").write_text("package\tversion\nGapClust\t0.1.0\n")
        (work / "gap-groups.tsv").write_text("\n".join(["group\tanchor\tmember\tskewness", *body])+"\n")

    monkeypatch.setattr(gapclust, "run_r", run)
    settings = {"gapclust_k": 200, "seed": 1009}
    body.append("3\t1\t99\t4")
    with pytest.raises(ValueError, match="Invalid native"):
        gapclust.nominate(ds, pool, settings, tmp_path, "v")
    assert len(pool.candidates[cid]["sources"]) == 1
    body.pop()
    assert gapclust.nominate(ds, pool, settings, tmp_path, "v")["n_groups"] == 2
    assert pool.candidates[cid]["sources"][1]["anchor"] == "a"
    assert {tuple(v["members"]) for v in pool.candidates.values()} == {("a", "c"), ("c", "d", "e")}
    body.clear()
    assert gapclust.nominate(ds, Pool(cells), settings, tmp_path, "v")["n_groups"] == 0


def test_multi_anchor_steps_and_uncertain_fallback():
    x = sparse.csr_matrix([[1, t, 0] for t in (.01, .02, .03, .04)] +
                          [[(i+1)*.004, 1, .1] for i in range(14)] + [[0, 0, 0]])
    ids = list(map(str, range(x.shape[0])))
    gap = GapBoundary(x, ids, list("abc"))
    card, states = gap.assess([0, 1, 2], [3, 13, 18], ["gap/origin", "gap/origin"])
    assert set(a["rank"] for a in card["anchors"]) == {4} and len(card["anchors"]) == 3
    assert card["flank_markers"] and card["nomination_refs"] == ["gap/origin"]
    assert states.tolist() == [1, 2, 0]
    assert gap.assess([0], [3])[1].tolist() == [0]
    uniform = GapBoundary(sparse.csr_matrix(np.ones((8, 2))), list("abcdefgh"), ["G", "H"])
    assert uniform.assess([0, 1, 2], [3])[0]["status"] == "no_stable_peak"
    groups = [dict(id="a", members=np.array([0, 1, 2])), dict(id="b", members=np.array([1, 2, 3])),
              dict(id="c", members=np.array([0, 4]))]
    assert exclusive_cores(groups, 5)["a"].size == 0  # a third claim also makes a core member disputed


def test_steps_only_break_undecided_geometry_ties():
    groups = [dict(id=i, members=np.arange(5), reliable=False) for i in ["A", "B"]]
    pair = dict(key="A/B", groups=("A", "B"), rows=np.arange(5), geometry=np.array([.5, .5, .5, .5, .95]),
                named=False, gap_states=[(2, 1), (1, 1), (2, 2), (0, 1), (2, 1)], gap_sides=[])
    owners, votes, _ = choose(list("abcde"), groups, [pair], {})
    assert list(owners.values()) == ["B", "A", "A", "A", "A"]
    assert votes[0]["counts"] == {"gap_boundary": 1, "stable_id_tie": 3, "geometry": 1}
    pair.update(named=True, unilateral=np.ones(5), patterns=["1/0"] * 5)
    owners, votes, _ = choose(list("abcde"), groups, [pair], {"A/B": dict(default="geometry")})
    assert set(owners.values()) == {"A"} and votes[0]["counts"] == {"biology": 5}


def test_groups_reach_annotation_review_freeze_and_replay(tmp_path, monkeypatch):
    cfg, snap, ann, _ = setup_input(tmp_path)
    cfg.update(routed_gap_evidence=True, routed_conflict_policy="multiple")
    manifest = read_json(snap / "manifest.json")
    manifest.pop("snapshot_hash")
    manifest.update(prepare={"gapclust": True}, stages={"gapclust": {"status": "ok", "n_groups": 2}})
    manifest["snapshot_hash"] = fingerprint(manifest)
    write_json(snap / "manifest.json", manifest)
    partition = dict(kind="partition", view="V_HVG", resolution=1., partition_id="P")
    native = dict(kind="gapclust", evidence_family=gapclust.FAMILY, size=2)
    with (snap / "initial.jsonl").open("a") as f:
        for cid, members, sources in [
            ("AB", "ab", [partition, dict(native, evidence_ref="gap/ab", native_group="1", anchor="a")]),
            ("BC", "bc", [dict(native, evidence_ref="gap/bc", native_group="2", anchor="b")]),
            ("EF", "ef", [partition]),
        ]:
            f.write(json.dumps(dict(id=cid, members=list(members), markers=[], sources=sources))+"\n")
    global_rows = list(panels(snap, manifest, dict(panel_mode="global", top_genes=10)))
    assert [r["candidate_id"] for r in global_rows] == ["AB", "BC", "EF"]
    assert all(0 < len(r["genes"]) <= 10 and all(m["effect"] > 0 for m in r["markers"]) for r in global_rows)
    assert global_rows[0]["partitions"] and global_rows[0]["gapclust_refs"] == ["gap/ab"]
    # An explicit legacy Seurat-DE configuration still uses its DE panel for EF.
    # The exact Seurat/GapClust match AB receives one global positive panel.
    (snap / "seurat").mkdir()
    (snap / "seurat/markers.tsv").write_text(
        "resolution\tgroup_id\tgene_id\tsymbol\tavg_log2FC\tp_val_adj\n1.0\tEF\tu\tU\t2\t0.001\n")
    legacy_view = dict(manifest, views=["V_HVG"], stages=dict(manifest["stages"], seurat_markers={"status": "ok"}))
    legacy = annotation._resolve(dict(annotation=dict(dual_backgrounds=False, model="model")))
    legacy_jobs, skipped = annotation._jobs(snap, legacy_view, legacy)
    legacy_rows = [g for j in legacy_jobs for g in j["groups"]]
    assert not skipped and sorted(g["candidate_id"] for g in legacy_rows) == ["AB", "BC", "EF"]
    assert next(g for g in legacy_rows if g["candidate_id"] == "EF")["genes"] == ["U"]
    assert all(g["background_type"] == "global" for g in legacy_rows if g["candidate_id"] != "EF")
    annotations = [dict(r, label="A", status="annotated", ontology_id="CL:1",
                        selection_history={"genes": r["genes"]}) for r in global_rows if r["candidate_id"] == "AB"]
    monkeypatch.setattr("rarecell.run.verify_annotation", lambda *a, **k: annotations)
    reviewed, previewed = [], []

    def reply(ctx, settings):
        phase = ctx["phase"]
        if phase == "seed_triage":
            reviewed.extend(c["candidate_id"] for c in ctx["seeds"])
            result = dict(action="route_seeds", reviews=[
                dict(candidate_id=c["candidate_id"], guide_label="A" if c["candidate_id"] == "AB" else "",
                     reliability="supported" if c["candidate_id"] == "AB" else "unknown",
                     membership_support="supported", reason="group membership assessed independently")
                for c in ctx["seeds"]])
        elif phase == "blind_name_search":
            assert "scopes" not in ctx and "annotations" not in ctx
            result = dict(action="freeze", rule=None, support=0, reason="defer blind search")
        elif phase == "seed_expansion":
            cid = ctx["seed_review"]["candidate_id"]
            result = dict(action="freeze", rule={"scope": "seed"} if cid in ("AB", "BC") else None,
                          proposed_label="A" if cid == "AB" else "unknown", reason="retain exact group", support=70,
                          label_reliability="supported" if cid == "AB" else "uncertain")
            if "pending_boundary" in ctx:
                previewed.append(cid)
                assert ctx["pending_boundary"]["response"]["nomination_refs"] == ["gap/"+cid.lower()]
        else:
            assert phase == "conflict_panel_nomination"
            result = {"labels": {"A": dict(canonical="A", panels=[["G"]])}}
        return json.dumps(result), {"api_calls": 1, "total_tokens": 10}

    monkeypatch.setattr(providers, "complete", reply)
    run = tmp_path / "run"
    assert discover(snap, run, tmp_path/"cache", cfg, annotations=ann, pause_after=2)["resumable"]
    output = resume(run)
    assert output["submitted"] and output["forced_choice"]["n_claimed"] == 3
    assert sorted(reviewed) == sorted(["AB", "BC", "EF", "a", "c", "d", "f"])
    assert sorted(previewed) == ["AB", "BC"]
    book = read_json(run / "forced_review_book.json")
    assert book["gap_method"] == "rna_gap_boundary/1"
    audit = read_json(run / output["forced_choice"]["artifact_ref"])
    assert audit["pair_votes"][0]["gap_cells"] == {"b": ["uncertain", "uncertain"]}
    assert {tuple(s["nomination_refs"]) for s in audit["pair_votes"][0]["gap_sides"]} == {("gap/ab",), ("gap/bc",)}
    dest = tmp_path/"replay"
    replay(run, snap, None, None, dest, cfg)
    assert read_json(dest/"artifacts/forced_choice.json")["pair_votes"] == audit["pair_votes"]
    assert (dest/"ambiguous_cells.tsv").read_text() == (run/"ambiguous_cells.tsv").read_text()
