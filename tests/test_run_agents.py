"""Run from the repository root: python -m pytest tests"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
import run_agents as ra

FIELDS = ra.load_fields()
BATCH = """# Batch 1 / 1 - 3 genes

========== GENE: Atoh1 ==========
--- Papers (1) ---
[PMID 111] A title (2020)
Cites [PMID 999] mid-line.
---

========== GENE: H2-Q5 ==========
text

========== GENE: Pax6 ==========
text
"""


def row(gene, **values):
    base = {f["name"]: [] if f["type"] == "list" else f.get("values", ["x"])[0] for f in FIELDS}
    return {"gene": gene, **base, **values}


def test_split_bundle():
    bundle = ra.split_bundle(BATCH)
    assert list(bundle) == ["Atoh1", "H2-Q5", "Pax6"]
    assert "111" in bundle["Atoh1"] and "H2-Q5" not in bundle["Atoh1"]


def test_schema_is_closed_and_complete():
    item = ra.json_schema(FIELDS)["properties"]["genes"]["items"]
    assert item["additionalProperties"] is False
    assert item["required"] == ["gene"] + [f["name"] for f in FIELDS]


def test_missing_genes_are_asked_for_again():
    asked = []

    def call(part):
        asked.append(list(part))
        return [row(g.lower()) for g in list(part)[:2]] + [row("Invented")], "end_turn"

    done = ra.annotate(call, ra.split_bundle(BATCH))
    assert set(done) == {"Atoh1", "H2-Q5", "Pax6"}
    assert asked == [["Atoh1", "H2-Q5", "Pax6"], ["Pax6"]]


@pytest.mark.parametrize("reason", ["max_tokens", "refusal"])
def test_unusable_replies_split_the_batch(reason):
    def call(part):
        return (None, reason) if len(part) > 1 else ([row(g) for g in part], "end_turn")

    assert len(ra.annotate(call, ra.split_bundle(BATCH))) == 3
    with pytest.raises(ra.BatchError, match=reason):
        ra.annotate(lambda part: (None, reason), {"Atoh1": "text"})


def test_tsv_is_rectangular_and_cites_only_shown_papers():
    bundle = ra.split_bundle(BATCH)
    done = {g: row(g, molecular_action="a\tb\nc", evidence_pmids=["PMID 111", "999", "111"]) for g in bundle}
    lines = [line.split("\t") for line in ra.to_tsv(done, bundle, FIELDS).splitlines()]
    assert {len(line) for line in lines} == {len(FIELDS) + 1}
    pmids = lines[0].index("evidence_pmids")
    assert [line[pmids] for line in lines[1:]] == ["111", "NA", "NA"]
    assert lines[1][lines[0].index("molecular_action")] == "a b c"


def test_incomplete_results_are_not_treated_as_done(tmp_path):
    bundle = ra.split_bundle(BATCH)
    result = tmp_path / "r.tsv"
    assert not ra.is_complete(result, bundle)
    result.write_text("gene\nAtoh1\tx\n", encoding="utf-8")
    assert not ra.is_complete(result, bundle)
    result.write_text(ra.to_tsv({g: row(g) for g in bundle}, bundle, FIELDS), encoding="utf-8")
    assert ra.is_complete(result, bundle)
