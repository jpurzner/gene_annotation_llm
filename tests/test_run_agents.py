"""Run from the repository root: python -m pytest tests"""

import json
import sys
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace as NS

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


def test_reply_naming_no_requested_gene_splits_the_batch():
    # Seen live: the reply was one row for "Klhl8a" when asked about Klhdc8a and 16 others.
    asked = []

    def call(part):
        asked.append(list(part))
        if "Atoh1" in part and len(part) > 1:
            return [row("Atoh8")], "end_turn"
        return [row(g) for g in part], "end_turn"

    assert set(ra.annotate(call, ra.split_bundle(BATCH))) == {"Atoh1", "H2-Q5", "Pax6"}
    assert asked[0] == ["Atoh1", "H2-Q5", "Pax6"] and ["Atoh1"] in asked
    with pytest.raises(ra.BatchError, match="none of the requested"):
        ra.annotate(lambda part: ([row("Atoh8")], "end_turn"), {"Atoh1": "text"})


def test_tsv_is_rectangular_and_cites_only_shown_papers():
    bundle = ra.split_bundle(BATCH)
    done = {g: row(g, molecular_action="a\tb\nc", evidence_pmids=["PMID 111", "999", "111"]) for g in bundle}
    lines = [line.split("\t") for line in ra.to_tsv(done, bundle, FIELDS).splitlines()]
    assert {len(line) for line in lines} == {len(FIELDS) + 1}
    pmids = lines[0].index("evidence_pmids")
    assert [line[pmids] for line in lines[1:]] == ["111", "NA", "NA"]
    assert lines[1][lines[0].index("molecular_action")] == "a b c"


def message(rows, stop_reason="end_turn"):
    return NS(id="m1", model="m", stop_reason=stop_reason,
              content=[NS(type="text", text=json.dumps({"genes": rows}))],
              usage=NS(input_tokens=100, output_tokens=20, cache_read_input_tokens=5,
                       cache_creation_input_tokens=None))


def asker(client=None, **changes):
    settings = {"model": "claude-sonnet-5-5", "effort": "medium", "prompt": "PROMPT", **changes}
    return ra.Asker(client, fields=FIELDS, **settings)


@pytest.mark.parametrize("stop_reason", ["end_turn", "max_tokens"])
def test_every_call_is_logged_with_its_text_and_raw_reply(tmp_path, stop_reason):
    # U+2028 is a line break to str.splitlines(), and occurs in real abstracts
    bundle = ra.split_bundle(BATCH.replace("Cites", "Cites\u2028\x85"))
    log = tmp_path / "batch_01_calls.jsonl"
    msg = message([row(g) for g in bundle], stop_reason)
    client = NS(messages=NS(stream=lambda **kw: nullcontext(NS(get_final_message=lambda: msg))))
    for _ in range(2):
        rows, _ = asker(client).ask(bundle, log)
        assert (rows is None) == (stop_reason != "end_turn")
    records = [json.loads(line) for line in log.read_text(encoding="utf-8").split("\n") if line]
    assert len(records) == 2
    assert records[0]["user_text"] == "".join(bundle.values())
    assert records[0]["system_prompt"] == "PROMPT"
    assert records[0]["reply"] == msg.content[0].text
    assert ra.usage_so_far(tmp_path)["input_tokens"] == 210


def test_answers_are_reused_only_while_nothing_that_shapes_them_changes(tmp_path):
    bundle, path = ra.split_bundle(BATCH), tmp_path / "answers.jsonl"
    ra.Answers(path).add(asker(), bundle, [row("Atoh1"), row("Pax6"), row("Invented")])
    with path.open("a", encoding="utf-8") as f:
        f.write('{"key": "cut off mid-li')
    answers = ra.Answers(path)
    assert set(answers.find(asker(), bundle)) == {"Atoh1", "Pax6"}
    regrouped = {"Pax6": bundle["Pax6"].strip() + "\n\n", "Atoh1": bundle["Atoh1"] + "new paper"}
    assert set(answers.find(asker(), regrouped)) == {"Pax6"}
    for change in ({"model": "x"}, {"effort": "low"}, {"prompt": "y"}):
        assert not answers.find(asker(**change), bundle)


def test_message_batch_resumes_and_leaves_failures_for_the_normal_run(tmp_path):
    bundle = ra.split_bundle(BATCH)
    first, second = {"Atoh1": bundle["Atoh1"]}, {"Pax6": bundle["Pax6"]}
    created = []

    class Batches:
        interrupted = True

        def create(self, requests):
            created.append(requests)
            return NS(id="b1")

        def retrieve(self, batch_id):
            if Batches.interrupted:
                raise KeyboardInterrupt
            return NS(processing_status="ended")

        def results(self, batch_id):
            yield NS(custom_id="batch_02", result=NS(type="errored"))
            yield NS(custom_id="batch_01", result=NS(type="succeeded", message=message([row("Atoh1")])))

    client = NS(messages=NS(batches=Batches()))
    jobs = {tmp_path / "batch_01.txt": first, tmp_path / "batch_02.txt": second}
    answers, pending = ra.Answers(tmp_path / "answers.jsonl"), tmp_path / "pending.json"
    with pytest.raises(KeyboardInterrupt):
        ra.run_message_batch(asker(client), jobs, answers, pending)
    Batches.interrupted = False
    ra.run_message_batch(asker(client), jobs, answers, pending)
    assert len(created) == 1 and not pending.exists()
    assert set(answers.find(asker(client), bundle)) == {"Atoh1"}


def test_estimate_uses_measured_figures_when_there_are_any():
    jobs = [{"A": "x" * 1000}]
    none = {"calls": 0, "genes": 0, "input_tokens": 0, "output_tokens": 0, "chars": 0}
    assert "rough guess" in ra.estimate(asker(), jobs, none)
    past = {"calls": 2, "genes": 10, "input_tokens": 100, "output_tokens": 5000, "chars": 200}
    assert "503 in, 500 out (measured over 2 earlier calls)" in ra.estimate(asker(), jobs, past)
    assert "Nothing to send" in ra.estimate(asker(), [], none)


def test_results_made_by_hand_are_recognised(tmp_path):
    bundle, batch = ra.split_bundle(BATCH), tmp_path / "batch_01.txt"
    result = tmp_path / "batch_01_results.tsv"
    result.write_text("gene\nAtoh1\tx\n", encoding="utf-8")
    assert not ra.made_by_hand(batch, bundle)
    result.write_text(ra.to_tsv({g: row(g) for g in bundle}, bundle, FIELDS), encoding="utf-8")
    assert ra.made_by_hand(batch, bundle)
    ra.log_path(batch).touch()
    assert not ra.made_by_hand(batch, bundle)
