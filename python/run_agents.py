"""
Run the LLM annotation step on every batch file, using the Claude API.

Usage:
  python python/run_agents.py --config path/to/config.yaml [options]

  --estimate      print the expected tokens and cost, and stop
  --batch         use the Message Batches API: half price, usually under an hour,
                  at most 24. Safe to interrupt; run it again to pick up the results
  --force         ask again even where there is already an answer
  --max-parallel  number of requests at once

Requires:
  pip install anthropic pyyaml
  An API key in ANTHROPIC_API_KEY (or the variable named in your config), or a
  Claude Console sign-in from `ant auth login`.

Reads  <out_dir>/batches_<study>/batch_NN.txt and agent_prompt.md
Writes <out_dir>/batches_<study>/batch_NN_results.tsv
       <out_dir>/batches_<study>/batch_NN_calls.jsonl   every request and raw reply
       <out_dir>/llm_answers_<study>.jsonl              one validated answer per gene

Replies are constrained to a JSON schema built from prompts/annotation_schema.yaml
and checked before anything is saved: every gene must be present once, and cited
PMIDs must be ones the model was shown. A results file is only written when its
batch is complete, so re-running the command does just the unfinished batches.

Answers are stored per gene and reused as long as the gene's text, the prompt,
the schema, the model and the effort are all unchanged. Adding genes to a list,
or changing the batch size, therefore only pays for what is new.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime
import hashlib
import json
import os
import re
import sys
import threading
import time
from pathlib import Path

import yaml

try:
    import anthropic
except ImportError:
    sys.exit("Missing dependency: pip install anthropic pyyaml")

SCHEMA_PATH = Path(__file__).resolve().parent.parent / "prompts" / "annotation_schema.yaml"
DEFAULT_MODEL = "claude-sonnet-5-5"
MAX_TOKENS = 64000
GENE_MARK = re.compile(r"^========== GENE: (.+) ==========$", re.M)
# USD per million tokens (input, output), November 2026. Batches cost half.
PRICES = {"claude-haiku-5-5": (0.10, 0.50), "claude-sonnet-5-5": (2, 10), "claude-opus-5-5": (4, 20)}
# Starting guesses for --estimate, replaced by this study's own figures once it has some
CHARS_PER_TOKEN, OUTPUT_TOKENS_PER_GENE = 3.3, 700
PMID_MARK = re.compile(r"^\[PMID (\d+)\]", re.M)


class BatchError(Exception):
    """A batch that could not be annotated."""


def load_fields(path: Path = SCHEMA_PATH) -> list[dict]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))["fields"]


def json_schema(fields: list[dict]) -> dict:
    kinds = {
        "text": lambda f: {"type": "string"},
        "list": lambda f: {"type": "array", "items": {"type": "string"}},
        "enum": lambda f: {"type": "string", "enum": f["values"]},
    }
    props = {"gene": {"type": "string"}}
    props.update({f["name"]: kinds[f["type"]](f) for f in fields})
    row = {"type": "object", "properties": props, "required": list(props),
           "additionalProperties": False}
    return {"type": "object", "properties": {"genes": {"type": "array", "items": row}},
            "required": ["genes"], "additionalProperties": False}


def split_bundle(text: str) -> dict[str, str]:
    """Split a batch file into {gene symbol: its text block}, in file order."""
    marks = list(GENE_MARK.finditer(text))
    ends = [m.start() for m in marks[1:]] + [len(text)]
    return {m.group(1): text[m.start():end] for m, end in zip(marks, ends)}


def cell(value) -> str:
    """One TSV cell: lists joined with '; ', no tabs or line breaks, NA if empty."""
    if isinstance(value, list):
        value = "; ".join(v for v in (str(x).strip() for x in value) if v and v != "NA")
    return re.sub(r"\s+", " ", str(value)).strip() or "NA"


def read_jsonl(path: Path) -> list[dict]:
    """
    Read one JSON object per line, skipping a last line cut short by an
    interruption. Splits on newlines only: str.splitlines() also breaks on
    characters such as U+2028, which occur inside real abstracts.
    """
    entries = []
    for line in path.read_text(encoding="utf-8").split("\n"):
        try:
            entries.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return entries


class Asker:
    """Everything that shapes an answer, besides the gene's own text."""

    def __init__(self, client, model: str, effort: str, prompt: str, fields: list[dict]):
        self.client, self.model, self.effort, self.prompt = client, model, effort, prompt
        self.schema = json_schema(fields)

    def key(self, gene_text: str) -> str:
        parts = [self.model, self.effort, self.prompt, json.dumps(self.schema), gene_text.strip()]
        return hashlib.sha256("\0".join(parts).encode("utf-8")).hexdigest()

    def params(self, bundle: dict[str, str]) -> dict:
        return {
            "model": self.model,
            "max_tokens": MAX_TOKENS,
            "system": [{"type": "text", "text": self.prompt, "cache_control": {"type": "ephemeral"}}],
            "output_config": {"effort": self.effort,
                              "format": {"type": "json_schema", "schema": self.schema}},
            "messages": [{"role": "user", "content": "".join(bundle.values())}],
        }

    def ask(self, bundle: dict[str, str], log: Path) -> tuple[list[dict] | None, str]:
        """One API call. Returns (rows, stop reason); rows is None if unusable."""
        with self.client.messages.stream(**self.params(bundle)) as stream:
            msg = stream.get_final_message()
        return self.read(msg, bundle, log)

    def read(self, msg, bundle: dict[str, str], log: Path, batched: bool = False):
        """Log exactly what was sent and what came back, then parse the reply."""
        text = "".join(b.text for b in msg.content if b.type == "text")
        use = msg.usage
        record = {
            "time": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
            "message_id": msg.id, "model": msg.model, "effort": self.effort, "batched": batched,
            "genes": list(bundle), "stop_reason": msg.stop_reason,
            "input_tokens": use.input_tokens + (use.cache_read_input_tokens or 0)
            + (use.cache_creation_input_tokens or 0),
            "output_tokens": use.output_tokens,
            "system_prompt": self.prompt, "user_text": "".join(bundle.values()), "reply": text,
        }
        with log.open("a", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(record, ensure_ascii=False) + "\n")
        if msg.stop_reason != "end_turn":
            return None, msg.stop_reason
        return json.loads(text)["genes"], msg.stop_reason


class Answers:
    """Validated answers on disk, one line per gene, found by Asker.key()."""

    def __init__(self, path: Path):
        self.path, self.lock, self.rows = path, threading.Lock(), {}
        if path.exists():
            self.rows = {entry["key"]: entry["row"] for entry in read_jsonl(path)}

    def add(self, asker: Asker, bundle: dict[str, str], rows: list[dict]) -> None:
        with self.lock, self.path.open("a", encoding="utf-8", newline="\n") as f:
            for gene, row in match_rows(rows, bundle).items():
                key = asker.key(bundle[gene])
                self.rows[key] = row
                f.write(json.dumps({"key": key, "row": row}, ensure_ascii=False) + "\n")

    def find(self, asker: Asker, bundle: dict[str, str]) -> dict[str, dict]:
        keys = {gene: asker.key(text) for gene, text in bundle.items()}
        return {gene: self.rows[k] for gene, k in keys.items() if k in self.rows}


def match_rows(rows: list[dict], bundle: dict[str, str]) -> dict[str, dict]:
    """First row for each requested gene. Rows for any other gene are ignored."""
    symbols = {g.upper(): g for g in bundle}
    done: dict[str, dict] = {}
    for row in rows:
        gene = row["gene"] if row["gene"] in bundle else symbols.get(row["gene"].strip().upper())
        if gene and gene not in done:
            done[gene] = {**row, "gene": gene}
    return done


def annotate(call, bundle: dict[str, str]) -> dict[str, dict]:
    """
    Annotate every gene in the bundle. Asks again for genes left out of a reply,
    and halves the bundle if a reply was cut off or refused, so one difficult
    gene cannot cost the rest of its batch.
    """
    rows, reason = call(bundle)
    done = match_rows(rows, bundle) if rows is not None else {}
    if not done:
        # Cut off, refused, or a reply naming none of the requested genes (seen:
        # a single row for a misspelt symbol). Asking again with the same genes
        # tends to repeat it, so ask about each half separately.
        if len(bundle) == 1:
            why = f"stop reason: {reason}" if rows is None else "reply named none of the requested genes"
            raise BatchError(f"{next(iter(bundle))}: no usable reply ({why})")
        items = list(bundle.items())
        half = len(items) // 2
        return {**annotate(call, dict(items[:half])), **annotate(call, dict(items[half:]))}

    missing = {g: t for g, t in bundle.items() if g not in done}
    if missing:
        done.update(annotate(call, missing))
    return done


def to_tsv(done: dict[str, dict], bundle: dict[str, str], fields: list[dict]) -> str:
    columns = ["gene"] + [f["name"] for f in fields]
    lines = ["\t".join(columns)]
    for gene, text in bundle.items():
        row = dict(done[gene])
        shown = set(PMID_MARK.findall(text))
        cited = [re.sub(r"\D", "", str(p)) for p in row.get("evidence_pmids", [])]
        row["evidence_pmids"] = [p for p in dict.fromkeys(cited) if p in shown]
        lines.append("\t".join(cell(row[c]) for c in columns))
    return "\n".join(lines) + "\n"


def log_path(batch: Path) -> Path:
    return batch.with_name(batch.stem + "_calls.jsonl")


def made_by_hand(batch: Path, bundle: dict[str, str]) -> bool:
    """A complete results file for a batch this script never worked on."""
    result = batch.with_name(batch.stem + "_results.tsv")
    if log_path(batch).exists() or not result.exists():
        return False
    lines = result.read_text(encoding="utf-8").splitlines()
    return {line.split("\t")[0] for line in lines[1:]} >= set(bundle)


def usage_so_far(batch_dir: Path) -> dict:
    """Totals over every logged call of this study, including superseded ones."""
    total = {"calls": 0, "genes": 0, "input_tokens": 0, "output_tokens": 0, "chars": 0}
    for log in batch_dir.rglob("batch_*_calls.jsonl"):
        for r in read_jsonl(log):
            total["calls"] += 1
            total["genes"] += len(r["genes"])
            total["input_tokens"] += r["input_tokens"]
            total["output_tokens"] += r["output_tokens"]
            total["chars"] += len(r["system_prompt"]) + len(r["user_text"])
    return total


def estimate(asker: Asker, jobs: list[dict[str, str]], past: dict) -> str:
    """Expected tokens and cost of sending these bundles, one request each."""
    genes = sum(len(b) for b in jobs)
    if not genes:
        return "Nothing to send: every gene already has an answer."
    per_token = past["chars"] / past["input_tokens"] if past["input_tokens"] else CHARS_PER_TOKEN
    per_gene = past["output_tokens"] / past["genes"] if past["genes"] else OUTPUT_TOKENS_PER_GENE
    chars = sum(len(asker.prompt) + sum(map(len, b.values())) for b in jobs)
    n_in, n_out = chars / per_token, genes * per_gene
    basis = f"measured over {past['calls']} earlier calls" if past["calls"] else "rough guess, no calls yet"
    lines = [f"To send: {genes} genes in {len(jobs)} requests",
             f"Expected tokens: {n_in:,.0f} in, {n_out:,.0f} out ({basis})"]
    if asker.model in PRICES:
        cost = (n_in * PRICES[asker.model][0] + n_out * PRICES[asker.model][1]) / 1e6
        lines.append(f"Expected cost with {asker.model}: ${cost:,.2f}, or ${cost / 2:,.2f} with --batch")
    else:
        lines.append(f"No price on file for {asker.model}")
    return "\n".join(lines)


def run_message_batch(asker: Asker, jobs: dict[Path, dict[str, str]], answers: Answers,
                      pending: Path, poll_seconds: float = 30) -> None:
    """
    Send the jobs as one Message Batch and store the answers. The batch ID is
    saved first, so an interrupted run collects the same batch instead of paying
    for another. Whatever does not come back is left for the normal run.
    """
    if pending.exists():
        state = json.loads(pending.read_text(encoding="utf-8"))
        print(f"Collecting message batch {state['id']} from an earlier run")
    else:
        sent = {path.stem: bundle for path, bundle in jobs.items()}
        batch = asker.client.messages.batches.create(requests=[
            {"custom_id": name, "params": asker.params(bundle)} for name, bundle in sent.items()])
        state = {"id": batch.id, "model": asker.model, "effort": asker.effort,
                 "prompt": asker.prompt, "schema": asker.schema, "sent": sent}
        pending.write_text(json.dumps(state, ensure_ascii=False), encoding="utf-8")
        print(f"Sent message batch {batch.id} ({len(sent)} requests). "
              "You can stop this command and run it again later.")

    while (status := asker.client.messages.batches.retrieve(state["id"])).processing_status != "ended":
        print(f"  waiting: {status.request_counts.processing} requests in progress", flush=True)
        time.sleep(poll_seconds)

    # Read replies against the settings they were sent with, not today's config
    origin = Asker(asker.client, state["model"], state["effort"], state["prompt"], [])
    origin.schema = state["schema"]
    unusable = []
    for item in asker.client.messages.batches.results(state["id"]):
        bundle = state["sent"][item.custom_id]
        rows, reason = None, item.result.type
        if item.result.type == "succeeded":
            log = pending.parent / f"{item.custom_id}_calls.jsonl"
            try:
                rows, reason = origin.read(item.result.message, bundle, log, batched=True)
            except json.JSONDecodeError:
                reason = "unreadable reply"
        if rows is None:
            unusable.append(f"{item.custom_id} ({reason})")
        else:
            answers.add(origin, bundle, rows)
    pending.unlink()
    if unusable:
        print("  No usable reply for " + ", ".join(sorted(unusable)) + "; asking again at the normal price")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--max-parallel", type=int, default=None)
    ap.add_argument("--estimate", action="store_true", help="Print expected tokens and cost, then stop")
    ap.add_argument("--batch", action="store_true", help="Use the half-price Message Batches API")
    ap.add_argument("--force", action="store_true", help="Ask again for genes that already have an answer")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    study, out_dir = cfg["study"]["name"], Path(cfg["study"]["out_dir"])
    batch_dir = out_dir / f"batches_{study}"
    prompt_path = batch_dir / "agent_prompt.md"
    if not prompt_path.exists():
        sys.exit(f"No prompt found at {prompt_path}. Run --step batches first.")
    paths = sorted(p for p in batch_dir.glob("batch_*.txt") if re.fullmatch(r"batch_\d+\.txt", p.name))
    if not paths:
        sys.exit(f"No batch files in {batch_dir}. Run --step batches first.")

    prov = cfg.get("agent_provider") or {}
    if prov.get("type", "claude") != "claude":
        sys.exit("agent_provider.type is not 'claude': annotate the batches by hand (see README)")
    key_env = prov.get("api_key_env", "ANTHROPIC_API_KEY")
    client = None
    if not args.estimate:
        if not os.environ.get(key_env) and key_env != "ANTHROPIC_API_KEY":
            sys.exit(f"Set {key_env} to your Anthropic API key")
        # With no key set, the client falls back to an `ant auth login` sign-in
        client = anthropic.Anthropic(api_key=os.environ.get(key_env) or None, max_retries=4)
    fields = load_fields()
    asker = Asker(client, prov.get("model", DEFAULT_MODEL), prov.get("effort", "medium"),
                  prompt_path.read_text(encoding="utf-8"), fields)
    parallel = args.max_parallel or int(prov.get("parallel", 8))

    answers = Answers(out_dir / f"llm_answers_{study}.jsonl")
    pending = batch_dir / "pending_message_batch.json"
    bundles = {p: split_bundle(p.read_text(encoding="utf-8")) for p in paths}
    if not args.force:
        by_hand = [p for p, bundle in bundles.items() if made_by_hand(p, bundle)]
        if by_hand:
            print(f"Leaving {len(by_hand)} batches with results made by hand (--force replaces them)")
        bundles = {p: b for p, b in bundles.items() if p not in by_hand}
    if args.force and not pending.exists():
        # Only forgotten for this run; the file keeps the earlier answers
        for bundle in bundles.values():
            for text in bundle.values():
                answers.rows.pop(asker.key(text), None)

    def unanswered() -> dict[Path, dict[str, str]]:
        left = {}
        for path, bundle in bundles.items():
            known = answers.find(asker, bundle)
            if len(known) < len(bundle):
                left[path] = {g: t for g, t in bundle.items() if g not in known}
        return left

    todo = unanswered()
    n_genes = sum(map(len, bundles.values()))
    print(f"{n_genes} genes, {n_genes - sum(map(len, todo.values()))} already answered")
    if args.estimate:
        print(estimate(asker, list(todo.values()), usage_so_far(batch_dir)))
        return
    before = usage_so_far(batch_dir)

    fatal = (anthropic.NotFoundError, anthropic.AuthenticationError, anthropic.PermissionDeniedError)
    if pending.exists() or (args.batch and todo):
        try:
            run_message_batch(asker, todo, answers, pending)
        except fatal as e:
            sys.exit(f"Claude API rejected the request: {e}")
        todo = unanswered()

    def run(path: Path, bundle: dict[str, str]) -> None:
        def call(part: dict[str, str]):
            rows, reason = asker.ask(part, log_path(path))
            if rows:
                answers.add(asker, part, rows)
            return rows, reason

        annotate(call, bundle)

    failed = {}
    if todo:
        print(f"Asking about {sum(map(len, todo.values()))} genes in {len(todo)} requests "
              f"({parallel} at once, model {asker.model})")
    with concurrent.futures.ThreadPoolExecutor(max_workers=parallel) as pool:
        futures = {pool.submit(run, path, bundle): path for path, bundle in todo.items()}
        for fut in concurrent.futures.as_completed(futures):
            path = futures[fut]
            try:
                fut.result()
                print(f"  [OK] {path.name}: {len(todo[path])} genes")
            except fatal as e:
                # Every request would fail the same way
                pool.shutdown(wait=False, cancel_futures=True)
                sys.exit(f"Claude API rejected the request: {e}")
            except (anthropic.APIError, BatchError, json.JSONDecodeError) as e:
                print(f"  [FAIL] {path.name}: {e}")
                failed[path.name] = str(e)

    for path, bundle in bundles.items():
        known = answers.find(asker, bundle)
        if len(known) == len(bundle):
            result = path.with_name(path.stem + "_results.tsv")
            part = result.with_suffix(".part")
            part.write_text(to_tsv(known, bundle, fields), encoding="utf-8", newline="\n")
            part.replace(result)
            log_path(path).touch()  # marks the results as ours, see made_by_hand()

    after = usage_so_far(batch_dir)
    print(f"\n{len(bundles) - len(failed)} / {len(bundles)} batches complete. Tokens used now: "
          f"{after['input_tokens'] - before['input_tokens']:,} in, "
          f"{after['output_tokens'] - before['output_tokens']:,} out.")
    if failed:
        sys.exit("Failed: " + ", ".join(sorted(failed)) + "\nRe-run the same command to retry only these.")


if __name__ == "__main__":
    main()
