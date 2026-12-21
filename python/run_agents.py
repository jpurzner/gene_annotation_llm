"""
Run the LLM annotation step on every batch file, using the Claude API.

Usage:
  python python/run_agents.py --config path/to/config.yaml [--max-parallel 8] [--force]

Requires:
  pip install anthropic pyyaml
  An API key in ANTHROPIC_API_KEY (or the variable named in your config), or a
  Claude Console sign-in from `ant auth login`.

Reads  <out_dir>/batches_<study>/batch_NN.txt and agent_prompt.md
Writes <out_dir>/batches_<study>/batch_NN_results.tsv

Replies are constrained to a JSON schema built from prompts/annotation_schema.yaml
and checked before anything is saved: every gene must be present once, and cited
PMIDs must be ones the model was shown. A results file is only written when its
batch is complete, so re-running the command does just the unfinished batches.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import re
import sys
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


def ask(client, model: str, effort: str, prompt: str, schema: dict,
        bundle: dict[str, str]) -> tuple[list[dict] | None, str, object]:
    """One API call. Returns (rows, stop_reason, usage); rows is None if unusable."""
    with client.messages.stream(
        model=model,
        max_tokens=MAX_TOKENS,
        system=[{"type": "text", "text": prompt, "cache_control": {"type": "ephemeral"}}],
        output_config={"effort": effort, "format": {"type": "json_schema", "schema": schema}},
        messages=[{"role": "user", "content": "".join(bundle.values())}],
    ) as stream:
        msg = stream.get_final_message()
    if msg.stop_reason != "end_turn":
        return None, msg.stop_reason, msg.usage
    text = "".join(b.text for b in msg.content if b.type == "text")
    return json.loads(text)["genes"], msg.stop_reason, msg.usage


def annotate(call, bundle: dict[str, str]) -> dict[str, dict]:
    """
    Annotate every gene in the bundle. Asks again for genes left out of a reply,
    and halves the bundle if a reply was cut off or refused, so one difficult
    gene cannot cost the rest of its batch.
    """
    rows, reason = call(bundle)
    if rows is None:
        if len(bundle) == 1:
            raise BatchError(f"{next(iter(bundle))}: no usable reply (stop reason: {reason})")
        items = list(bundle.items())
        half = len(items) // 2
        return {**annotate(call, dict(items[:half])), **annotate(call, dict(items[half:]))}

    symbols = {g.upper(): g for g in bundle}
    done: dict[str, dict] = {}
    for row in rows:
        gene = row["gene"] if row["gene"] in bundle else symbols.get(row["gene"].strip().upper())
        if gene and gene not in done:
            done[gene] = {**row, "gene": gene}
    missing = {g: t for g, t in bundle.items() if g not in done}
    if len(missing) == len(bundle):
        raise BatchError("reply contained none of the requested genes: " + ", ".join(list(missing)[:5]))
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


def is_complete(result: Path, bundle: dict[str, str]) -> bool:
    if not result.exists():
        return False
    lines = result.read_text(encoding="utf-8").splitlines()
    return {line.split("\t")[0] for line in lines[1:]} >= set(bundle)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--max-parallel", type=int, default=None)
    ap.add_argument("--force", action="store_true", help="Re-run batches that already have results")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    batch_dir = Path(cfg["study"]["out_dir"]) / f"batches_{cfg['study']['name']}"
    prompt_path = batch_dir / "agent_prompt.md"
    if not prompt_path.exists():
        sys.exit(f"No prompt found at {prompt_path}. Run --step batches first.")
    prompt = prompt_path.read_text(encoding="utf-8")

    prov = cfg.get("agent_provider") or {}
    if prov.get("type", "claude") != "claude":
        sys.exit("agent_provider.type is not 'claude': annotate the batches by hand (see README)")
    model = prov.get("model", DEFAULT_MODEL)
    effort = prov.get("effort", "medium")
    parallel = args.max_parallel or int(prov.get("parallel", 8))
    key_env = prov.get("api_key_env", "ANTHROPIC_API_KEY")
    if not os.environ.get(key_env) and key_env != "ANTHROPIC_API_KEY":
        sys.exit(f"Set {key_env} to your Anthropic API key")
    # With no key set, the client falls back to an `ant auth login` sign-in
    client = anthropic.Anthropic(api_key=os.environ.get(key_env) or None, max_retries=4)

    fields = load_fields()
    schema = json_schema(fields)
    todo = []
    batches = sorted(p for p in batch_dir.glob("batch_*.txt") if re.fullmatch(r"batch_\d+\.txt", p.name))
    if not batches:
        sys.exit(f"No batch files in {batch_dir}. Run --step batches first.")
    for path in batches:
        bundle = split_bundle(path.read_text(encoding="utf-8"))
        result = path.with_name(path.stem + "_results.tsv")
        if args.force or not is_complete(result, bundle):
            todo.append((path, bundle, result))
    print(f"{len(batches)} batches, {len(batches) - len(todo)} already done. "
          f"Running {len(todo)} with {parallel} workers (model {model})")

    def run(path: Path, bundle: dict[str, str], result: Path) -> tuple[int, int]:
        tokens = [0, 0]

        def call(part: dict[str, str]):
            rows, reason, usage = ask(client, model, effort, prompt, schema, part)
            tokens[0] += (usage.input_tokens + (usage.cache_read_input_tokens or 0)
                          + (usage.cache_creation_input_tokens or 0))
            tokens[1] += usage.output_tokens
            return rows, reason

        tsv = to_tsv(annotate(call, bundle), bundle, fields)
        part = result.with_suffix(".part")
        part.write_text(tsv, encoding="utf-8", newline="\n")
        part.replace(result)
        return tokens[0], tokens[1]

    failed, total_in, total_out = [], 0, 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=parallel) as pool:
        futures = {pool.submit(run, *job): job for job in todo}
        for fut in concurrent.futures.as_completed(futures):
            path, bundle, _ = futures[fut]
            try:
                n_in, n_out = fut.result()
            except (anthropic.NotFoundError, anthropic.AuthenticationError,
                    anthropic.PermissionDeniedError) as e:
                # Every batch would fail the same way
                pool.shutdown(wait=False, cancel_futures=True)
                sys.exit(f"Claude API rejected the request: {e}")
            except (anthropic.APIError, BatchError, json.JSONDecodeError) as e:
                print(f"  [FAIL] {path.name}: {e}")
                failed.append(path.name)
                continue
            total_in, total_out = total_in + n_in, total_out + n_out
            print(f"  [OK] {path.name}: {len(bundle)} genes")

    print(f"\n{len(todo) - len(failed)} / {len(todo)} succeeded. "
          f"Tokens: {total_in:,} in, {total_out:,} out.")
    if failed:
        sys.exit("Failed: " + ", ".join(sorted(failed)) + "\nRe-run the same command to retry only these.")


if __name__ == "__main__":
    main()
