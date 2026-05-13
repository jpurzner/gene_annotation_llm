"""
Run the LLM agent step against all batch text files in parallel.

Usage:
  python python/run_agents.py --config path/to/config.yaml [--max-parallel 8] [--retry-failed]

Requires:
  pip install anthropic pyyaml
  export ANTHROPIC_API_KEY=<your key>     (or whatever your config says)

Reads:
  <out_dir>/batches_<study>/batch_NN.txt
  <out_dir>/batches_<study>/agent_prompt.md

Writes:
  <out_dir>/batches_<study>/batch_NN_results.tsv
"""

from __future__ import annotations
import argparse
import concurrent.futures
import os
import sys
import time
from pathlib import Path

import yaml

try:
    from anthropic import Anthropic
except ImportError:
    print("Missing dependency: pip install anthropic pyyaml", file=sys.stderr)
    sys.exit(1)


def run_batch(client: Anthropic, model: str, prompt: str, batch_path: Path,
              out_path: Path, max_retries: int = 2) -> tuple[str, bool, str]:
    """Send one batch to Claude and write the TSV reply."""
    batch_text = batch_path.read_text(encoding="utf-8")
    user_msg = (
        prompt
        + "\n\n## Input batch\n\n"
        + batch_text
        + "\n\n## Output\n\n"
          "Reply with ONLY the TSV — header row plus one row per gene. "
          "No preamble, no markdown code fences, no commentary."
    )

    for attempt in range(max_retries + 1):
        try:
            msg = client.messages.create(
                model=model,
                max_tokens=8000,
                messages=[{"role": "user", "content": user_msg}],
            )
            text = "".join(
                block.text for block in msg.content if hasattr(block, "text")
            )
            # Strip code fences if the model added them
            text = text.strip()
            for fence in ("```tsv", "```TSV", "```"):
                if text.startswith(fence):
                    text = text[len(fence):].lstrip("\n")
            if text.endswith("```"):
                text = text[: -3].rstrip()
            out_path.write_text(text, encoding="utf-8")
            return (batch_path.name, True, f"ok ({len(text.splitlines())} lines)")
        except Exception as e:
            if attempt < max_retries:
                time.sleep(5 * (attempt + 1))
            else:
                return (batch_path.name, False, str(e))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--max-parallel", type=int, default=None)
    ap.add_argument("--retry-failed", action="store_true",
                    help="Only re-run batches whose result file is missing or empty")
    args = ap.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    study = cfg["study"]["name"]
    out_dir = Path(cfg["study"]["out_dir"])
    batch_dir = out_dir / f"batches_{study}"

    prompt_path = batch_dir / "agent_prompt.md"
    if not prompt_path.exists():
        sys.exit(f"No prompt found at {prompt_path}. Run prepare_batches first.")
    prompt = prompt_path.read_text(encoding="utf-8")

    prov = cfg.get("agent_provider", {})
    if prov.get("type", "claude") != "claude":
        sys.exit(f"Only 'claude' provider implemented; got {prov.get('type')}")
    model = prov.get("model", "claude-sonnet-4-7-20251015")
    parallel = args.max_parallel or int(prov.get("parallel", 8))
    key_env = prov.get("api_key_env", "ANTHROPIC_API_KEY")
    if not os.environ.get(key_env):
        sys.exit(f"Set {key_env} env var to your Anthropic API key")
    client = Anthropic(api_key=os.environ[key_env])

    batches = sorted(batch_dir.glob("batch_*.txt"))
    if args.retry_failed:
        batches = [
            b for b in batches
            if not (b.parent / b.name.replace(".txt", "_results.tsv")).exists()
            or (b.parent / b.name.replace(".txt", "_results.tsv")).stat().st_size < 100
        ]

    print(f"Running {len(batches)} batches with {parallel} parallel workers (model {model})")
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=parallel) as pool:
        futs = {
            pool.submit(
                run_batch, client, model, prompt, b,
                b.parent / b.name.replace(".txt", "_results.tsv"),
            ): b
            for b in batches
        }
        for fut in concurrent.futures.as_completed(futs):
            name, ok, msg = fut.result()
            status = "OK" if ok else "FAIL"
            print(f"  [{status}] {name}: {msg}")
            if not ok:
                failed.append(name)

    print(f"\nDone. {len(batches) - len(failed)} / {len(batches)} succeeded.")
    if failed:
        print("Failed:", ", ".join(failed))
        print("Re-run with --retry-failed to retry only these.")


if __name__ == "__main__":
    main()
