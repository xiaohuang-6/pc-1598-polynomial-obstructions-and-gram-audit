"""Hygiene, leak, bytecode, redistributed-file, and Markdown math validator."""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import List

from common import ROOT, refuse_optimized_python

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"/global/cfs/",
    r"answer_keys/",
    r"sk-[A-Za-z0-9]{20,}",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"xhuang6@",
]

FORBIDDEN_EXTS = {".pdf", ".tex", ".aux", ".bbl", ".blg"}

REQUIRED_18_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]


def check_math_balanced(text: str, label: str) -> List[str]:
    errs: List[str] = []
    # Remove fenced code blocks before checking $ / $$
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    # Remove inline code spans
    cleaned = re.sub(r"`[^`]*`", "", cleaned)
    # Remove escaped \$
    cleaned = cleaned.replace(r"\$", "")
    dd_count = cleaned.count("$$")
    if dd_count % 2 != 0:
        errs.append(f"{label}: unbalanced $$ count ({dd_count})")
    no_dd = cleaned.replace("$$", "")
    sd_count = no_dd.count("$")
    if sd_count % 2 != 0:
        errs.append(f"{label}: unbalanced $ count ({sd_count})")
    if re.search(r"^\s*>\s*```math", text, flags=re.M):
        errs.append(f"{label}: forbidden '> ```math' block")
    return errs


def check_markdown_file(path: Path, is_issue: bool = False, ref_json: str | None = None) -> List[str]:
    text = path.read_text(encoding="utf-8")
    errs = check_math_balanced(text, str(path))
    for pat in LEAK_PATTERNS:
        if re.search(pat, text):
            errs.append(f"{path}: leak hit pattern {pat}")
    if is_issue:
        headers = re.findall(r"^### .*$", text, flags=re.M)
        if headers != REQUIRED_18_HEADERS:
            errs.append(f"{path}: expected exact 18 headers, got {len(headers)}: {headers}")
        if re.search(r"^#### ", text, flags=re.M):
            errs.append(f"{path}: forbidden nested #### header")
        # Check no nested ### inside fenced code blocks or blockquotes
        if re.search(r"^\s*>\s*###", text, flags=re.M):
            errs.append(f"{path}: forbidden nested > ### header")
        if ref_json is not None:
            ref_body = json.loads(Path(ref_json).read_text(encoding="utf-8"))["body"]
            # Check byte-exact Contributors, Confirmation, Credit consent blocks
            for sec in ("### Contributors", "### Confirmation", "### Credit consent"):
                r_idx = ref_body.index(sec)
                if sec == "### Contributors":
                    r_end = ref_body.index("### Notes", r_idx)
                    t_end = text.index("### Notes", text.index(sec))
                elif sec == "### Confirmation":
                    r_end = ref_body.index("### Credit consent", r_idx)
                    t_end = text.index("### Credit consent", text.index(sec))
                else:
                    r_end = len(ref_body)
                    t_end = len(text)
                r_blk = ref_body[r_idx:r_end]
                t_blk = text[text.index(sec):t_end]
                if r_blk != t_blk:
                    errs.append(f"{path}: {sec} block not byte-exact vs ref")
    return errs


def check_repo() -> List[str]:
    errs: List[str] = []
    pyc_count = 0
    leak_hits = 0
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT)
        if ".git" in rel.parts:
            continue
        if p.suffix in (".pyc", ".pyo") or "__pycache__" in rel.parts:
            pyc_count += 1
        if not p.is_file():
            continue
        if p.suffix.lower() in FORBIDDEN_EXTS:
            errs.append(f"forbidden redistributed file type: {rel}")
        # Skip self-regex pattern list when scanning for leaks
        if rel.as_posix() == "scripts/check_hygiene.py":
            continue
        if p.suffix.lower() in {".md", ".py", ".cpp", ".sh", ".json", ".jsonl", ".txt", ""}:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for pat in LEAK_PATTERNS:
                if re.search(pat, txt):
                    errs.append(f"LEAK in {rel}: matches {pat}")
                    leak_hits += 1
            if p.suffix.lower() == ".md":
                errs.extend(check_math_balanced(txt, rel.as_posix()))
    # Verify audit_report.json has zero hardcoded verified/confirmed booleans
    aud_path = ROOT / "data" / "audit_report.json"
    if aud_path.exists():
        aud = json.loads(aud_path.read_text(encoding="utf-8"))
        for e in aud.get("checked_by_calculation", []):
            for banned in ("verified", "confirmed"):
                if banned in e:
                    errs.append(f"banned key '{banned}' in audit entry {e.get('id')}")
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    if pyc_count != 0:
        errs.append(f"PYC_COUNT={pyc_count} != 0")
    return errs


def main() -> None:
    refuse_optimized_python()
    ap = argparse.ArgumentParser()
    ap.add_argument("--markdown", type=str, default=None)
    ap.add_argument("--issue", action="store_true")
    ap.add_argument("--ref-json", type=str, default=None)
    args = ap.parse_args()
    if args.markdown:
        errs = check_markdown_file(Path(args.markdown), is_issue=args.issue, ref_json=args.ref_json)
    else:
        errs = check_repo()
    if errs:
        for e in errs:
            print("HYGIENE_ERROR:", e, file=sys.stderr)
        raise SystemExit(1)
    print("HYGIENE OK")


if __name__ == "__main__":
    main()
