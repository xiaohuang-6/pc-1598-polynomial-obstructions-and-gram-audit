"""Shared strict helpers for PC-1598 verification scripts."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def refuse_optimized_python() -> None:
    """Refuse -O / -OO / PYTHONOPTIMIZE so assertions can never be stripped."""
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "").strip() not in ("", "0"):
        sys.stderr.write(
            "ERROR: optimized Python (-O / PYTHONOPTIMIZE) is refused (exit 2).\n"
        )
        raise SystemExit(2)


def ensure_data_dir() -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    return DATA_DIR


def write_json_canonical(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def read_json(path: Path) -> object:
    return json.loads(path.read_text(encoding="utf-8"))


def arb_ctx(dps: int = 80):
    import flint

    flint.ctx.dps = dps
    return flint.ctx


def arb_str(x, digits: int = 25) -> str:
    return x.str(digits, radius=False)


def arb_mid_float(x) -> float:
    return float(x.mid())


def arb_abs_upper(x):
    """Certified upper bound on |x| for a flint.arb ball."""
    import flint

    return x.abs_upper()


def require_close_arb(val, target, tol_exp: int = -70, label: str = "") -> float:
    """Assert |val - target| <= 10**tol_exp strictly using Arb ball upper bound."""
    import flint

    diff = abs(val - target)
    ub = float(diff.upper())
    bound = 10.0 ** tol_exp
    if not (ub <= bound):
        raise AssertionError(
            f"Arb check failed [{label}]: upper bound {ub:.3e} > {bound:.3e}"
        )
    return ub
