#!/usr/bin/env python
"""
00c — Patch pmx for NumPy 2.x compatibility (idempotent).

`pmx.estimators.BAR.calc_dg` ends with `float(dg)` where `dg` is the shape-(1,)
array returned by `scipy.optimize.fmin`. NumPy 2 removed the implicit conversion
of size-1 non-0-d arrays to Python scalars, so BAR — the estimator we actually
want for non-equilibrium switching — raises

    TypeError: only 0-dimensional arrays can be converted to Python scalars

while CGI and JARZ complete normally, which makes the failure easy to miss.

`.local/` is gitignored, so this script records the fix in the repository instead
of leaving an untracked hand-edit in site-packages. Run it once after creating or
rebuilding the environment.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TARGET = (ROOT / ".local" / "alchemi_env" / "lib" / "python3.11"
          / "site-packages" / "pmx" / "estimators.py")

OLD = """        dg = fmin(func, x0=x0, args=(wf, wr), disp=0)

        return float(dg)"""
NEW = """        dg = fmin(func, x0=x0, args=(wf, wr), disp=0)

        # NumPy 2: fmin returns a shape-(1,) array, which float() no longer
        # accepts implicitly. Patched by scripts/00c_patch_pmx_numpy2.py.
        return float(np.asarray(dg).reshape(-1)[0])"""


def main() -> None:
    if not TARGET.exists():
        raise SystemExit(f"pmx not found at {TARGET}")
    text = TARGET.read_text()
    if NEW in text:
        print("already patched — nothing to do")
        return
    if OLD not in text:
        raise SystemExit(
            "expected code not found; pmx version differs — inspect "
            f"{TARGET}::BAR.calc_dg before patching"
        )
    TARGET.write_text(text.replace(OLD, NEW))
    print(f"patched {TARGET.relative_to(ROOT)}  (BAR.calc_dg NumPy 2 scalar conversion)")


if __name__ == "__main__":
    main()
