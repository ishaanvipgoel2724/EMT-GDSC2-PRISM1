"""Compare with frozen December 25 results. A failed check never updates expectations."""

from pathlib import Path
import argparse, json, hashlib
import pandas as pd
import numpy as np


def fingerprint(frame, keys, columns):
    a = frame.sort_values(keys).reset_index(drop=True)[keys + columns].copy()
    for c in columns:
        if pd.api.types.is_numeric_dtype(a[c]):
            if not np.isfinite(a[c]).all():
                raise ValueError(c)
            a[c] = a[c].map(lambda n: format(n, ".7g"))
    return hashlib.sha256(
        a.to_csv(index=False, lineterminator="\n").encode()
    ).hexdigest()


def check(run, expect, archive=None):
    t = run / "tables"
    s = json.loads((run / "summary.json").read_text())
    for key, value in expect["summary"].items():
        if key == "mode":
            continue
        if isinstance(value, float):
            np.testing.assert_allclose(s[key], value, rtol=1e-7, atol=1e-18)
        elif s[key] != value:
            raise ValueError(key)
    for name, (keys, cols, h) in expect["frames"].items():
        if name.startswith("01_marker") and s["mode"] == "scores":
            continue
        df = pd.read_csv(t / name)
        if fingerprint(df, keys, cols) != h:
            raise ValueError("Investigate rounded values in " + name)
        if archive and not name.startswith("prism"):
            old = pd.read_csv(archive / name)
            pd.testing.assert_frame_equal(
                old.sort_values(keys).reset_index(drop=True),
                df.sort_values(keys).reset_index(drop=True),
                check_dtype=False,
                atol=1e-10,
                rtol=1e-9,
            )
    if s["mode"] == "raw":
        flags = pd.read_csv(t / "profile_selection.csv")
        if len(flags) != 1775 or flags.selected_default.sum() != 1719:
            raise ValueError("Default profiles")
    print("PASS", s["mode"], run)
    (run / "verification.txt").write_text("PASS " + s["mode"] + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    check(
        args.run,
        json.loads(Path(__file__).with_name("expected.json").read_text()),
        args.archive,
    )
