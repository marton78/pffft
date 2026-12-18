"""Read the CSV that bench_fft writes, aggregate over trials, format tables."""
from __future__ import annotations

import math
import re
import statistics
from pathlib import Path

# The sizes of bench_fft --tune: bytes, with k or m for KiB or MiB, or never.
KIB, MIB = 1 << 10, 1 << 20
NEVER = (1 << 64) - 1  # a threshold that no array reaches

INTS = ("n", "trial", "pairs", "batches", "clean")
FLOATS = ("ns", "ns_median", "cycles", "cycles_median", "instructions", "mflops", "ghz", "clock")
UNITS = {"cycles": "CPU cycles per transform", "ns": "nanoseconds per transform", "mflops": "MFLOPS"}


def extract_csv(text: str) -> str:
    """The lines between #BEGIN-CSV and #END-CSV of console output, which may
    mix in other lines (and carriage returns, from device consoles). Raises
    ValueError if the block is missing or unfinished."""
    lines = [line.rstrip("\r") for line in text.splitlines()]
    try:
        begin = lines.index("#BEGIN-CSV")
        end = lines.index("#END-CSV", begin)
    except ValueError:
        raise ValueError("no complete #BEGIN-CSV ... #END-CSV block in the output") from None
    return "\n".join(lines[begin + 1:end]) + "\n"


def read_csv(source):
    """Read bench_fft CSV from a file (a Path, or a str without line breaks)
    or from text; text may be console output with the CSV between #BEGIN-CSV
    and #END-CSV. Returns (meta, rows): meta maps the header's keys to their
    values (strings); each row is a dict with numbers converted and None for
    empty fields. simd is the SIMD variant the row's setups ran (None for
    engines other than pffft, and in files from before the column)."""
    text = Path(source).read_text() if isinstance(source, Path) or "\n" not in source else source
    if "#BEGIN-CSV" in text:
        text = extract_csv(text)
    meta, rows, columns = {}, [], None
    for number, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if line.startswith("# pffft-bench "):
            if line != "# pffft-bench 1":
                raise ValueError(f"line {number}: unknown format '{line}'")
            meta["format"] = "1"
        elif line.startswith("#"):
            key, sep, value = line[1:].partition(":")
            if sep:
                meta[key.strip()] = value.strip()
        elif line and columns is None:
            columns = line.split(",")
            if "format" not in meta or columns[0] != "engine":
                raise ValueError(f"line {number}: not a pffft-bench CSV")
        elif line:
            fields = line.split(",")
            if len(fields) != len(columns):
                raise ValueError(f"line {number}: {len(fields)} fields, expected {len(columns)}")
            row = dict(zip(columns, fields))
            for key in INTS:
                row[key] = int(row[key])
            for key in FLOATS:  # ghz and clock are missing from older files
                row[key] = float(row[key]) if row.get(key) else None
            for key in columns:  # bench_fft --events: hardware events per transform
                if key.startswith("ev:"):
                    row[key] = float(row[key]) if row[key] else None
            row["simd"] = row.get("simd") or None
            rows.append(row)
    if columns is None:
        raise ValueError("no pffft-bench CSV found")
    return meta, rows


def write_csv(path: Path, meta, rows) -> None:
    """Write meta and rows as read_csv returns them, as a pffft-bench CSV.
    The columns are those of every row (rows read from files of other
    versions of bench_fft can differ), empty where a row has none."""
    def cell(v):
        return "" if v is None else str(v)
    lines = ["# pffft-bench 1"] + [f"# {k}: {v}" for k, v in meta.items() if k != "format"]
    columns = list(dict.fromkeys(c for r in rows for c in r)) if rows else ["engine"]
    lines.append(",".join(columns))
    lines += [",".join(cell(r.get(c)) for c in columns) for r in rows]
    Path(path).write_text("\n".join(lines) + "\n")


INT_MAX = 2**31 - 1


def tune_variant(spec: str):
    """The SIMD variant a tuning SPEC (bench_fft --tune LABEL=SPEC) forces:
    K of its last variant=K, as bench_fft takes the last value, or None if it
    sets none. Raises ValueError if K is not a variant number (decimal, 0
    the default, up to INT_MAX)."""
    k = None
    for item in spec.split(","):
        key, _, value = item.partition("=")
        if key == "variant":
            if not re.fullmatch(r"[0-9]+", value) or int(value) > INT_MAX:
                raise ValueError(f"bad value for variant in '{spec}': a variant number (0 the default, 1, 2, ...)")
            k = int(value)
    return k


def tune_label(engine: str) -> str:
    """The label of an engine's pffft in --tune and in the header's tune and
    simd lines: LABEL for pffft@LABEL and pffft-ip@, -nw@, -un@, -cv@LABEL, pffft for the built-in
    pffft engines (pffft, pffft-ip, pffft-un). In the CSV of bench_fft --accuracy the
    engine is the label."""
    for prefix in ("pffft@", "pffft-ip@", "pffft-nw@", "pffft-un@", "pffft-cv@"):
        if engine.startswith(prefix):
            return engine[len(prefix):]
    return "pffft" if engine.startswith("pffft") else engine


def simd_variants(meta, label: str, prec: str):
    """The SIMD variants of the pffft of label in precision prec, from the
    header line '# simd LABEL PREC: 1=SSE1 2=SSE1/x86_64_v3; default=SSE1/x86_64_v3':
    ({K: name}, the name its untuned setups run on this CPU). A library
    without variants ('# simd LABEL PREC: NEON (no variants)') gives ({},
    NEON); None if the header has no such line (files from before them)."""
    line = meta.get(f"simd {label} {prec}")
    if not line:
        return None
    if line.endswith(" (no variants)"):
        return {}, line.removesuffix(" (no variants)")
    names, _, default = line.partition(";")
    variants = {}
    for item in names.split():
        k, _, name = item.partition("=")
        if k.isdigit() and name:
            variants[int(k)] = name
    return variants, default.strip().removeprefix("default=")


def simd_summary(meta, rows, tunes=None, engines=(), revisions=None):
    """What SIMD variant each pffft ran, from the simd column of the rows:
    lines 'pffft@LABEL f32 SSE1/x86_64_v3, f64 AVX/x86_64_v3' (with '(variant=K)' where
    the tuning forced variant K), one per engine, or one per revision
    LABEL+PAD whose pads all ran the same; and warnings: an engine forced
    to variant=K >= 1 ran another variant than K (or the header or its rows do
    not say which one), one engine ran more than one variant in one
    precision, or the pads of one revision ran different ones. tunes maps a label to its tuning SPEC, by default the
    header's '# tune LABEL: SPEC' lines. revisions maps each engine
    pffft@LABEL+PAD of a run of compare_many.py --pads to its revision
    pffft@LABEL; without it every engine is its own revision. The engines
    come in the order of engines, then the others by name; engines without the column (files
    from before it, engines other than pffft) give nothing. Returns
    (lines, warnings)."""
    if tunes is None:
        tunes = {k[len("tune "):]: v for k, v in meta.items() if k.startswith("tune ")}
    ran = {}  # engine -> prec -> the variants its rows ran
    for r in rows:
        if r.get("simd"):
            ran.setdefault(r["engine"], {}).setdefault(r["prec"], set()).add(r["simd"])
    groups, warnings = {}, []
    for engine, prec in dict.fromkeys((r["engine"], r["prec"]) for r in rows if not r.get("simd")):
        try:
            k = tune_variant(tunes.get(tune_label(engine), ""))
        except ValueError:
            continue  # bench_fft refuses such a SPEC; warned below where the column is there
        if k:
            warnings.append(f"{engine} {prec}: variant={k}, but its rows do not say which variant ran")
    for engine in [e for e in engines if e in ran] + sorted(e for e in ran if e not in engines):
        label, precs = tune_label(engine), ran[engine]
        try:
            k = tune_variant(tunes.get(label, ""))
        except ValueError as e:
            warnings.append(f"{engine}: {e}")
            k = None
        for prec in sorted(precs):
            names = " and ".join(sorted(precs[prec]))
            if len(precs[prec]) > 1:
                warnings.append(f"{engine} {prec} ran more than one SIMD variant: {names}")
            if k:
                variants = simd_variants(meta, label, prec)
                want = variants[0].get(k) if variants else None
                if want is None:
                    warnings.append(f"{engine} {prec}: variant={k}, but the header does not name variant {k}, "
                                    "so what ran cannot be checked")
                elif precs[prec] != {want.replace(",", ";")}:  # bench_fft writes ',' in a field as ';'
                    warnings.append(f"{engine} {prec}: variant={k} is {want}, but its setups ran {names}")
        text = ", ".join(f"{prec} {' and '.join(sorted(precs[prec]))}" for prec in sorted(precs))
        revision = (revisions or {}).get(engine, engine)  # pffft@LABEL of pffft@LABEL+PAD (or +ORDER) of compare_many.py --pads (--orders)
        groups.setdefault(revision, []).append((engine, text + (f" (variant={k})" if k else "")))
    lines = []
    for key, members in groups.items():
        texts = {text for _, text in members}
        if len(members) > 1 and len(texts) == 1:
            lines.append(f"{key} ({len(members)} layouts) {texts.pop()}")
        else:
            lines += [f"{engine} {text}" for engine, text in members]
            if len(members) > 1:
                warnings.append(f"{key}: the layouts (pads or orders) ran different SIMD variants")
    return lines, warnings


def parse_size(text: str) -> int:
    """A size as bench_fft --tune takes it (4096, 24k, 8m, never), in bytes."""
    if text == "never":
        return NEVER
    m = re.fullmatch(r"(\d+)([kKmM]?)", text)
    if not m:
        raise ValueError(f"not a size: {text!r}")
    return int(m.group(1)) << {"": 0, "k": 10, "K": 10, "m": 20, "M": 20}[m.group(2)]


def format_size(v: int) -> str:
    """The shortest spelling of v bytes for bench_fft --tune: never, 8m, 24k, 4096."""
    if v == NEVER:
        return "never"
    if v and v % MIB == 0:
        return f"{v // MIB}m"
    if v and v % KIB == 0:
        return f"{v // KIB}k"
    return str(v)


def simd_report(meta, rows, tunes=None, engines=(), revisions=None) -> list:
    """The lines of simd_summary, then its warnings, each as "WARNING: ..."."""
    lines, warnings = simd_summary(meta, rows, tunes, engines, revisions)
    return lines + [f"WARNING: {w}" for w in warnings]


def geomean_pct(ratios) -> float:
    """The geometric mean of ratios as a gain in percent (1.02: +2.0); nan for none."""
    return (math.exp(sum(map(math.log, ratios)) / len(ratios)) - 1) * 100 if ratios else float("nan")


def by_case(rows, field):
    """{(engine, prec, xform, n): [value of each trial]}, in the order of the
    rows; trials without the value are left out."""
    cases = {}
    for r in rows:
        if r[field] is not None:
            cases.setdefault((r["engine"], r["prec"], r["xform"], r["n"]), []).append(r[field])
    return cases


def summary(values):
    """(median, min, max)"""
    return statistics.median(values), min(values), max(values)


def fmt(x) -> str:
    return "-" if x is None else f"{x:.2f}" if abs(x) < 100 else f"{x:.1f}"


def is_pow2(n: int) -> bool:
    return n & (n - 1) == 0


def table(title: str, header, rows) -> str:
    """Right-aligned columns under a title line."""
    widths = [max(len(str(r[i])) for r in [header, *rows]) for i in range(len(header))]
    lines = [title] + ["  ".join(str(c).rjust(w) for c, w in zip(r, widths)) for r in [header, *rows]]
    return "\n".join(lines) + "\n"


def engine_tables(rows, field: str) -> str:
    """One table per (precision, transform kind): a row per size, a column per
    engine, the median over trials; non-powers of two marked with '*'."""
    cases = by_case(rows, field)
    engines = list(dict.fromkeys(r["engine"] for r in rows))
    blocks, starred = [], False
    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        sizes = sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)})
        cols = [e for e in engines if any((e, prec, xform, n) in cases for n in sizes)]
        if not cols:
            continue
        trials = max(len(v) for k, v in cases.items() if k[1:3] == (prec, xform))
        title = f"{prec} {xform}: {UNITS[field]}, fastest batch"
        title += f", median of {trials} trials" if trials > 1 else ""
        body = []
        for n in sizes:
            vals = [cases.get((e, prec, xform, n)) for e in cols]
            body.append([f"{n}{' ' if is_pow2(n) else '*'}"] + [fmt(v and statistics.median(v)) for v in vals])
            starred |= not is_pow2(n)
        blocks.append(table(title, ["n "] + cols, body))
    return "\n".join(blocks) + ("\n* not a power of two\n" if starred else "")
