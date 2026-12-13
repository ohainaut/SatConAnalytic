#!/usr/bin/env python3
"""Convert Jonathan McDowell's constellation TSV into nested JSON.

Source: https://planet4589.org/space/con/conlist.tsv

Usage:
    python conlist_to_json.py conlist.tsv -o constellations.json
    python conlist_to_json.py -o constellations.json  # fetch live TSV

Each '#Constellation' section becomes one object with 'name', 'comment',
'code', 'shells', and 'total'. Each non-total data row in that section becomes a
shell, except rows with totSat = 0 or undefined (JSON null), which are skipped.

The 'total' object is taken from the constellation's own '# ... TOTAL' row;
aggregate '# Group Total' rows are ignored. Undefined total fields are
omitted. The example's 'c<code><layer><subshell><label>' shell-key style is
preserved; collisions within a constellation get a numeric suffix.

Only Python's standard library is required.
"""

import argparse
import csv
import io
import json
import math
import re
import sys
import unicodedata
from pathlib import Path
from urllib.request import Request, urlopen

DEFAULT_URL = "https://planet4589.org/space/con/conlist.tsv"

# Zero-based positions in the 19-column McDowell TSV format.
COL = {
    "constellation": 0,
    "state": 1,
    "layer": 2,
    "subshell": 3,
    "layer_name": 4,
    "perigee": 5,
    "apogee": 6,
    "inc": 7,
    "nPlane": 8,
    "nSat": 9,
    "sats_on_station_subshell": 10,
    "sats_on_station_layer": 11,
    "sats_off_station": 12,
    "sats_down": 13,
    "total_sats_launched": 14,
    "total_sats_planned": 15,
}

TOTAL_FIELDS = (
    "sats_on_station_subshell",
    "sats_on_station_layer",
    "sats_off_station",
    "sats_down",
    "total_sats_launched",
    "total_sats_planned",
)

TITLE_RE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_-]*):\s*(\S.*)$")
STATS_RE = re.compile(r"\(\s*\d[\d,]*\s+satellites planned\b[^)]*\)", re.I)


def get_text(source: str) -> str:
    """Read a local TSV or download the current TSV from a URL."""
    if source.startswith(("https://", "http://")):
        request = Request(source, headers={"User-Agent": "conlist-to-json/2.0"})
        with urlopen(request, timeout=60) as response:
            return response.read().decode("utf-8-sig")
    return Path(source).read_text(encoding="utf-8-sig")


def number(text: str, kind=float):
    """Parse a numeric field. '-', '?' and empty cells mean undefined."""
    text = text.strip().replace(",", "")
    if text in {"", "-", "?", "--"}:
        return None
    try:
        result = float(text)
        if not math.isfinite(result):
            raise ValueError("non-finite value")
        if kind is int:
            if not result.is_integer():
                raise ValueError("expected an integer")
            return int(result)
        return result
    except ValueError as exc:
        raise ValueError(f"Invalid numeric TSV value {text!r}") from exc


def slug(text: str) -> str:
    """Construct shell keys in the same style as the supplied JSON example."""
    normalized = unicodedata.normalize("NFKD", text)
    return re.sub(r"[^a-z0-9]", "", normalized.lower())


def parse_heading(fields: list[str]):
    """Extract (code, name, comment) from a '# SG1: ...' metadata row."""
    for index, cell in enumerate(fields):
        match = TITLE_RE.match(cell.strip().lstrip("# "))
        if not match:
            continue
        code, title = match.groups()
        rest = " ".join(x.strip() for x in fields[index + 1:] if x.strip())
        combined = f"{title} {rest}".strip()
        stats = STATS_RE.search(combined)
        if stats is None:
            continue

        # Keep the name/comment convention of the original JSON example.
        before_stats = combined[:stats.start()].strip()
        name = re.split(r"\s+\(", before_stats, maxsplit=1)[0].strip()
        detail = before_stats[len(name):].strip()
        launch_dates = combined[stats.end():].split()[:2]
        comment = " ".join(p for p in (detail, stats.group(), *launch_dates) if p)
        return code, name, comment
    return None


def warn(message: str) -> None:
    print(f"Warning: {message}", file=sys.stderr)


def plane_counts(fields: list[str], tot_sat, lineno: int):
    """Read/infer (nPlane, nSat) as requested, without guessing missing totals."""
    nplane = number(fields[COL["nPlane"]], int)
    nsat = number(fields[COL["nSat"]], int)

    if nplane is None and nsat is None:
        return 0, 0

    if nplane is not None and nsat is not None:
        if tot_sat is not None and nplane * nsat != tot_sat:
            warn(f"line {lineno}: {nplane} planes x {nsat} sats/plane "
                 f"!= {tot_sat} planned sats (keeping source values)")
        return nplane, nsat

    # Exactly one is missing: calculate it from total planned satellites.
    known = nplane if nplane is not None else nsat
    missing_name = "nSat" if nplane is not None else "nPlane"
    if tot_sat is None or known == 0:
        # Cannot derive a value without totSat or with a zero divisor.
        # Exception: 0 / 0 is indeterminate but 0 is a useful count when
        # both known and planned totals are zero.
        if tot_sat == 0 and known == 0:
            derived = 0
        else:
            derived = None
            warn(f"line {lineno}: cannot infer {missing_name} "
                 f"(totSat={tot_sat}, other count={known})")
    else:
        derived, remainder = divmod(tot_sat, known)
        if remainder:
            derived = tot_sat / known
            warn(f"line {lineno}: inferred {missing_name} is not an integer: "
                 f"{derived} (totSat={tot_sat}, other count={known})")

    if nplane is None:
        nplane = derived
    else:
        nsat = derived
    return nplane, nsat


def add_shell(constellation: dict, fields: list[str], lineno: int) -> None:
    """Add a shell row only if totSat is defined and nonzero."""
    layer = fields[COL["layer"]]
    subshell = fields[COL["subshell"]]
    label = fields[COL["layer_name"]]
    code = constellation["code"]
    planned = number(fields[COL["total_sats_planned"]], int)

    # Skip rows with totSat == 0 or null (undefined in the TSV).
    if planned is None or planned == 0:
        return

    nplane, nsat = plane_counts(fields, planned, lineno)

    base = f"c{slug(code)}{layer}{subshell}{slug(label) or 'shell'}"
    key = base
    suffix = 2
    while key in constellation["shells"]:
        key = f"{base}{suffix}"
        suffix += 1

    constellation["shells"][key] = {
        "label": f"{code}.{label}",
        "totSat": planned,
        "nPlane": nplane,
        "nSat": nsat,
        "inc": number(fields[COL["inc"]], float),
        "alt": number(fields[COL["perigee"]], float),
    }


def parse_total(fields: list[str]) -> dict:
    """Parse the last '# <constellation> ... TOTAL' line of a section.

    Source cells represented by '-' are omitted, not emitted as JSON null.
    The 'layer' marker is retained for compatibility with the example.
    """
    total = {"layer": "TOTAL"}
    for key in TOTAL_FIELDS:
        value = number(fields[COL[key]], int)
        if value is not None:
            total[key] = value
    return total


def convert(tsv_text: str) -> list[dict]:
    """Convert full TSV text into the requested list of constellations."""
    constellations = []
    current = None
    seen_codes = set()
    has_total = False
    expecting_heading = False

    def verify_previous_section():
        if current is not None and not has_total:
            raise ValueError(f"Missing TOTAL row for constellation {current['code']}")

    reader = csv.reader(io.StringIO(tsv_text), delimiter="\t")
    for lineno, fields in enumerate(reader, 1):
        fields = [item.strip() for item in fields]
        if not any(fields):
            continue

        # The header row explicitly marks the next constellation section.
        if fields[0].startswith("#Constellation"):
            verify_previous_section()
            current = None
            expecting_heading = True
            continue

        if expecting_heading:
            parsed = parse_heading(fields)
            if parsed is None:
                raise ValueError(f"Expected '# CODE: ...' after section header "
                                 f"(line {lineno})")
            code, name, comment = parsed
            if code in seen_codes:
                raise ValueError(f"Duplicate constellation code {code!r} "
                                 f"at line {lineno}")
            seen_codes.add(code)
            current = {
                "name": name,
                "comment": comment,
                "code": code,
                "shells": {},
                "total": {},
            }
            constellations.append(current)
            has_total = False
            expecting_heading = False
            continue

        if current is None or len(fields) < 16:
            continue

        # Group totals combine several constellations and must be ignored.
        if fields[COL["layer_name"]].upper() == "TOTAL":
            if fields[0].lstrip("# ").lower() == "group total":
                continue
            if not fields[0].startswith("#"):
                raise ValueError(f"Unexpected non-comment TOTAL row at line {lineno}")
            if has_total:
                raise ValueError(f"Duplicate TOTAL row for {current['code']} "
                                 f"at line {lineno}")
            current["total"] = parse_total(fields)
            has_total = True
            continue

        # Only numerical layer/subshell fields identify shell data rows.
        # We keep all shell rows except those with totSat == 0.
        if not fields[0].startswith("#") and (fields[COL["layer"]].isdigit()
                and fields[COL["subshell"]].isdigit()):
            if has_total:
                raise ValueError(f"Shell row after TOTAL for {current['code']} "
                                 f"at line {lineno}")
            add_shell(current, fields, lineno)

    if expecting_heading:
        raise ValueError("TSV ends immediately after '#Constellation' header")
    verify_previous_section()
    if not constellations:
        raise ValueError("No constellation sections found")
    return constellations


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", nargs="?", default=DEFAULT_URL,
                        help="local TSV path or URL (default: current McDowell URL)")
    parser.add_argument("-o", "--output", default="constellations_mcDowell.json",
                        help="output JSON file (default: constellations_mcDowell.json)")
    args = parser.parse_args()
    try:
        result = convert(get_text(args.source))
        output = Path(args.output)
        output.write_text(json.dumps(result, indent=2, ensure_ascii=False,
                                     allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, UnicodeError, ValueError) as exc:
        parser.exit(1, f"Error: {exc}\n")

    print(f"Wrote {len(result)} constellations and "
          f"{sum(len(c['shells']) for c in result)} shells to {output}")


if __name__ == "__main__":
    main()
