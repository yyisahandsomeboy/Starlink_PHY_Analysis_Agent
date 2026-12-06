"""Offline, single-codeword LDPC lookup and matrix export."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.io import savemat

from common import finish
from families import abs_s, ar4ja, ccsds, cmmb, dvb, ipos, isdbs3, nr, wifi, wimax

PLUGINS = {
    "dvb": dvb, "nr": nr, "wifi": wifi, "wimax": wimax,
    "ccsds": ccsds, "cmmb": cmmb, "isdbs3": isdbs3, "ipos": ipos, "abs-s": abs_s,
}
FAMILIES = tuple(PLUGINS) + ("ar4ja",)


@lru_cache()
def catalog():
    rows = {}
    for family, plugin in PLUGINS.items():
        for row in plugin.profiles():
            id = row["id"]
            if id in rows or not id.startswith(family + "-") or row["family"] != family:
                raise ValueError(f"Duplicate or misrouted ID {id}")
            if row["k"] <= 0 or row["n"] <= 0:
                raise ValueError(f"Invalid base dimensions {id}")
            rows[id] = row
    return rows


def lookup(id):
    if id.startswith("ar4ja-"):
        return ar4ja.lookup(id)
    if id not in catalog():
        raise ValueError(f"Unknown profile: {id}")
    return catalog()[id]


def query(n, k=None, *, family=None, expand=False):
    if n <= 0 or (k is not None and k <= 0):
        raise ValueError("N and K must be positive integers")
    direct = [
        r
        for r in catalog().values()
        if r["n"] == n and (k is None or r["k"] == k) and (family is None or r["family"] == family)
    ]
    groups = []
    if family in (None, "ar4ja"):
        list_batch = expand or k is not None
        found, count = ar4ja.query(n, k, list_batch)
        direct.extend(found)
        if count and not list_batch:
            groups.append(
                {
                    "family": "ar4ja",
                    "origin": "batch",
                    "n": n,
                    "k": k,
                    "count": count,
                    "expand": "--family ar4ja --expand",
                }
            )
    conditional = []
    for name, plugin in PLUGINS.items():
        if family in (None, name):
            conditional.extend(plugin.conditional(n, k))
    order = {"observed": 0, "standard": 1, "hypothesis": 2, "batch": 3}
    direct.sort(
        key=lambda r: (
            order.get(r["origin"], 2),
            r["family"],
            r["k"],
            r["parameters"].get("m", 0),
            r["id"],
        )
    )
    return dict(n=n, k=k, direct=direct, groups=groups, conditional=conditional)


def _parse(id, additions):
    base, sep, suffix = id.partition("@")
    if sep and not suffix:
        raise ValueError("Empty settings in ID")
    opts = {}
    for item in (suffix.split(",") if sep else []) + list(additions):
        key, eq, value = item.partition("=")
        if (
            not eq
            or not key.isidentifier()
            or key in opts
            or not value
            or any(c in value for c in ",@=")
        ):
            raise ValueError(f"Invalid or duplicate setting: {item}")
        if value.lower() in ("true", "false"):
            opts[key] = value.lower() == "true"
        else:
            try:
                opts[key] = int(value)
            except ValueError:
                opts[key] = value
    return base, opts


def config_id(id, options):
    return id + (
        "@"
        + ",".join(
            f"{k}={str(v).lower() if isinstance(v,bool) else v}" for k, v in sorted(options.items())
        )
        if options
        else ""
    )


def build(id, options):
    row = lookup(id)
    plugin = ar4ja if row["family"] == "ar4ja" else PLUGINS[row["family"]]
    bundle = finish(plugin.build(row, options))
    meta = {
        **row,
        "base_id": id,
        "id": config_id(id, options),
        "options": options,
        "base_n": row["n"],
        "base_k": row["k"],
        "n": len(bundle.tx),
        "k": int(bundle.details.get("effective_k", row["k"])),
        "check_rows": bundle.h_tx.shape[0],
        "mother_shape": list(bundle.mother.shape),
        "details": bundle.details,
        "position_base": 1,
        "export_check": "Matrix widths and shortened/transmitted column maps checked",
        "wire_independent": bundle.details.get("wire_independent"),
    }
    return bundle, meta


def export(id, options, output):
    output = Path(output)
    if output.suffix.lower() != ".mat":
        raise ValueError("Use a .mat output filename")
    if output.exists():
        raise FileExistsError(output)
    bundle, meta = build(id, options)
    inactive = np.union1d(bundle.tx, bundle.shortened)
    punctured = np.setdiff1d(np.arange(bundle.mother.shape[1]), inactive)
    fields = {
        "H_tx": bundle.h_tx,
        "H_mother": bundle.mother,
        "tx_positions": bundle.tx + 1,
        "shortened_positions": bundle.shortened + 1,
        "punctured_positions": punctured + 1,
        "N": meta["n"],
        "K": meta["k"],
        "candidate_id": meta["id"],
        "metadata_json": json.dumps(meta, ensure_ascii=False, default=_scalar),
    }
    with output.open("xb") as stream:
        try:
            savemat(stream, fields, appendmat=False, do_compression=True, oned_as="column")
        except BaseException:
            stream.close()
            output.unlink(missing_ok=True)
            raise
    return meta


def _scalar(obj):
    if isinstance(obj, np.generic):
        return obj.item()
    raise TypeError(type(obj).__name__)


def print_query(result):
    for row in result["direct"]:
        print(
            f"{row['id']}\tN={row['n']}\tK={row['k']}\t{row['origin']}"
            f"\tref={'yes' if row['independent'] else '-'}"
            f"\tcapture={'yes' if row['capture'] else '-'}"
        )
    for group in result["groups"]:
        print(f"[group] {group['family']}: {group['count']} exportable profiles; {group['expand']}")
    for item in result["conditional"]:
        print(
            f"[conditional] {item['family']}  {item['reason']}  Missing: {', '.join(item['missing'])}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("summary")
    q = sub.add_parser("query")
    q.add_argument("--n", type=int, required=True)
    q.add_argument("--k", type=int)
    q.add_argument("--family", choices=FAMILIES)
    q.add_argument("--expand", action="store_true")
    q.add_argument("--json", action="store_true")
    for cmd in ("show", "export"):
        p = sub.add_parser(cmd)
        p.add_argument("id")
        if cmd == "export":
            p.add_argument("output", type=Path)
        p.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = parser.parse_args()
    try:
        if args.command == "query":
            result = query(args.n, args.k, family=args.family, expand=args.expand)
            if not args.json:
                return print_query(result)
        elif args.command == "summary":
            result = {
                name: dict(Counter(r["origin"] for r in catalog().values() if r["family"] == name))
                for name in PLUGINS
            }
            result["ar4ja"] = {**ar4ja.summary(), "commit": ar4ja.verify_lock()}
        else:
            base, options = _parse(args.id, args.set)
            if args.command == "export":
                result = export(base, options, args.output)
            elif options:
                _, result = build(base, options)
            else:
                result = lookup(base)
        print(json.dumps(result, ensure_ascii=True, indent=2, default=_scalar))
    except (KeyError, OSError, ValueError, TypeError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
