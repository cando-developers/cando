#!/usr/bin/env python3
"""Compare Cando trainer exports with the official OpenFF Toolkit and Interchange."""

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import openff.interchange
import openff.toolkit
from rdkit import rdBase

from openff_reference import (
    ARITY,
    DEFAULT_DIR,
    IMPROPER,
    PROPER,
    load_fields,
    matches,
    molecule,
    reference,
    site,
)


def improper_site(ids, neighbors):
    # Infer the center from connectivity for both legacy and center-first
    # energy terms. Retain the actual tuple for comparison.
    centers = [i for i in ids if set(ids) - {i} <= neighbors[i]]
    if len(centers) != 1:
        raise ValueError(f"Ambiguous improper center {ids}")
    return (centers[0], *sorted(set(ids) - set(centers)))


def read_export(path):
    raw = json.loads(path.read_text())
    if raw["schema"] != 1 or raw["records"][0] != ["BEGIN"]:
        raise ValueError("Expected a Cando schema 1 export")
    data = defaultdict(list)
    rules = defaultdict(dict)
    atoms, edges, linear = [], [], set()
    neighbors = defaultdict(set)
    pairs14 = set()
    for kind, *fields in raw["records"][1:]:
        if kind == "ATOM":
            if (
                len(fields) != 12
                or not math.isfinite(fields[6])
                or not all(v is None or math.isfinite(v) for v in fields[9:])
            ):
                raise ValueError(f"Invalid atom {fields[0]}")
            atoms.append(fields)
        elif kind == "EDGE":
            edges.append(fields)
            a, b, _ = fields
            neighbors[a].add(b)
            neighbors[b].add(a)
        elif kind == "RULE":
            handler, code, smirks, *ids = fields
            key = handler, site(handler, ids)
            # Older exports resolved precedence separately per ordered hit.
            per_order = handler == IMPROPER and raw.get("improper_precedence") != "site"
            order = tuple(ids) if per_order else key[1]
            trace = rules[key].setdefault(order, [])
            if not trace or trace[-1] != (code, smirks):
                trace.append((code, smirks))
        else:
            if kind == "Pair14":
                kind = "Pair"
                pairs14.add(site(kind, fields[:2]))
            if kind == "Linear":
                kind = "Angles"
                linear.add(site(kind, fields[:3]))
            n = ARITY[kind]
            ids, vals = tuple(fields[:n]), tuple(fields[n:])
            if len(vals) != (3 if kind in (PROPER, IMPROPER) else 2) or not all(
                map(math.isfinite, vals)
            ):
                raise ValueError(f"Invalid {kind} term")
            key = improper_site(ids, neighbors) if kind == IMPROPER else site(kind, ids)
            data[kind, key].append((ids, vals))
    if not (atoms and edges and data):
        raise ValueError("Empty export")
    for kind, key in data.keys() | rules.keys():
        if (
            len(key) != ARITY[kind]
            or len(set(key)) != len(key)
            or min(key) < 0
            or max(key) >= len(atoms)
        ):
            raise ValueError(f"Invalid indices {kind} {key}")
    return (
        raw["trainer"],
        atoms,
        edges,
        data,
        rules,
        linear,
        pairs14,
        raw["charge_source"],
    )


def close(x, y):
    return math.isclose(x, y, rel_tol=2e-6, abs_tol=2e-6)


def differences(kind, actual, expected):
    if not actual:
        return ["missing-in-cando"]
    if not expected:
        return ["extra-in-cando"]
    problems = []
    if len(actual) != len(expected):
        problems.append("term-count")
    if kind == IMPROPER:
        # A torsion and its full reversal have the same signed dihedral.
        # No other permutation is automatically equivalent.
        def orders(terms):
            return Counter(min(ids, ids[::-1]) for ids, _ in terms)

        if orders(actual) != orders(expected):
            problems.append("atom-order")

    def equal(a, b):
        if kind in (IMPROPER, PROPER):
            return (
                a[0] == b[0]
                and abs(math.remainder(a[1] - b[1], 360)) < 0.0002
                and close(a[2], b[2])
            )
        return all(close(x, y) for x, y in zip(a, b, strict=True))

    remaining = list(expected)
    for ids, params in actual:
        for i, (other, ref) in enumerate(remaining):
            if equal(params, ref) and (
                kind != IMPROPER
                or "atom-order" in problems
                or ids in (other, other[::-1])
            ):
                remaining.pop(i)
                break
        else:
            if not any(equal(params, ref) for _, ref in expected) or len(actual) == len(
                expected
            ):
                problems.append("parameters")
            break
    if remaining and any(
        not any(equal(v, ref) for _, v in actual) for _, ref in remaining
    ):
        problems.append("parameters")
    return sorted(set(problems))


def pair_check(data, ref, dist, ff, pairs14):
    # Cando assembles the fixed 1-4 list before the coordinate-dependent
    # neighbor list. Never assume that all longer-range pairs must be present.
    n = len(dist)
    scale = float(ff["vdW"].scale14)
    report = Counter()
    issues = []
    ratios = []
    conversion_only = 0
    if not any(h == "Pair" for h, _ in data):
        return {"status": "unavailable", "counts": {}, "issues": []}
    for a in range(n):
        for b in range(a + 1, n):
            key = (a, b)
            d = int(dist[a, b])
            terms = data.get(("Pair", key), [])
            if d > 3 and not terms:
                report["ordinary-not-materialized"] += 1
                continue
            group = "excluded" if d < 3 else "1-4" if d == 3 else "ordinary"
            report[group] += 1
            expected = []
            if d >= 3:
                (ra, ea), (rb, eb) = [ref["vdW", (i,)][0][1] for i in key]
                e = math.sqrt(ea * eb) * (scale if d == 3 else 1)
                r6 = (ra + rb) ** 6
                expected = [(key, (e * r6 * r6, 2 * e * r6))]
            if not terms and not expected:
                continue
            delta = differences("Pair", terms, expected)
            if (d == 3) != (key in pairs14):
                delta.append("pair-class")
            if delta:
                # Cando chem/units.h uses 4.1868 kJ/kcal. The SMIRNOFF
                # quantity path uses 4.184. Retain raw mismatches, show which
                # disappear after accounting for this conversion alone.
                normalized = [
                    (ids, tuple(x * 4.1868 / 4.184 for x in vals))
                    for ids, vals in terms
                ]
                conversion = delta == ["parameters"] and not differences(
                    "Pair", normalized, expected
                )
                if conversion:
                    conversion_only += 1
                issues.append(
                    dict(
                        ids=key,
                        group=group,
                        difference=delta,
                        cando=terms,
                        openff=expected,
                        conversion_only=conversion,
                    )
                )
            if terms and expected and expected[0][1][0]:
                ratios.append(terms[0][1][0] / expected[0][1][0])
    return dict(
        status="different" if issues else "match",
        counts=dict(report),
        issues=issues,
        conversion_only=conversion_only,
        coefficient_ratios=Counter(f"{v:.7f}" for v in ratios),
    )


def compare(path, ff, hashes, explain=None, strict=False):
    trainer, atoms, edges, terms, rules, linear, pairs14, source = read_export(path)
    if source not in ("TOPOLOGY", "IONIZATION"):
        raise ValueError(f"Unknown charge source {source}")
    charge_deltas = []
    if source == "TOPOLOGY":
        for atom in atoms:
            i, r, res, name, _, ion, charge, *_ = atom
            if int(charge) != charge:
                raise ValueError(f"Nonintegral topology charge on {i}")
            if ion != charge:
                charge_deltas.append(
                    dict(
                        atom=f"{r}:{res}/{name}#{i}",
                        ionization=ion,
                        topology=int(charge),
                    )
                )
            if not strict:
                atom[5] = int(charge)
    if strict:
        source = "IONIZATION"
    mol, dist = molecule(atoms, edges)
    ref, labels, constraints = reference(mol, ff)
    names = [f"{r}:{res}/{atom}#{i}" for i, r, res, atom, *_ in atoms]
    rows = []
    for kind, key in sorted(terms.keys() | rules.keys() | ref.keys()):
        if kind == "Pair":
            continue
        ident = kind, key
        actual, expected = terms.get(ident, []), ref.get(ident, [])
        delta = differences(kind, actual, expected)
        trace = rules.get(ident, {})
        winners = sorted({v[-1] for v in trace.values()})
        label = labels.get(ident)
        if actual and not winners:
            delta.append("missing-trace")
        if label and winners and [label] != winners:
            delta.append("rule")
        if kind == "Angles" and key in linear:
            delta.append("linear-functional-form")
        row = dict(
            handler=kind,
            ids=key,
            atoms=[names[i] for i in key],
            differences=delta,
            cando_rules=winners,
            openff_rule=label,
            cando=actual,
            openff=expected,
        )
        if explain == ident:
            row["cando_history"] = [
                {"ids": ids, "rules": history} for ids, history in trace.items()
            ]
            row["openff_history"] = matches(mol, ff, kind, key)
        rows.append(row)
    if explain and not any("openff_history" in row for row in rows):
        raise ValueError(f"No matching interaction {explain}")
    counts = {}
    for category in ARITY:
        if category == "Pair":
            continue
        selected = [r for r in rows if r["handler"] == category]
        counts[category] = dict(
            cando=sum(bool(r["cando"]) for r in selected),
            openff=sum(bool(r["openff"]) for r in selected),
            different=sum(bool(r["differences"]) for r in selected),
            cando_terms=sum(len(r["cando"]) for r in selected),
            openff_terms=sum(len(r["openff"]) for r in selected),
        )
    nonbonded = pair_check(terms, ref, dist, ff, pairs14)
    for issue in nonbonded["issues"]:
        issue["atoms"] = [names[i] for i in issue["ids"]]
    return dict(
        trainer=trainer,
        source=str(path),
        force_fields=hashes,
        charge_source=source,
        charge_differences=charge_deltas,
        versions={
            "toolkit": openff.toolkit.__version__,
            "interchange": openff.interchange.__version__,
            "rdkit": rdBase.rdkitVersion,
        },
        counts=counts,
        interactions=rows,
        openff_constraints=constraints,
        nonbonded=nonbonded,
        unchecked=[
            "unmaterialized longer-range pairs",
            "electrostatic scaling",
            "constraint enforcement",
            "partial charge generation",
            "energies and gradients",
            "stereochemistry-dependent rules",
        ],
    )


def write_reports(reports, out):
    grouped = Counter()
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "summary.csv").open("w", newline="") as s,
        (out / "interactions.csv").open("w", newline="") as t,
        (out / "pairs.csv").open("w", newline="") as p,
        (out / "charge-differences.csv").open("w", newline="") as q,
    ):
        pairs, charges = csv.writer(p), csv.writer(q)
        pairs.writerow(
            [
                "trainer",
                "atoms",
                "group",
                "differences",
                "conversion_only",
                "cando",
                "openff",
            ]
        )
        charges.writerow(["trainer", "atom", "cando_ionization", "topology_charge"])
        summary, table = csv.writer(s), csv.writer(t)
        summary.writerow(
            [
                "trainer",
                "handler",
                "cando_sites",
                "openff_sites",
                "different_sites",
                "cando_terms",
                "openff_terms",
            ]
        )
        table.writerow(
            [
                "trainer",
                "handler",
                "atoms",
                "differences",
                "cando_ids",
                "openff_id",
                "cando_smirks",
                "openff_smirks",
                "cando_terms",
                "openff_terms",
            ]
        )
        for i, report in enumerate(reports):
            name = report["trainer"]
            file = out / f"{i + 1:04d}-{Path(report['source']).stem}.report.json"
            file.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
            print(
                name,
                f"({len(report['charge_differences'])} topology/ionization differences)",
            )
            print("  Class                 Cando  OpenFF  Differences")
            for kind, d in report["counts"].items():
                summary.writerow([name, kind, *d.values()])
                print(
                    f"  {kind:20s} {d['cando']:6d} {d['openff']:7d} {d['different']:8d}"
                )
            nb = report["nonbonded"]
            print(
                f"  Exclusions and LJ pairs: {nb['status']}, {len(nb['issues'])} differences ({nb.get('conversion_only', 0)} conversion only)"
            )
            print(
                f"  OpenFF constraints (reference only): {len(report['openff_constraints'])}"
            )
            for issue in nb["issues"]:
                pairs.writerow(
                    [
                        name,
                        " ".join(issue["atoms"]),
                        issue["group"],
                        ",".join(issue["difference"]),
                        issue["conversion_only"],
                        json.dumps(issue["cando"]),
                        json.dumps(issue["openff"]),
                    ]
                )
            for issue in report["charge_differences"]:
                charges.writerow(
                    [name, issue["atom"], issue["ionization"], issue["topology"]]
                )
            for row in report["interactions"]:
                label = row["openff_rule"] or ("", "")
                if row["differences"]:
                    grouped[
                        (
                            row["handler"],
                            ",".join(row["differences"]),
                            ",".join(c for c, _ in row["cando_rules"]),
                            *label,
                        )
                    ] += 1
                table.writerow(
                    [
                        name,
                        row["handler"],
                        " ".join(row["atoms"]),
                        ",".join(row["differences"]) or "match",
                        ",".join(c for c, _ in row["cando_rules"]),
                        label[0],
                        " | ".join(p for _, p in row["cando_rules"]),
                        label[1],
                        json.dumps(row["cando"]),
                        json.dumps(row["openff"]),
                    ]
                )
                if "openff_history" in row:
                    print(json.dumps(row, indent=2))

    with (out / "by-rule.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "sites",
                "handler",
                "differences",
                "cando_ids",
                "openff_id",
                "openff_smirks",
            ]
        )
        for key, count in grouped.most_common():
            writer.writerow([count, *key])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs", type=Path, nargs="+", help="one or more Cando JSON files")
    ap.add_argument("--out", type=Path, default=Path("reports"))
    ap.add_argument("--ff-dir", type=Path, default=DEFAULT_DIR)
    ap.add_argument(
        "--strict-ionization",
        action="store_true",
        help="use raw Cando ionization even for trainers",
    )
    ap.add_argument(
        "--stock", action="store_true", help="omit local force-field-additions.offxml"
    )
    ap.add_argument(
        "--explain",
        metavar="HANDLER:I,J,...",
        help="zero-based tagged atom order, e.g. Angles:26,25,36",
    )
    args = ap.parse_args()
    focus = None
    if args.explain:
        handler, _, expr = args.explain.partition(":")
        ids = tuple(map(int, expr.split(",")))
        if handler == "Pair" or ARITY.get(handler) != len(ids):
            ap.error("Invalid handler or atom count")
        focus = handler, site(handler, ids)
    paths = [args.ff_dir / "openff-2.3.0.offxml"]
    if not args.stock:
        paths.append(args.ff_dir / "force-field-additions.offxml")
    ff, hashes = load_fields(paths)
    errors = []
    different = False

    def generate():
        nonlocal different
        for path in args.inputs:
            try:
                report = compare(path, ff, hashes, focus, args.strict_ionization)
            except Exception as error:
                errors.append(f"{path}: {type(error).__name__}: {error}")
                print(errors[-1], file=sys.stderr)
                continue
            if (
                report["charge_differences"]
                or report["nonbonded"]["status"] != "match"
                or any(row["differences"] for row in report["interactions"])
            ):
                different = True
            yield report

    write_reports(generate(), args.out)
    (args.out / "errors.txt").write_text("".join(e + "\n" for e in errors))
    return 2 if errors else int(different)


if __name__ == "__main__":
    sys.exit(main())
