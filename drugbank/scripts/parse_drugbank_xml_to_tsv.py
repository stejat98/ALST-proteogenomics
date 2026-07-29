#!/usr/bin/env python3
"""
Stream-parse DrugBank full-database XML → TSV (gene–drug–action rows).
Default input: $ALST_DRUGBANK_XML
Output: supplemental_tables/drugbank_gene_target_actions.tsv

Re-run only if XML is newer than TSV or pass --force.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import xml.etree.ElementTree as ET

NS = "{http://www.drugbank.ca}"


def localname(tag: str) -> str:
    return tag.rsplit("}", 1)[-1] if "}" in tag else tag


def parse_drug(elem: ET.Element) -> list[tuple]:
    rows: list[tuple] = []
    name = (elem.findtext(f"{NS}name") or "").strip()

    primary_id = None
    for db in elem.findall(f"{NS}drugbank-id"):
        if db.get("primary") == "true" and db.text:
            primary_id = db.text.strip()
            break
    if not primary_id:
        for db in elem.findall(f"{NS}drugbank-id"):
            if db.text:
                primary_id = db.text.strip()
                break
    if not primary_id:
        primary_id = ""

    groups_el = elem.find(f"{NS}groups")
    groups = []
    if groups_el is not None:
        groups = [g.text.strip() for g in groups_el.findall(f"{NS}group") if g.text]
    approved = "approved" in groups

    targets_el = elem.find(f"{NS}targets")
    if targets_el is None:
        return rows

    for tgt in targets_el.findall(f"{NS}target"):
        poly = tgt.find(f"{NS}polypeptide")
        if poly is None:
            continue
        gene = poly.findtext(f"{NS}gene-name")
        if not gene or not str(gene).strip():
            continue
        gene = str(gene).strip().upper()

        actions_el = tgt.find(f"{NS}actions")
        acts: list[str] = []
        if actions_el is not None:
            for a in actions_el.findall(f"{NS}action"):
                if a.text:
                    acts.append(a.text.strip().lower())
        if not acts:
            acts = ["unknown"]

        for act in acts:
            rows.append(
                (
                    gene,
                    primary_id,
                    name,
                    "yes" if approved else "no",
                    act,
                )
            )
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--xml",
        default=os.environ.get("ALST_DRUGBANK_XML", "data/external/full_drug_bank_database.xml"),
        help="Path to DrugBank full database XML",
    )
    ap.add_argument(
        "--out",
        default=os.path.join(os.environ.get("ALST_RESULTS_DIR", "results"), "drugbank", "drugbank_gene_target_actions.tsv"),
        help="Output TSV path",
    )
    ap.add_argument("--force", action="store_true", help="Overwrite even if TSV is up to date")
    args = ap.parse_args()

    if not os.path.isfile(args.xml):
        print("XML not found:", args.xml, file=sys.stderr)
        return 1

    if os.path.isfile(args.out) and not args.force:
        xm = os.path.getmtime(args.xml)
        tm = os.path.getmtime(args.out)
        if tm >= xm:
            print("TSV is up to date; use --force to rebuild:", args.out)
            return 0

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    n_drug = 0
    n_rows = 0

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "drugbank_id", "drug_name", "approved", "action"])
        for _event, elem in ET.iterparse(args.xml, events=("end",)):
            if localname(elem.tag) != "drug":
                continue
            n_drug += 1
            for row in parse_drug(elem):
                w.writerow(row)
                n_rows += 1
            elem.clear()

    print(f"Wrote {n_rows} rows from {n_drug} drugs → {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
