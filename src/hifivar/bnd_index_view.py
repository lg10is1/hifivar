"""Explicit local-index diagnostic for Jasmine VCFs, including support subsets.

The native VCF and all caller IDs remain authoritative. This standalone view
is not a workflow receipt, event callset, confidence filter or benchmark input.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re

from hifivar.bnd_records import derive_record_stream, verify_record_round_trip
from hifivar.breakends import BndPolicy, POLICY, POLICY_SHA256
from hifivar.exceptions import InputValidationError, OutputValidationError
from hifivar.reference import ReferenceGenome


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def _matches(a: dict, b: dict) -> bool:
    """Require both directed coordinates and orientations, without tolerances."""
    left, right = a["junction"], b["junction"]
    return (a["record_ordinal"] != b["record_ordinal"]
            and left["mate_side"] is not None and right["mate_side"] is not None
            and (left["mate_contig"], left["mate_position"], left["mate_side"])
            == (right["contig"], right["position"], right["local_side"])
            and (right["mate_contig"], right["mate_position"], right["mate_side"])
            == (left["contig"], left["position"], left["local_side"]))


def classify(rows: list[dict]) -> list[dict]:
    """One status per BND. Prefix candidates never repair or replace MATEID."""
    by_id = defaultdict(list)
    for row in rows:
        by_id[row["record_id"]].append(row)
    results = []
    for row in rows:
        key, mates = row["record_id"], row["mate_ids"]
        item = {"ordinal": row["record_ordinal"], "id": key, "mate_ids": mates}
        results.append(item)
        if not mates:
            item["status"] = "NO_MATEID"
            continue
        if len(mates) != 1 or key == "." or len(by_id[key]) != 1:
            item["status"] = "AMBIGUOUS"
            continue
        mate = mates[0]
        targets = by_id.get(mate, ())
        prefix = re.fullmatch(r"([0-9]+_)(.+)", key)
        inferred = not targets and prefix is not None
        if inferred:
            targets = by_id.get(prefix[1] + mate, ())
        if not targets:
            item["status"] = "UNRESOLVED"
        elif len(targets) != 1:
            item["status"] = "AMBIGUOUS"
        else:
            other = targets[0]
            item["target_ordinal"] = other["record_ordinal"]
            reciprocal = (other["mate_ids"] == [prefix[2]] and not by_id.get(prefix[2])
                          if inferred else other["mate_ids"] == [key])
            if not reciprocal or not _matches(row, other):
                item["status"] = "DISCORDANT"
            else:
                item["status"] = "PREFIX_CANDIDATE" if inferred else "EXACT_RECIPROCAL"
    return results


def run(native: Path, reference: Path, sample: str, sha256: str, out: Path) -> dict:
    """Reserve a fresh directory and publish a summary only after index readback."""
    import pysam

    ref = ReferenceGenome.from_fasta(reference)
    lengths = {c.name: c.length for c in ref.contigs}
    if digest(native) != sha256:
        raise InputValidationError("Expected native VCF SHA256 does not match.")
    out.mkdir(exist_ok=False)
    plain, ledger = out / "local.vcf", out / "ledger.jsonl"
    policy = BndPolicy(POLICY["policy_id"], POLICY["policy_version"], POLICY_SHA256, POLICY["mode"])
    report = derive_record_stream(native, plain, ledger, out / "junctions.tsv",
                                  reference_lengths=lengths, sample_id=sample, native_sha256=sha256,
                                  policy=policy, work_directory=out)
    compressed = out / "local.vcf.gz"
    pysam.tabix_compress(str(plain), str(compressed))
    pysam.tabix_index(str(compressed), preset="vcf")
    report["round_trip"] = verify_record_round_trip(native, compressed, ledger)
    rows = []
    with ledger.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row["junction"] is not None:
                rows.append(row)
    statuses = classify(rows)
    probes = Counter()
    with pysam.TabixFile(str(compressed)) as table, (out / "mates.jsonl").open("x", encoding="utf-8") as qc:
        for row, item in zip(rows, statuses):
            j = row["junction"]
            pos = j["position"]
            if j["local_virtual"]:
                item["index"] = "VIRTUAL_NOT_PROBED"
            else:
                hits = table.fetch(j["contig"], pos - 1, pos)
                marker = "HIFIVAR_BND_LEDGER=" + row["ledger_key"]
                if sum(marker in line.split("\t")[7].split(";") for line in hits) != 1:
                    raise OutputValidationError(f"Missing or duplicate local index hit for {row['ledger_key']}")
                item["index"] = "PASS"
            probes[item["index"]] += 1
            qc.write(json.dumps(item, sort_keys=True) + "\n")
    if digest(native) != sha256:
        raise OutputValidationError("Native VCF changed while deriving the local view.")
    report.update(sample=sample, native_sha256=sha256, policy=policy.to_dict(), pysam=pysam.__version__,
                  index_probes=dict(probes), mate_record_counts=dict(Counter(x["status"] for x in statuses)),
                  derived_sha256={p.name: digest(p) for p in
                                  (compressed, Path(str(compressed) + ".tbi"), ledger,
                                   out / "mates.jsonl", out / "junctions.tsv")})
    with (out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.vcf, args.reference, args.sample, args.sha256, args.out)))


if __name__ == "__main__":
    main()
