#!/usr/bin/env python3
"""Build rRNA profile HMMs (rrnL, rrnS) from the RefSeq mitogenomes of a
taxon (CUR-04; run outside the pipeline, by hand, as the bait builder).

Three steps, so that a profile set can be rebuilt exactly:
  # 1. list the RefSeq complete mitogenomes of a taxon (changes over time)
  build_rrna_hmms.py list --taxon Formicidae > formicidae_accessions.txt
  # 2. fetch their annotated rRNAs (same accessions -> same files)
  build_rrna_hmms.py fetch formicidae_accessions.txt --out-dir work/
  # 3. align (MAFFT, one thread), build the profiles (hmmbuild --dna) and
  #    write them to one file, formicidae_rrna.hmm
  build_rrna_hmms.py build work/ --prefix formicidae

Only whole rRNA features are used (partial `<` / `>` locations are
skipped); minus-strand ones are reverse-complemented. Within each rRNA,
sequences more than --max-deviation (default 0.10) from the median length
are dropped as annotation outliers (Magnan proposal §8c: ant rrnL is
mostly 1,280-1,420 bp, rrnS 770-830 bp). FASTA headers are
>ACCESSION|rrnL; records are sorted by accession.

Steps 1-2: standard library only, NCBI E-utilities (at most three requests
per second, no API key). Step 3 needs `mafft` and `hmmbuild` on PATH.
"""

import argparse
import re
import statistics
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Iterator, Optional

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def eutils(tool: str, params: dict[str, str]) -> str:
    url = f"{EUTILS}{tool}.fcgi?{urllib.parse.urlencode(params)}"
    with urllib.request.urlopen(url, timeout=120) as response:
        text = response.read().decode()
    time.sleep(0.4)
    return text


def list_accessions(taxon: str) -> list[str]:
    term = (f"{taxon}[Organism] AND mitochondrion[filter] AND "
            "refseq[filter] AND complete genome[title]")
    found = eutils("esearch", {"db": "nuccore", "term": term,
                               "retmax": "100000", "idtype": "acc"})
    return sorted(set(re.findall(r"<Id>([^<]+)</Id>", found)))


def rrna_name(product: str) -> Optional[str]:
    text = product.lower()
    if "rrna" not in text and "ribosomal" not in text:
        return None
    if re.search(r"\bl-rrna|16s|large", text):
        return "rrnL"
    if re.search(r"\bs-rrna|12s|small", text):
        return "rrnS"
    return None


def parse_genbank(text: str) -> Iterator[tuple[str, str, str]]:
    """Yield (accession, rrnL|rrnS, sequence) for whole rRNA features."""
    for record in text.split("\n//"):
        if "LOCUS" not in record or "ORIGIN" not in record:
            continue
        version = re.search(r"^VERSION\s+(\S+)", record, re.M)
        if not version:
            continue
        sequence = "".join(re.sub(r"[^A-Za-z]", "", line) for line in
                           record.split("ORIGIN", 1)[1].splitlines()).upper()
        body = record.split("FEATURES", 1)[1].split("ORIGIN", 1)[0]
        for m in re.finditer(r"^     rRNA\s+(\S+)((?:\n {21}.*)*)", body,
                             re.M):
            location, qualifiers = m.group(1), m.group(2)
            if "<" in location or ">" in location or "join" in location:
                continue
            product = re.search(r'/product="([^"]+)"', qualifiers)
            name = rrna_name(product.group(1)) if product else None
            numbers = [int(x) for x in re.findall(r"\d+", location)]
            if name is None or len(numbers) != 2:
                continue
            piece = sequence[min(numbers) - 1:max(numbers)]
            if "complement" in location:
                piece = piece.translate(COMPLEMENT)[::-1]
            yield version.group(1), name, piece


def drop_outliers(records: list[tuple[str, str]],
                  max_deviation: float) -> list[tuple[str, str]]:
    if not records:
        return []
    median = statistics.median(len(s) for _, s in records)
    return [(k, s) for k, s in records
            if abs(len(s) - median) <= max_deviation * median]


def fetch(accessions: list[str], out_dir: Path, max_deviation: float) -> int:
    by_rrna: dict[str, list[tuple[str, str]]] = {"rrnL": [], "rrnS": []}
    seen: set[tuple[str, str]] = set()
    for i in range(0, len(accessions), 50):
        text = eutils("efetch", {"db": "nuccore", "rettype": "gb",
                                 "retmode": "text",
                                 "id": ",".join(accessions[i:i + 50])})
        for accession, name, sequence in parse_genbank(text):
            if (accession, name) in seen:   # one copy per record
                continue
            seen.add((accession, name))
            by_rrna[name].append((accession, sequence))
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, records in by_rrna.items():
        kept = sorted(drop_outliers(records, max_deviation))
        with open(out_dir / f"{name}.fa", "w") as out:
            for accession, sequence in kept:
                out.write(f">{accession}|{name}\n{sequence}\n")
        median = (statistics.median(len(s) for _, s in records)
                  if records else 0)
        print(f"{name}: {len(kept)} of {len(records)} kept (median length "
              f"{median:.0f})", file=sys.stderr)
    return 0


def build(work: Path, prefix: str, out_dir: Path) -> int:
    for name in ("rrnL", "rrnS"):
        aln = work / f"{name}.aln"
        with open(aln, "w") as out:
            subprocess.run(["mafft", "--auto", "--thread", "1", "--quiet",
                            str(work / f"{name}.fa")], stdout=out, check=True)
        subprocess.run(["hmmbuild", "--dna", "-n", name,
                        str(work / f"{name}.hmm"), str(aln)],
                       stdout=subprocess.DEVNULL, check=True)
    # one file, rrnL then rrnS, as nhmmer reads it in the pipeline; the
    # optional DATE and COM lines (time stamp, command line) are dropped so
    # that a rebuild is byte-identical
    with open(out_dir / f"{prefix}_rrna.hmm", "w") as out:
        for name in ("rrnL", "rrnS"):
            for line in (work / f"{name}.hmm").read_text().splitlines(True):
                if not line.startswith(("DATE ", "COM ")):
                    out.write(line)
    return 0


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_list = sub.add_parser("list")
    p_list.add_argument("--taxon", required=True)
    p_fetch = sub.add_parser("fetch")
    p_fetch.add_argument("accessions", type=Path)
    p_fetch.add_argument("--out-dir", type=Path, required=True)
    p_fetch.add_argument("--max-deviation", type=float, default=0.10)
    p_build = sub.add_parser("build")
    p_build.add_argument("work", type=Path)
    p_build.add_argument("--prefix", required=True)
    p_build.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args(argv)
    if args.command == "list":
        print("\n".join(list_accessions(args.taxon)))
        return 0
    if args.command == "fetch":
        accessions = [a.strip() for a in args.accessions.read_text().split()
                      if a.strip()]
        return fetch(accessions, args.out_dir, args.max_deviation)
    return build(args.work, args.prefix, args.out_dir)


if __name__ == "__main__":
    sys.exit(main())
