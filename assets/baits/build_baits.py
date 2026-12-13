#!/usr/bin/env python3
"""Build a DIAMOND bait set: the 13 mitochondrial protein-coding genes of
the RefSeq mitogenomes of a taxon (decision D06; run outside the
pipeline, by hand).

Two steps, so that a bait set can be rebuilt exactly:

  # 1. list the RefSeq complete mitogenomes of a taxon (changes over time)
  build_baits.py list --taxon Hymenoptera > accessions.txt

  # 2. fetch their proteins (same accessions -> same file)
  build_baits.py fetch accessions.txt > baits.faa

Output headers: >ACCESSION|gene|PROTEIN_ID, with gene one of atp6, atp8,
cob, cox1, cox2, cox3, nad1, nad2, nad3, nad4, nad4l, nad5, nad6. Records
are sorted by accession, then gene, then protein id. Proteins whose gene
name cannot be recognised are dropped and counted on stderr.

Standard library only. NCBI E-utilities, at most three requests per
second (no API key).
"""

import argparse
import re
import sys
import time
import urllib.parse
import urllib.request
from typing import Iterator, Optional

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GENES = ["atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
         "nad3", "nad4", "nad4l", "nad5", "nad6"]

# Gene / product spellings found in RefSeq animal mitogenomes.
ALIASES = {
    "atp6": "atp6", "atpase6": "atp6", "atp synthase f0 subunit 6": "atp6",
    "atp8": "atp8", "atpase8": "atp8", "atp synthase f0 subunit 8": "atp8",
    "cob": "cob", "cytb": "cob", "cyt b": "cob", "cytochrome b": "cob",
    "cox1": "cox1", "coi": "cox1", "co1": "cox1", "coxi": "cox1",
    "cytochrome c oxidase subunit i": "cox1",
    "cox2": "cox2", "coii": "cox2", "co2": "cox2", "coxii": "cox2",
    "cytochrome c oxidase subunit ii": "cox2",
    "cox3": "cox3", "coiii": "cox3", "co3": "cox3", "coxiii": "cox3",
    "cytochrome c oxidase subunit iii": "cox3",
    "nad1": "nad1", "nd1": "nad1", "nadh dehydrogenase subunit 1": "nad1",
    "nad2": "nad2", "nd2": "nad2", "nadh dehydrogenase subunit 2": "nad2",
    "nad3": "nad3", "nd3": "nad3", "nadh dehydrogenase subunit 3": "nad3",
    "nad4": "nad4", "nd4": "nad4", "nadh dehydrogenase subunit 4": "nad4",
    "nad4l": "nad4l", "nd4l": "nad4l",
    "nadh dehydrogenase subunit 4l": "nad4l",
    "nad5": "nad5", "nd5": "nad5", "nadh dehydrogenase subunit 5": "nad5",
    "nad6": "nad6", "nd6": "nad6", "nadh dehydrogenase subunit 6": "nad6",
}


def eutils(tool: str, params: dict[str, str]) -> str:
    query = urllib.parse.urlencode({**params, "tool": "build_baits"})
    with urllib.request.urlopen(f"{EUTILS}{tool}.fcgi", query.encode(),
                                timeout=120) as reply:
        text = reply.read().decode()
    time.sleep(0.4)
    return text


def normalise_gene(gene: Optional[str],
                   product: Optional[str]) -> Optional[str]:
    for name in (gene, product):
        if name:
            key = re.sub(r"[\s_-]+", " ", name.strip().lower())
            if key in ALIASES:
                return ALIASES[key]
            if key.replace(" ", "") in ALIASES:
                return ALIASES[key.replace(" ", "")]
    return None


def list_accessions(taxon: str) -> list[str]:
    term = (f"{taxon}[Organism] AND mitochondrion[filter] AND "
            "refseq[filter] AND complete genome[title]")
    found = eutils("esearch", {"db": "nuccore", "term": term,
                               "retmax": "100000", "idtype": "acc"})
    return sorted(set(re.findall(r"<Id>([^<]+)</Id>", found)))


def parse_cds_fasta(text: str) -> Iterator[tuple[str, str, str, str]]:
    """Yield (accession, gene, protein_id, sequence) from efetch
    fasta_cds_aa output; gene is None when unrecognised."""
    for block in text.split(">")[1:]:
        header, _, body = block.partition("\n")
        sequence = re.sub(r"\s+", "", body)
        source = re.match(r"lcl\|(\S+?)_prot_", header)
        tags = dict(re.findall(r"\[(\w+)=([^\]]*)\]", header))
        accession = source.group(1) if source else "unknown"
        yield (accession,
               normalise_gene(tags.get("gene"), tags.get("protein")),
               tags.get("protein_id", "unknown"), sequence)


Record = tuple[str, str, str, str]


def fetch(accessions: list[str]) -> tuple[list[Record], int]:
    records = []
    dropped = 0
    for i in range(0, len(accessions), 50):
        text = eutils("efetch", {"db": "nuccore", "rettype": "fasta_cds_aa",
                                 "retmode": "text",
                                 "id": ",".join(accessions[i:i + 50])})
        for accession, gene, protein_id, sequence in parse_cds_fasta(text):
            if gene is None or not sequence:
                dropped += 1
                continue
            records.append((accession, gene, protein_id, sequence))
    records.sort(key=lambda r: (r[0], GENES.index(r[1]), r[2]))
    return records, dropped


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    steps = parser.add_subparsers(dest="step", required=True)
    listing = steps.add_parser("list")
    listing.add_argument("--taxon", required=True)
    fetching = steps.add_parser("fetch")
    fetching.add_argument("accessions")
    args = parser.parse_args(argv)
    if args.step == "list":
        print("\n".join(list_accessions(args.taxon)))
        return 0
    with open(args.accessions) as handle:
        accessions = [line.strip() for line in handle
                      if line.strip() and not line.startswith("#")]
    records, dropped = fetch(accessions)
    for accession, gene, protein_id, sequence in records:
        sys.stdout.write(f">{accession}|{gene}|{protein_id}\n")
        for j in range(0, len(sequence), 60):
            sys.stdout.write(sequence[j:j + 60] + "\n")
    print(f"{len(records)} proteins from {len(accessions)} mitogenomes; "
          f"{dropped} unrecognised CDS dropped", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
