#!/usr/bin/env python3
"""Summary row of a sample without a mitogenome or a partial result (RPT-03).

Every sample of the samplesheet gets a row in the run's summary: one whose
assemblies were dropped at the gather (too few assemblers left, ASM-14)
says `failed_assembly`, one that failed at any other step says `failed`.
The columns are the sample summary's (RPT-01); the other fields are empty.

  failed_summary.py --sample s --source failed_assembly --out s.summary.tsv

Standard library only.
"""

import argparse
import sys
from typing import Optional

from sample_summary import COLUMNS

REASONS = ("failed_assembly", "failed")


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--source", required=True, choices=REASONS)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    row = dict.fromkeys(COLUMNS, "")
    row.update(sample=args.sample, source=args.source)
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        out.write("\t".join(row[c] for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
