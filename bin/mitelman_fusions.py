#!/usr/bin/env python3
"""List the gene fusions of the Mitelman database, from its published archive (mitelman_db.zip).

One line per fusion: number of entries of the database, diseases (number of entries) and PubMed
references, the most recent first. An entry is a molecular or clinical association of a publication.
"""

import collections
import csv
import io
import sys
import zipfile

archive, output = sys.argv[1:3]
db = zipfile.ZipFile(archive)


def rows(table):
    with db.open(table) as handle:
        text = io.TextIOWrapper(handle, encoding="latin-1", newline="")
        for row in csv.DictReader(text, delimiter="\t", quoting=csv.QUOTE_NONE):
            yield {k: (v or "").strip() for k, v in row.items() if k}


diseases = {r["Kod"]: r["Benamning"] for r in rows("KODER.TXT.DATA") if r["KodTyp"] == "MORPH"}
references = {r["RefNo"]: (r["Year"], r["Pubmed"]) for r in rows("REF.TXT.DATA")}

fusions = collections.defaultdict(lambda: [0, collections.Counter(), set()])
for row in rows("MBCA.TXT.DATA"):
    # e.g. "+BCR::ABL1,IKZF1": only the fusions are kept, "+" being an additional copy
    for fusion in {g.strip().lstrip("+") for g in (row["GeneLong"] or row["GeneShort"]).split(",") if "::" in g}:
        entry = fusions[fusion]
        entry[0] += 1
        entry[1][diseases.get(row["Morph"], "Unknown")] += 1
        year, pubmed = references.get(row["RefNo"], ("", ""))
        if pubmed.isdigit():
            entry[2].add((year, int(pubmed)))

if len(fusions) < 1000:
    sys.exit(f"ERROR: only {len(fusions)} fusions found in {archive}: the format of the database may have changed")

date = "%04d-%02d-%02d" % max(i.date_time for i in db.infolist())[:3]
with open(output, "w") as out:
    out.write(f"# Mitelman database, files of {date}\n")
    out.write("fusion\tentries\tdiseases\tpubmed\n")
    for name, (entries, names, pubmed) in sorted(fusions.items()):
        listed = "; ".join(f"{d} ({n})" for d, n in names.most_common())
        ids = ",".join(str(p) for _, p in sorted(pubmed, reverse=True))
        out.write(f"{name}\t{entries}\t{listed}\t{ids}\n")
