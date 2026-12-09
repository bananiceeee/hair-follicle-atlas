"""Build the seven mouse lookup dictionaries from the validated 1:1 member table."""
import csv
import json
import sys
from pathlib import Path

repo = Path(__file__).resolve().parents[1]
data = repo / "docs/data"
goat = json.loads((data / "goat-top50.json").read_text(encoding="utf8"))
with Path(sys.argv[1]).open(encoding="utf-8-sig", newline="") as f:
    rows = [r for r in csv.DictReader(f) if r["top_n"] == "50"]
assert len(rows) == 350
sets = []
for entry in goat:
    label = entry["label"]
    query = [r for r in rows if r["gene_set"] == label]
    assert {r["goat_input_gene"].upper() for r in query} == set(entry["members"])
    members = {}
    for row in query:
        if row["status"] != "one_to_one":
            continue
        symbol = row["mouse_symbol"].upper()
        assert symbol not in members and row["homology_type"] == "ortholog_one2one"
        members[symbol] = entry["members"][row["goat_input_gene"].upper()]
    sets.append({"label":label,"members":members})
assert [len(s["members"]) for s in sets] == [35,45,48,45,45,48,49]
(data/"goat-top50-mouse-orthologs.json").write_text(json.dumps(sets,indent=2)+"\n", encoding="utf8")
