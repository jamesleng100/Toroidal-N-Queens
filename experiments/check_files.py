"""Check local links, TeX sources, proof dependencies and small data files."""
from pathlib import Path
import csv
import re

ROOT = Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Run with assertions enabled.")

graph = {}
for f in sorted((ROOT/"graph").glob("*.tsv")):
    for row in csv.reader(f.open(encoding="utf-8"),delimiter="\t"):
        if not row:
            continue
        key,status,statement,deps,ref = row
        assert key not in graph and statement
        assert status in {"proved","published","experimental","conjecture",
                          "obstruction","refuted"}
        if not ref.startswith("https://"):
            assert (ROOT/ref.split()[0]).is_file(), (key,ref)
        graph[key]=set(deps.split(",")) if deps else set()
done = set()
while undone := set(graph)-done:
    layer={k for k in undone if graph[k]<=done}
    assert layer, {k:graph[k]-done for k in undone}
    done |= layer
print(f"{len(graph)} facts with acyclic dependencies and available local references.")

missing=[]
for f in [ROOT/"README.md", *ROOT.glob("[a-z]*/*.md")]:
    for href in re.findall(r"\[[^\]^\n]*\]\(([^)\n]+)\)", f.read_text()):
        if href.startswith(("http:","https:","#")):
            continue
        if not (f.parent / href.split("#")[0]).exists():
            missing.append((f.name,href))
assert not missing, missing
for file in (ROOT/"paper").glob("*.tex"):
    for src in re.findall(r"\\input\{([^}]+)\}",file.read_text()):
        assert file.with_name(src+".tex").exists(), (file,src)
print("Local Markdown links and TeX inputs resolved.")

from compare import exact
# The external table fixes the queen at (0,0). Translation restores n choices.
# https://oeis.org/A071607 at indices (n-1)/2.
fixed = {1:1,5:2,7:4,11:8,13:348,17:8276,19:43184,23:5602176,
         25:78309000,29:20893691564,31:432417667152}
assert exact() == {n:n*v for n,v in fixed.items()}
print(f"All {len(fixed)} full-board counts agree after translation.")

