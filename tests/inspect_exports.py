"""Validate all shipped PowerPoint examples and the batched numerical report."""
import csv
import json
import math
from pathlib import Path
from zipfile import ZipFile
from xml.etree.ElementTree import fromstring
from pptx import Presentation

root = Path("examples/exports")
checks = json.loads(Path("tests/independent.json").read_text())
with (root / "ClinVar_P_LP.tsv").open() as f:
    batches = list(csv.DictReader(f, delimiter="\t"))
assert len(batches) == 10
running = 0.
for i, row in enumerate(sorted(batches, key=lambda r: float(r["P"]))):
    gene = row["gene"]
    check = checks[gene + "_pdb"]
    for key, value in (("positions", "mapped_distinct"), ("pairs", "close_pairs"), ("background", "observed_distinct")):
        assert int(row[key]) == check[value]
    running = max(running, min(1, float(row["P"]) * (len(batches) - i)))
    assert math.isclose(float(row["P_Holm"]), running, rel_tol=1e-10)
files = sorted(root.glob("*_structure.pptx"))
assert len(files) == 3
for file in files:
    gene = file.name.split("_")[0]
    expected = checks[gene + "_pdb"]
    with ZipFile(file) as z:
        assert z.testzip() is None
        for fname in z.namelist():
            if fname.endswith((".xml", ".rels")):
                fromstring(z.read(fname))
            assert "/media/" not in fname and "/embeddings/" not in fname
    p = Presentation(file)
    assert len(p.slides) == 1
    shapes = list(p.slides[0].shapes)
    assert len(set(s.shape_id for s in shapes)) == len(shapes)
    assert sum(s.name.startswith("Contact ") for s in shapes) == expected["close_pairs"]
    assert sum(s.name.startswith("Backbone ") for s in shapes) >= 100
    n_labels = sum(bool(s.text) for s in shapes if s.has_text_frame)
    assert n_labels >= 20
    assert gene in shapes[0].text
    for s in shapes:
        assert min(s.left, s.top, s.width, s.height) >= 0
        assert s.left + s.width <= p.slide_width and s.top + s.height <= p.slide_height, s.name
    print("PASS", gene, len(shapes), "native objects including", n_labels, "text boxes")
with (root/"MEN1_pairs.tsv").open() as f:
    pairs = list(csv.DictReader(f, delimiter="\t"))
assert len(pairs)==113 and all(float(r["distance_A"])<=8 for r in pairs)
print("PASS Holm calculations, exported pairs and independent panel totals")

