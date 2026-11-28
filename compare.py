"""Compare exact replay outputs after a clean regeneration."""
import argparse
import json
from pathlib import Path


def summarize(rankfour,maximum,equality):
    def read(base,name):
        return json.loads((base/name).read_text())
    large=read(rankfour,"uniform_reference.json")
    small=read(rankfour,"small_gaps.json")
    def terminal(record):
        # A valid rational gap may have several certificates.
        return (record["key"],record["outcome"])
    cover=read(rankfour,"work/run24/uniform-cover-results.json")
    selected=rankfour/"reference-results/selected_eight"
    trace=read(selected,"nuclear-certificates.json")
    weighted=read(selected,"weighted-certificates.json")
    classification=rankfour/"reference-results/classification"
    return dict(
        large=sorted(terminal(row) for row in large["gap_records"]+large["records"]),
        small=sorted((row["chart"],row["representative"]) for row in small["records"]),
        cover=[(chart["chart"],[(layer["extra_count"],layer["counts"],layer["sha256"]) for layer in chart["layers"] if "sha256" in layer]) for chart in cover["charts"]],
        unweighted=sorted((x["orbit"],x["index"]) for x in trace["certificates"]),
        weighted=sorted((x["orbit"],x["index"]) for x in weighted["certificates"]),
        survivor=read(classification,"config-656-a4-identification-output.json"),
        d5_maximum=read(maximum,"witness.json"),
        d5_orbits=read(equality,"representatives.json"),
        d5_selections=sorted((equality/"masks.txt").read_text().splitlines()))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("rankfour","d5_max","d5_equality"):
        parser.add_argument(name,type=Path)
    root=Path(__file__).resolve().parent
    args=parser.parse_args()
    expected=summarize(root/"rankfour",root/"d5-max",root/"d5-equality")
    actual=summarize(args.rankfour,args.d5_max,args.d5_equality)
    errors=[key for key in expected if expected[key]!=actual[key]]
    if errors:
        raise SystemExit("Different mathematical outputs: "+", ".join(errors))
    print("Matched chart layers, trace keys, terminal outcomes, survivor, D5 witness, masks and orbit representatives.")
