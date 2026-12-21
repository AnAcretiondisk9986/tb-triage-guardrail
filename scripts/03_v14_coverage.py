"""Repeat the anchored outcome-free coverage and assay availability checks."""
from phase1e_common import ANCHOR, OUT, ROOT, UNIVERSE_SHA, dump, sha, stage


def main():
    status=stage('03_v13_coverage').main()
    anchor=ANCHOR/'frozen_annotation_universe.csv'
    regenerated=OUT/anchor.name
    identical=sha(anchor)==sha(regenerated)==UNIVERSE_SHA and anchor.read_bytes()==regenerated.read_bytes()
    dump(OUT/'annotation_anchor_equality.json',dict(identical=identical,sha256=sha(regenerated),
         anchor=anchor.relative_to(ROOT).as_posix(),regenerated=regenerated.relative_to(ROOT).as_posix()))
    return status or (0 if identical else 2)


if __name__=='__main__':
    raise SystemExit(main())
