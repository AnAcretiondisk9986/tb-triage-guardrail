"""Regenerate annotation into v1.4 only; the pinned anchor is read-only."""
from phase1e_common import stage


if __name__=='__main__':
    raise SystemExit(stage('03a_build_annotation_universe').main())
