"""Repeat label-blind single-column replay in the v1.4 directory."""
import phase1c_matrix
from phase1e_common import OUT, stage


if __name__=='__main__':
    phase1c_matrix.OUT=OUT
    raise SystemExit(stage('phase1c_replay').main())
