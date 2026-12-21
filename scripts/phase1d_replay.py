"""Run the existing outcome-free replay against the regenerated v1.3 data."""
import phase1c_matrix
from phase1d_common import OUT, stage_module


if __name__=='__main__':
    phase1c_matrix.OUT=OUT
    raise SystemExit(stage_module('phase1c_replay').main())
