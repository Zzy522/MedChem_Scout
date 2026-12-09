"""Run the same descriptive metrics on nine routes and create a new blind version."""
from pathlib import Path
import evaluate_current as e
ROOT=Path(__file__).resolve().parents[2]
e.SRC=ROOT/'outputs/design_F0_20261016/integrated'
e.OUT=ROOT/'outputs/design_F0_20261016/evaluation'
e.METHODS=['A','B1','B2','B3','C','D','E','F','F0']
if __name__=='__main__':e.main()
