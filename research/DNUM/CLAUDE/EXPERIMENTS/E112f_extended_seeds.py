"""CLAUDE-DNUM E112f (extended) — convergence check of the multilayer constant-compactness search: n = 3 and n = 4 layers,
seeds 4-11, same evaluator, bounds and rejection criteria as E112ef (pre-set there). Output: DATA/E112f_extended_seeds.json"""
import json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from E112ef_constant_compactness_layers import run, ROOT
rows = run(3, seeds=range(4, 12)) + run(4, seeds=range(4, 12))
json.dump(dict(experiment="E112f-extended", rows=rows), open(os.path.join(ROOT, "DATA", "E112f_extended_seeds.json"), "w"), indent=1, default=float)
