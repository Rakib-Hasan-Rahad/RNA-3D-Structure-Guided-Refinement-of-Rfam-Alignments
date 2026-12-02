"""Figures 3-9 of the supplementary analysis (STAR3D minimum stack size 2), drawn by the unchanged scripts/realign/r6_figures.py
with its inputs redirected to min_stack_2/r4 and min_stack_2/r3_view. Output: min_stack_2/figures/
    .venv/bin/python outputs_realign/min_stack_2/figures.py      (after recompute.py)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "scripts", "realign"))
import r6_figures as F  # noqa: E402

base = F.R
MAP = {"r4": os.path.join(HERE, "r4"), "r3": os.path.join(HERE, "r3_view")}
F.R = lambda *a: os.path.join(MAP[a[0]], *a[1:]) if a and a[0] in MAP else base(*a)  # noqa: E731
F.OUT = os.path.join(HERE, "figures")
os.makedirs(F.OUT, exist_ok=True)
F.fig3(); F.fig4()
b = F.bp()
F.fig5(b); F.fig6(b); F.fig7(); F.fig8(); F.fig9(b)
print("figures:", sorted(os.listdir(F.OUT)))
