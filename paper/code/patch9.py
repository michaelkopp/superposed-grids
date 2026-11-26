"""Patch of the n = 9 tiling of radius 200 (ov_9_200.pkl), used by diffraction9.py and ../fig/make_figures.py."""
import pickle
from grids import Overlay
q = [0.13, -0.21, 0.05, 0.05]
tl, ty = Overlay(9, q).tiles(200.)
pickle.dump(dict(n=9, q=q, R=200., tiles=tl, types=ty), open('ov_9_200.pkl', 'wb'))
print(len(tl), "tiles")
