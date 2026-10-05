"""
conftest.py -- pytest setup.

test_toric_stability.py cross-validates against check_destabilizing.py, which
lives in the first-iteration folder; put that folder on the import path so
plain  `python -m pytest test_toric_stability.py`  works.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "primera iteracion de busqueda fv toricos estables"))
