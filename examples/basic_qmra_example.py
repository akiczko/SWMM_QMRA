#!/usr/bin/env python3
"""
Minimal scripted example of the QMRA core engine (no GUI required).

Demonstrates:
- Loading parameters
- Setting a reuse scenario + pathogen + treatment
- Computing risk metrics from a user-supplied concentration (or array)

Run:
    python examples/basic_qmra_example.py
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

import numpy as np
from qmra import qmra

print("=" * 70)
print("QMRA-SWMM - Minimal scripted example")
print("=" * 70)

# 1. Create calculator with Garden irrigation + Campylobacter + NBS + PFA
q = qmra(
    mode="worst",
    preventiveOptions=["o16", "o15"],   # NBS + Performic Acid
    exposureOptions=["o1"],             # Garden irrigation
    infectionFactor="f2",               # Campylobacter
    pinfyearRepetitions=0
)

print("\n--- Configured scenario ---")
q.printParameters()

# 2. Example concentrations (organisms / mL) – could come from SWMM
#    Here we use a small synthetic series representing different overflow events
conc = np.array([120.0, 85.0, 310.0, 45.0, 150.0, 920.0, 60.0])

print(f"\nInput concentrations (n={len(conc)}): {conc}")

# 3. Run full QMRA pipeline
results = q.calculateAll(conc)

print("\n--- QMRA results (per concentration value) ---")
print(f"Dose per event (org):          {results['dosePerEvent']}")
print(f"P(infection) per event:        {results['Pinf']}")
print(f"Annual P(infection) pppy:      {results['PinfCombined']}")
print(f"Annual P(illness) pppy:        {results['PIllnessYear']}")
print(f"DALYs pppy:                    {results['DALYs']}")

# 4. Quick check against WHO target
who_target = 1e-6
exceed = results['DALYs'] > who_target
print(f"\nWHO target (1e-6 DALYs) exceeded for {np.sum(exceed)}/{len(conc)} events in this simple run.")

print("\nExample finished successfully.")
