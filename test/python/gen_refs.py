"""Regenerate the reference files in test/ref for the model tests.

For each model in test/model/*.opt this builds the JIT-compiled model with the
AmpGen binary (so run this with the build you want to test, e.g. USE_ROOT=ON or
OFF), evaluates the amplitudes at a fixed set of 16 phase-space events, and stores
both the events and the amplitudes in test/ref/<model>.json. The tests in
test/python read the events back from the reference file, so the tested points do
not depend on the random number generator of the build running the tests.

Usage (environment as in CI, pointing at the build to use):
    export AMPGENROOT=$PWD
    export PYTHONPATH=$PWD/python:$PYTHONPATH
    export PATH=$PATH:$PWD/build/bin
    export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$PWD/build/lib
    python3 test/gen_refs.py
"""
import glob
import json
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent  # repository root (this script lives in test/)
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "python"))

from ampgen import make_ampgen_model, make_events

N_EVENTS = 16  # must match the number of events used in test/python/conftest.py

if shutil.which("AmpGen") is None:
    sys.exit("AmpGen binary not found on PATH: add the build's bin directory to PATH (see usage note in this file)")

for opt in sorted(glob.glob("test/model/*.opt")):
    stem = os.path.basename(opt)[:-4]
    for suffix in (".cpp", ".so"):
        f = stem + suffix
        if os.path.isfile(f):
            os.remove(f)
    print(f"=== {stem} ===", flush=True)
    m = make_ampgen_model(opt, src=stem + ".cpp")
    events = make_events(m.eventTypeString(), N_EVENTS)  # fixed reference points, stored in the ref file
    ref = {"events": [[float(v) for v in row] for row in events]}
    for label in m.labels:
        for evt in range(N_EVENTS):
            amps = m.amplitudes(events[evt])
            ref[f"{label}_{evt}"] = [float(v) for v in amps[label]]
    with open(f"test/ref/{stem}.json", "w") as f:
        json.dump(ref, f, indent=4)
    print(f"wrote test/ref/{stem}.json with {len(ref)} entries", flush=True)
