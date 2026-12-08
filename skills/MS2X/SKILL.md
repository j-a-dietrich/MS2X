---
name: MS2X
description: Load this skill when users want to annotate fragments with substructures for annotated MS/MS spectra (metadata SMILES must be available).
---

# MS2X
MS2eXplain predicts substructures for fragments for annotated MS/MS spectra. The tool uses a depth-first search to generate candidates and they are subsequently ranked by (a modified) BertzCT complexity score.

## Setup
git clone https://github.com/j-a-dietrich/MS2X.git
cd MS2X
pip install -e .

## Usage
### For a entire spectrum/spectra
from matchms.importing import load_from_mgf
from ms2x import MS2X

ms2x = MS2X()
for spec in load_from_mgf("test_spectra.mgf"):
    substructures, subformulas = ms2x.approximate_substructures(spec, charge=1) 

### For single fragments
from ms2x import MS2X

ms2x = MS2X()
substructures, subformulas = ms2x.approximate_substructures_by_fragments([151.0309], "CC(C)(C)C(CCC1=CC=C(C=C1)Cl)(CN2C=NC=N2)O", charge=1) 

## Parameter guidance
- charge: 1 is positive mode; -1 is negative mode