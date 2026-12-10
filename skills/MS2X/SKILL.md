---
name: ms2x
description: Annotate the fragments of an MS/MS spectrum with substructures when the structure (SMILES) of the measured compound is known, with MS2X (MS2 eXplained). Use when the user asks which part of a molecule a fragment ion corresponds to, wants fragment or substructure annotations for annotated spectra or a spectral library, or wants to build substructure training data from MS/MS spectra.
---

# MS2X

MS2X explains the fragments of an MS/MS spectrum of a known compound. For each fragment m/z it finds a subformula (find-mfs), enumerates connected substructures of the molecule with that formula (depth-first search), and ranks them with a modified BertzCT complexity score.

Source: https://github.com/j-a-dietrich/MS2X

The substructures are approximations: they rely on molecular complexity, not on fragmentation chemistry. Present them as proposed annotations, not as confirmed fragment structures.

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "from ms2x import MS2X"
```

Otherwise:

```bash
git clone https://github.com/j-a-dietrich/MS2X.git
pip install -e MS2X
```

## Usage

### Whole spectra (metadata needs `smiles`)

```python
from matchms.importing import load_from_mgf
from rdkit import Chem
from ms2x import MS2X

ms2x = MS2X()
for spec in load_from_mgf("annotated_spectra.mgf"):
    substructures, subformulas, complexities = ms2x.approximate_substructure(spec, charge=1)
    print([Chem.MolToSmiles(m) for m in substructures], subformulas)
```

### Single fragments

```python
from ms2x import MS2X

ms2x = MS2X()
substructures, subformulas = ms2x.approximate_substructure_by_fragments(
    [70.0400], "CC(C)(C)C(CCC1=CC=C(C=C1)Cl)(CN2C=NC=N2)O", charge=1
)
# -> subformulas ['[C2H4N3]+'], substructure c1ncnn1 (the triazole)
```

## Notes

- `charge`: 1 for positive mode, -1 for negative mode.
- Substructures are RDKit `Mol` objects (`Chem.MolToSmiles` for SMILES; they may not be sanitizable as standalone molecules).
- Fragments without a valid subformula, or without a matching substructure, are skipped: the output lists can be shorter than the input, so pair results by subformula, not by position.
- Element set for subformulas: C H N O P S F Cl Br I Si B As Se Sb. The search has a time limit of 0.2 s per fragment (`ms2x.max_time`), so results for large molecules can differ slightly between machines.
- `ms2x.ms2x_update.MS2X` is an experimental version with `validate=True` (checks that fragment fingerprints are a subset of the molecule fingerprint).
- For library-scale annotation (thousands of spectra) use the SubLibMatching builder (see the `sublibmatching` skill), which stores the results as JSON.
