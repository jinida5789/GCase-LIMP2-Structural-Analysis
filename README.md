
# GCase–LIMP-2 Structural Analysis

## Research Overview

An undergraduate molecular biology research project exploring GCase activator selection for Parkinson's disease, with consideration of LIMP-2-mediated lysosomal trafficking.

## Research Question

Can a GCase activator enhance catalytic activity without disrupting its lysosomal trafficking?

## Methods

- PyMOL: structural alignment and interatomic distance measurements
- AlphaFold 3: protein–protein complex prediction
- Boltz-2: protein–ligand binding pose prediction
- PDB structures: 9FJF, 8P3E, and 8P41
- Quantitative comparison of structural and biochemical data

## Key Findings

| Parameter | Compound 31 | Compound 32 |
|---|---:|---:|
| Distance from LIMP-2 | 42.8 Å | 19.5 Å |
| AC50 (literature) | 53.8 μM | 54.5 μM |
| Emax (literature) | 45% | 94% |

Neither compound exhibited direct steric clashes with LIMP-2 in the superimposed structures.

The AlphaFold 3 model reproduced 27 of 28 experimental interface residue pairs (ipTM: 0.87).

Compound 32 was prioritized for mechanistic investigation, rather than established as a superior therapeutic candidate.

## Structural Analysis

### Figure 1. Structural Superposition

![GCase structural superposition](GCase_Figure1.png.PNG)

Structural alignment of compounds 31 and 32 with the GCase–LIMP-2 complex. No direct steric clashes were observed in the superimposed structures.

### Figure 2. AI-Based Structural 
![AI structural prediction](GCase_Figure2.png.PNG)

Comparison of AlphaFold 3 and Boltz-2 predictions with experimental structures.

| Prediction condition | Median ligand RMSD |
|---|---:|
| Compound 31, single chain | 32.42 Å |
| Compound 32, single chain | 7.83 Å |
| Compound 32, two chains | 7.72 Å |

Due to limited ligand pose accuracy, experimental co-crystal structures were prioritized for steric interference assessment.


## Proposed Validation Strategy

- Compare substrate-dependent enzyme activation.
- Evaluate GCase–LIMP-2 complex formation.
- Assess lysosomal GCase distribution.
- Distinguish enzyme-specific activity from lysosomal degradation capacity per cell.
- Evaluate binding dependence using wild-type and binding-deficient LIMP-2 controls.

## Limitations

Structural superposition and AI-based predictions alone cannot establish trafficking inhibition or therapeutic efficacy. The proposed cellular experiments have not yet been performed.

## Research Interests

- Neurodegenerative diseases
- Molecular therapeutics
- Protein–protein interactions
- Structure-based drug discovery
- Targeted drug delivery


## Research Materials

- [Full Research Report (Korean)](GCase_Research_Report.pdf.pdf)
- [Quantitative Distance Data](GCase_distances.csv)
- [Structural Alignment Script](GCase_32_check.pml)
- [Distance Measurement Script](GCase_distances.pml)
- [Figure Generation Script](GCase_export.pml)

The PyMOL scripts were developed with AI assistance for a prepared structural analysis session and are not a standalone reproducibility pipeline.


## Key References

- [Sidransky et al., NEJM (2009)](https://doi.org/10.1056/NEJMoa0901281)
- [Dobert et al., Nature Communications (2025)](https://doi.org/10.1038/s41467-025-58340-1)
- [Reczek et al., Cell (2007)](https://doi.org/10.1016/j.cell.2007.10.018)
- [Schulze et al., ChemMedChem (2024)](https://doi.org/10.1002/cmdc.202300548)
- [Dobert et al., Advanced Science (2024)](https://doi.org/10.1002/advs.202401641)

## Affiliation

Nano-Bioengineering, Incheon National University
