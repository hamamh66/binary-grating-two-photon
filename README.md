# Binary dielectric gratings as two-photon interferometers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24571326.svg)](https://doi.org/10.5281/zenodo.24571326)

Code and results for the article *Binary dielectric gratings as two-photon interferometers: rigorous designs and limits* (H. Hamam).

A binary fused-silica grating with a period between 1 and 2/n wavelengths has three propagating orders on each side. Used with three input directions, it is a three-input, three-output element for photons. This repository computes the full scattering matrix of such gratings with the Fourier modal method (rigorous coupled-wave analysis), evaluates the two-photon coincidence statistics it produces, and designs gratings whose statistics approach those of the balanced Fourier three-port.

## Contents

| File | Description |
|---|---|
| `binary_grating_two_photon.ipynb` | Single notebook that produces every value, table and figure of the article |
| `grating_tp.py` | Solver module (written by the notebook): Fourier modal method for TE and TM, Bloch offset for oblique incidence, two-photon probabilities, figures of merit |
| `outputs/results_grating_two_photon.json` | All computed results, with a manifest mapping each result to its table or figure and the run settings |
| `outputs/Outputs_Summary.txt` | Short text summary of the main numbers |
| `outputs/fig_results.png`, `outputs/fig_patterns.png` | Figures 2 and 3 of the article |

## What the notebook computes

1. Validation against a published fused-silica three-port grating and exact limits (energy conservation, reciprocity, convergence in the number of Fourier orders).
2. Configuration A (two photons along two of three input directions): designs optimized for the distance to the Fourier three-port, evaluated inside the substrate and after an uncoated exit face, with pair survival and the distance conditioned on survival.
3. Matched comparisons of design objectives under the same search budget.
4. The best distance found versus maximum etch depth.
5. Tolerances to duty cycle, depth and wavelength, with light leaking into extra orders counted as loss.
6. Fixed-angle photon bandwidth with Gaussian single-mode collection.
7. Configuration B (two orthogonally polarized photons in one input direction): polarization-sorting designs and numerical checks of the visibility propositions.
8. Coherent-beam (classical) reference visibilities.

## Running

Python 3.10 or later with NumPy, SciPy and Matplotlib (`pip install -r requirements.txt`). A full run takes about 10 minutes on one CPU core and prints its progress at every long step. Optimizations use fixed seeds. In Google Colab the results are also copied to `MyDrive/Outputs/Quantum_Field_Diffraction/`.

The results in `outputs/` were produced with Python 3.13, NumPy 2.5 and SciPy 1.18.

## Citation

Please cite the article and the archived release of this repository: H. Hamam, *Binary dielectric gratings as two-photon interferometers: code and results*, v1.0.0, Zenodo (2026), https://doi.org/10.5281/zenodo.24571326 (see `CITATION.cff`).

## License

MIT License (see `LICENSE`).
