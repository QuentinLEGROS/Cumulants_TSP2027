# When Local Cumulants Determine Signals

MATLAB code accompanying the paper "When Local Cumulants Determine Signals" by Quentin Legros.

## Overview

This work investigates the information retained by local cumulants computed over overlapping windows. It establishes conditions for exact signal recovery, characterizes the ambiguities of the representation, and studies the stability of its inverse through the Jacobian of the local cumulant map.

## Reproducing the figures

Each MATLAB script generates the corresponding figure in the paper.

| Script | Description |
|---|---|
| `Fig1.m` | Comparison of local raw moments and cumulants |
| `Fig2.m` | Numerical accuracy of signal reconstruction |
| `Fig3.m` | Ambiguities of the local cumulant representation |
| `Fig4.m` | Window length, redundancy, and local stability |
| `Fig5.m` | Sensitivity near singular configurations |
| `Fig6.m` | Influence of higher-order cumulants on stability |

Run each script from the root directory of the repository. The required MATLAB functions are provided in the `functions` folder.

## Contact

Quentin Legros  
PRISME Laboratory, University of Orléans, France  
quentin.legros@univ-orleans.fr

## License

This code is distributed under the MIT License.
