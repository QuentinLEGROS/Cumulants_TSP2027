# When Local Cumulants Determine Signals

MATLAB code to reproduce the figures in the paper "When Local Cumulants Determine Signals".

## Overview

The paper studies whether a signal can be recovered from its local cumulants and how stable is the reconstruction.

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

## Acknowledgment

ChatGPT (OpenAI) was used to assist in developing and revising the MATLAB code.

## Contact

Quentin Legros  
PRISME Laboratory, University of Orléans, France  
quentin.legros@univ-orleans.fr

## License

This code is distributed under the MIT License.
