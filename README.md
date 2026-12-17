# GRIN-Toolbox: Generally Regularized Inversion for NMR and Beyond

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
![MATLAB](https://img.shields.io/badge/MATLAB-R2016a%2B-orange.svg)
![Version](https://img.shields.io/badge/version-1.2-green.svg)
[![User Manual](https://img.shields.io/badge/docs-User_Manual_(PDF)-brightgreen.svg)](docs/GRIN-Toolbox_Manual.pdf)

![GRIN-Toolbox overview](1.png)

**GRIN-Toolbox** is a light and versatile MATLAB toolbox with a graphical user interface (GUI) for solving regularized inverse problems in nuclear magnetic resonance (NMR) and magnetic resonance imaging (MRI). It is built on **GRIN** (Generally Regularized INversion), a unified optimization framework that solves problems of the form

$$
\min_{x}\ \frac{1}{2}\lVert Kx - y \rVert_2^2 + \sum_{i=1}^{n} \lambda_i\, R_i(A_i x),
$$

where $K$ is the forward (measurement) operator, $y$ is the acquired data, and each $R_i$ is a regularization term weighted by $\lambda_i$. Users can combine several regularizers (sparsity, smoothness, low rank, entropy, non-negativity, ...) within a single solver, without writing problem-specific optimization code.

## Features

GRIN-Toolbox provides seven ready-to-use GUI modules, all launched from a common Home window:

| Module | Application |
|---|---|
| **2D DOSY Processing** | Diffusion-ordered spectroscopy (DOSY) inversion with joint low-rank and sparse regularization; direct import of Bruker and Varian data |
| **2D Laplace NMR Sparse Inversion** | Two-dimensional Laplace NMR (e.g., relaxation/diffusion correlation) with sparsity-promoting regularization |
| **2D Laplace NMR Smooth Inversion** | Two-dimensional Laplace NMR (e.g., T2–T2) with smoothness-promoting regularization |
| **Compressed Sensing NUS NMR Reconstruction** | Reconstruction of non-uniformly sampled (NUS) NMR spectra by compressed sensing |
| **Hankel Low-Rank NMR NUS Reconstruction** | Reconstruction of NUS NMR spectra using Hankel low-rank constraints |
| **Hankel Low-Rank NMR Spectra Denoise** | Denoising of NMR spectra using Hankel low-rank constraints |
| **Compressed Sensing MRI Reconstruction** | Reconstruction of undersampled MRI data with wavelet-domain sparsity |

Supported regularization terms: `L1`, `L2`, `L2_1`, `Nuclear` (nuclear norm), `NuclearAW` (adaptively weighted nuclear norm), `Minus_Entropy`, `LogBarrier`, and `Nonneg` (non-negativity constraint).

GRIN-Toolbox can be used in two ways:

- **GUI**: point-and-click modules for routine processing (see [Installation](#installation) and [Quick Start](#quick-start)).
- **MATLAB scripts**: every GUI module has an equivalent demo script in [`Demos/`](Demos), which shows the full processing pipeline in plain MATLAB code and can be adapted to your own data or embedded in your own programs (see [Using GRIN from MATLAB Scripts](#using-grin-from-matlab-scripts)).

For new applications, `Demos/demo_UserDesigned_Problem.m` (or the live script `App/UserDesign.mlx`) shows how to define a custom regularized inverse problem (forward operator, regularization terms, and parameters) and solve it with the GRIN solver.

## Requirements

- MATLAB R2016a or later (the toolbox is built with MATLAB App Designer and was developed and packaged with **MATLAB R2021b**).
- No additional MATLAB toolboxes are required.
- The Compressed Sensing MRI module uses precompiled Rice Wavelet Toolbox MEX files, which are provided for Windows (`.mexw64` / `.mexw32`).

## Installation

**Option 1: install as a MATLAB App (recommended)**

1. Download this repository (green **Code** button → **Download ZIP**, or `git clone https://github.com/EricLin1993/GRIN.git`).
2. In MATLAB, open the **APPS** tab, click **Install App**, and select `GRIN-Toolbox_v1.2.mlappinstall`. Alternatively, double-click the `.mlappinstall` file in MATLAB's Current Folder browser.
3. Launch **GRIN-Toolbox** from the **APPS** gallery.

**Option 2: run from source**

```matlab
cd path/to/GRIN
addpath(genpath(pwd));
Home    % opens the GRIN-Toolbox home window
```

## Quick Start

1. Launch GRIN-Toolbox and select a module in the Home window.
2. Load data with **File → Load from File** (the DOSY module also supports **Load from Bruker** and **Load from Varian**). Example datasets for every module are provided in the `Data/` folder.
3. Adjust the regularization parameter(s) (`Lambda`) and the maximum number of iterations (`Maxit`) under **Parameter Setting**.
4. Click **Start** to run the reconstruction, then **Save** the result or use **Separate Plot** to export figures.

## Using GRIN from MATLAB Scripts

If you prefer code to the GUI, or want to process your own data in batch or call GRIN from your own programs, use the demo scripts in [`Demos/`](Demos). No installation is needed: download the repository, open a demo in MATLAB, and click **Run**. Each script adds the required GRIN folders to the MATLAB path, loads an example dataset from `Data/`, runs the reconstruction, and plots the result.

| Demo script | GUI module | Example data | Regularization |
|---|---|---|---|
| [`demo_2D_DOSY.m`](Demos/demo_2D_DOSY.m) | 2D DOSY Processing | `DOSYDataTest.mat` | `NuclearAW` + `L1` + `Nonneg` |
| [`demo_2D_Laplace_Sparse.m`](Demos/demo_2D_Laplace_Sparse.m) | 2D Laplace NMR Sparse Inversion (D–T2) | `ILTSpTest.mat` | `L1` + `Nonneg` |
| [`demo_2D_Laplace_Smooth.m`](Demos/demo_2D_Laplace_Smooth.m) | 2D Laplace NMR Smooth Inversion (T2–T2) | `ILTSmTest.mat` | `L2` + `Nonneg` |
| [`demo_CS_NUS_NMR.m`](Demos/demo_CS_NUS_NMR.m) | Compressed Sensing NUS NMR Reconstruction | `CSNUSTest1.mat` | `L1` |
| [`demo_HankelLR_NUS_NMR.m`](Demos/demo_HankelLR_NUS_NMR.m) | Hankel Low-Rank NMR NUS Reconstruction | `HLRNUSTest.mat` | `Nuclear` (Hankel) |
| [`demo_HankelLR_Denoise.m`](Demos/demo_HankelLR_Denoise.m) | Hankel Low-Rank NMR Spectra Denoise | `HLRDenoiseTest.mat` | `Nuclear` (Hankel) |
| [`demo_CS_MRI.m`](Demos/demo_CS_MRI.m) | Compressed Sensing MRI Reconstruction | `CSMRITest.mat` | `L1` (wavelet) |
| [`demo_UserDesigned_Problem.m`](Demos/demo_UserDesigned_Problem.m) | — (custom problem) | random example | `L1` + `Nonneg` |

**To process your own data**, save it in a `.mat` file as a struct variable named `GRIN_In` with the same field names as the example dataset (the expected fields are documented in the comments of each demo), change the `load` line, and adjust the values in the *Parameter setting* section of the script.

All demos call the same core solver, `GRIN_Sovler2`, through an input struct:

```matlab
GR_InPara.K       = K;                 % forward operator (matrix or operator object)
GR_InPara.y       = y;                 % measured data
GR_InPara.RegTerm = {'L1', 'Nonneg'};  % regularization terms R_i
GR_InPara.A       = {1, 1};            % operators A_i inside each R_i (1 = identity)
GR_InPara.lambda  = [0.01, 1];         % regularization weights lambda_i
GR_InPara.maxit   = 1000;              % maximum number of iterations
GR_Out = GRIN_Sovler2(GR_InPara);      % GR_Out.x is the solution
```

## User Manual

For detailed, step-by-step instructions with screenshots, please see the **[GRIN-Toolbox User Manual (PDF)](docs/GRIN-Toolbox_Manual.pdf)**. It covers:

- A. Installation
- B. Homepage
- C. Import and Export Data
- D. 2D DOSY Processing
- E. Compressed Sensing Under-Sampled MRI Reconstruction
- F. Compressed Sensing NUS NMR Reconstruction
- G. Hankel Low-Rank NMR Spectrum Denoise
- H. Hankel Low-Rank NUS NMR Reconstruction
- I. 2D Laplace NMR Sparse or Smooth Inversion
- J. Users-Designed Regularized Inverse Problem

## Repository Structure

```
GRIN/
├── App/              GUI modules (.mlapp) and the UserDesign.mlx example script
├── Demos/            script (non-GUI) demos, one per GUI module, plus a user-designed problem
├── Solvers/          GRIN core solver
├── Regularizations/  regularization functions
├── Proxs/            proximal operators of the regularization functions
├── Operators/        forward operators (sampling masks, Fourier, Laplace kernels, wavelets, Hankel)
├── Others/           helper functions, including a low-rank toolbox
├── Uilts/            Bruker and Varian data import utilities
├── docs/             user manual (PDF)
├── Data/             example datasets
├── Results/          example results
└── GRIN-Toolbox_v1.2.mlappinstall   MATLAB App installer
```

## Citation

If you use GRIN-Toolbox in your research, please cite the following publications:

1. E. Lin, B. Chen, Z. Ni, Y. Huang, Y. Yang, and Z. Chen, "A generally regularized inversion for NMR applications and beyond," *IEEE Transactions on Instrumentation and Measurement*, vol. 72, pp. 1–11, 2023. doi: [10.1109/TIM.2023.3277972](https://doi.org/10.1109/TIM.2023.3277972)
2. B. Chen, L. Wu, Y. Chen, Z. Fang, Y. Huang, Y. Yang, E. Lin, and Z. Chen, "GRIN-toolbox: A versatile and light toolbox for NMR inversion," *Journal of Magnetic Resonance*, vol. 355, p. 107553, 2023. doi: [10.1016/j.jmr.2023.107553](https://doi.org/10.1016/j.jmr.2023.107553)

BibTeX:

```bibtex
@article{Lin2023GRIN,
  author  = {Lin, E. and Chen, B. and Ni, Z. and Huang, Y. and Yang, Y. and Chen, Z.},
  title   = {A Generally Regularized Inversion for {NMR} Applications and Beyond},
  journal = {IEEE Transactions on Instrumentation and Measurement},
  volume  = {72},
  pages   = {1--11},
  year    = {2023},
  doi     = {10.1109/TIM.2023.3277972}
}

@article{Chen2023GRINToolbox,
  author  = {Chen, B. and Wu, L. and Chen, Y. and Fang, Z. and Huang, Y. and Yang, Y. and Lin, E. and Chen, Z.},
  title   = {{GRIN}-toolbox: A versatile and light toolbox for {NMR} inversion},
  journal = {Journal of Magnetic Resonance},
  volume  = {355},
  pages   = {107553},
  year    = {2023},
  doi     = {10.1016/j.jmr.2023.107553}
}
```

## License

This project is released under the [Apache License 2.0](LICENSE). The Rice Wavelet Toolbox files included under `Operators/@Rice_Wavelet/` are third-party software distributed under their own license terms.

## Contact

Feedback, bug reports, and research collaborations are welcome. Please open a [GitHub issue](https://github.com/EricLin1993/GRIN/issues) or contact:

**Enping Lin, Ph.D.**
- Email: enpinglin2023@gmail.com
- Email: enpinglin@qq.com
