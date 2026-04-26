# Shear Wave Elasticity Imaging (SWEI) Particle Motion Estimation Workshop (UITC 2026)

This repository contains MATLAB code for exploring some particle motion estimation algorithms in shear wave elasticity imaging (SWE), mainly those discussed during the workshop. The material is designed for hands-on learning, where you will implement and compare different motion estimation strategies. To see the equations for each algorithm discussed, please refer to [1].

[1] G. F. Pinton, J. J. Dahl, and G. E. Trahey, “Rapid tracking of small displacements with ultrasound,” IEEE Transactions on Ultrasonics, Ferroelectrics and Frequency Control, vol. 53, no. 6, pp. 1103–1117, Jun. 2006, doi: 10.1109/TUFFC.2006.1642509.

---
## Important functions
1. kasai_algorithm.m
2. loupas_algorithm.m
3. nxcorr_algorithm.m
4. rf_demod.m
5. main_script.m - this is the script we will walk through!

---
## Overview
The repository is organized around a guided workflow for SWE processing. The primary script, `main_script.m`, is what we will be walking through during the duration of the workshop.
The algorithms covered in the workshop are Kasai's 1D autocorrelator, Loupas' 2D autocorrelator, and normalized cross correlation. 

---
## Example datasets
Included are some example datasets of shear wave propagation in elastic phantoms.
1. `homogeneous_iq.mat` - demodulated IQ data in a homogeneous CIRS elastic phantom, with quoted speed of 2.3 m/s. Shear wave is generated using an acoustic radiation force (ARF) excitation.
2. `homogeneous_rf.mat` - RF data in a homogeneous CIRS elastic phantom, with quoted speed of 2.3 m/s. (using ARF)
3. `lesion_iq.mat` - demodulated IQ data in an elastic phantom with an embedded stiffer inclusion. (using ARF)
4. `lesion_rf.mat` - RF data in an elastic phantom with an embedded stiffer inclusion. (using ARF)
5. `harmonic_iq.mat` - demodulated IQ data in an elastic lesion phantom, where shear wave motion is generated using an external vibrational source (rather than ARF).

---
## Getting Started
1. Navigate to MATLAB Drive.
2. Ensure that the `main_script.m` is loaded and that the path with the repository is loaded.
3. Update the variable `input_data_dir` to the path where the example datasets are stored.

## Notes and Acknowledgements
This code was written to maximize accessibility and readability - and is not optimized for computational efficiency. This can result in some algorithms operating more slowly than a fully vectorized/parallelized version (particularly regarding the normalized cross correlation function).

Acknowledgements to Dr. Ivan Rosado-Mendez for organizing the UITC2026 hands-on workshop, Dr. Stephen McAleavey and Kaden Bock for introducing me to the fullfile function, and Matthias Esterman for assisting me with a Python version of this code (to come soon)!