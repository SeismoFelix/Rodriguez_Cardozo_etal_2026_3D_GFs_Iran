
### Rodriguez_Cardozo_etal_2026_3D_GFs_Iran

This repository contains the MT solutions reported in:

**Regional moment tensor estimation with 3D velocity models – Application to the 2017 Hojedk, Iran sequence and performance assessment**

Also, include the MTUQ python scripts for estimating seismic moment tensors using 1D-FK, 3D-SPECFEM3D, and 3D-Syngine Green's Functions databases. 

You can find the data and scripts in the `data` and `scripts` folders, respectively.

You will find the following directories:

- `3Dvs1D_Global_and_Regional`: Contains the MT solutions obtained with the regional (1D Iran, 3D MEAD-M20) and global (PREM, S29EA) velocity models for a bandpass between 25 and 125s. The solutions found in this directory correspond to the results reported in figures 6 and 7 of the manuscript.

- `3Dvs1D_Regional`: Contains the deviatoric MT solutions obtained with the regional (1D Iran, 3D MEAD-M20) velocity models in the bandpasses 15-33s and 30-60s. The solutions found in this directory correspond to the results reported in figures 8, 9, 10, and 11 of the manuscript.

- `Benchmark_Test`: This MT solution corresponds to the benchmark test performed to validate the implementation of the MTUQ python scripts for estimating seismic moment tensors in Iran. The solution found in this directory corresponds to the results reported in Figure S1 of the manuscript supplementary material.

-  `MTUQ Scripts`: Contains the MTUQ python scripts for estimating seismic moment tensors using 1D-FK, 3D-SPECFEM3D, and 3D-Syngine Green's Functions databases.

-  `Adhoc_MT_Test`: Contains MT solutions for specific tests performed to asses the performance of the 1D and 3D velocity models in Iran. Inside the directory you will find the following solutions:
    -  `FMT_solutions`: Full moment tensor solutions reported in the figures 2, 4, 14, and 15. For figure 2 and 15 see `2017120102344`. For figure 4 see `2017120102344/1D_GridSearch` and `20180110171052/1D_GridSearch`. For figure 14 see `20171212214129`.
    -  `DEV_Remove_station_test`: Deviatoric moment tensor solutions obtained for the removal station test. The solutions found in this directory correspond to the results reported in figure 12 and 13 of the manuscript.
    - `DC_confidence_test`: Double Couple solution used as an example for explaining the calculation of confidence curves. The solution found in this directory corresponds to the results reported in figure 3 of the manuscript.

For further inquiries please contact:
- **Félix Rodríguez Cardozo** (frodriguezcardozo@gmail.com)