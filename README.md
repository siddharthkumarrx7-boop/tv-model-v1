# tv-model-v1
This repository contains the MATLAB/Simulink torque-vectoring yaw-rate controller, 3-DOF dual-track vehicle plant, Magic Formula tyre-fitting script, verification test runners, result summaries, and technical report for a 250 kg four-wheel-drive Formula SAE EV. All results come from simulation; no physical vehicle validation was performed.

Headline Results
- Slowly Increasing Steer (SIS): ~92% understeer reduction in neutral TV mode (0.193 deg/g to 0.015 deg/g); plant conservation and symmetry residuals pass.
- Constant Steer under Acceleration: RMS yaw-rate error reduced from 11.1% / 7.6% to 1.5% / 1.6% in neutral TV mode (Ki = 1500); passive 1.5 deg misses 2% limit.
- Sine-with-Dwell (FMVSS 126, held-out, frozen gains): All three stability and responsiveness limits pass up to 6.5A; RMS error vs. clamped reference is missed from 4.0A to 6.5A.
- 90 s Bidirectional Run: ~5.5x lower yaw-rate RMSE in neutral TV mode (~3.7x in passive mode).

Requirements
- MATLAB, Simulink, Stateflow, and Vehicle Dynamics Blockset
- Python 3

Repository Layout
- setup_paths.m           : Adds model/ and data/inputs/ to the MATLAB path
- model/TV_Model.slx      : Executable source-of-truth Simulink model
- model/Values.m          : Centralized vehicle, motor, supervisor, and Pacejka data
- blocks/                 : Readable .m mirrors of MATLAB Function blocks
- tests/                  : SIS, constant-steer, SWD, and 90 s test scripts
- data/inputs/            : Motor map and steering input CSV files
- data/tyre_fit/          : Python script for fitting Magic Formula coefficients
- results/tables/         : Summary CSV metrics
- results/figures/        : Exported PNG plots
- docs/                   : Final technical report PDF

Data Acknowledgement:
Tyre test data is based on Formula SAE Tire Test Consortium (TTC) Round 6 (Calspan Tire Research Facility) via shiliu520/Formula-SAE-Tire-Test-Data, scaled for simulation.
