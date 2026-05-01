# Drone RCS CST MATLAB

This repository contains the MATLAB simulation scripts and CST-exported radar cross section (RCS) data files developed for my final-year project on radar detection of a commercial drone.

The project uses a combined CST Studio Suite and MATLAB approach. CST was used to generate angle-dependent monostatic RCS data for the drone body and propeller at 9 GHz and 50 GHz. MATLAB was then used to import these CST data files into a radar simulation framework to evaluate received power, plan-position indicator (PPI) detections, Doppler response, micro-Doppler behaviour and time-Doppler maps.

## Repository Contents

### MATLAB Simulation Scripts

- `Power_received_antenna_pattern...m`  
  Calculates received power variation with range and includes the antenna gain pattern and propagation effects.

- `Polar_coordinates.m`  
  Generates a PPI display for a single stationary target using the adopted azimuth convention.

- `Image_4.m`  
  Additional MATLAB plotting or image-generation script used for report figures.

- `d_complex.m`  
  Simulates radar detection of a target following a complex flight path.

- `d_body_bin.m`  
  Produces time-Doppler and binned time-Doppler maps for the drone body.

- `d_propeller.m`  
  Simulates the propeller contribution and micro-Doppler behaviour.

- `drone_bpdy_conversion.m`  
  Imports CST-derived drone body RCS data and applies it within the MATLAB radar model.

- `propellerconversion.m`  
  Imports CST-derived propeller RCS data and applies it within the MATLAB propeller/micro-Doppler model.

- `drone_and_propellerconversion.m`  
  Combines the drone body and propeller contributions to generate the full drone radar response.

- `Propeller_RCS_comparison.m`  
  Compares the propeller RCS results at different frequencies.

- `Scenario3.m`  
  MATLAB script used for the third operational scenario in the report.

### CST-Exported RCS Data Files

- `drone_results_dbm2.txt`  
  CST-exported drone body RCS data at 9 GHz.

- `Drone50GHZ.txt`  
  CST-exported drone body RCS data at 50 GHz.

- `propeller_db_m2.txt`  
  CST-exported propeller RCS data at 9 GHz.

- `propeller50GHZ.txt`  
  CST-exported propeller RCS data at 50 GHz.

## Required Software

- MATLAB
- CST Studio Suite was used to generate the RCS data, but CST is not required to run the MATLAB scripts because the exported `.txt` files are included in this repository.

## How to Run the MATLAB Scripts

1. Download or clone this repository.
2. Open MATLAB.
3. Set the MATLAB current folder to the repository folder.
4. Ensure the required CST `.txt` data file is in the same folder as the MATLAB script being run.
5. Run the required MATLAB script from the command window or editor.

For example, to run the drone body simulation, use:

```matlab
drone_bpdy_conversion
```

To run the propeller simulation, use:

```matlab
propellerconversion
```

To run the combined drone body and propeller simulation, use:

```matlab
drone_and_propellerconversion
```

## Technical Notes

The MATLAB model uses CST-derived angle-dependent RCS data as an input to a radar simulation framework. The simulations include received-power calculations, antenna gain effects, target motion, Doppler response, micro-Doppler from propeller rotation and time-Doppler visualisation.

The CST files are provided as exported text files containing angular RCS data. These are read by the MATLAB scripts and used to represent the drone body and propeller scattering behaviour along representative flight paths.

## Limitations

- The CST simulations use idealised material assumptions.
- The propeller is treated as a static scatterer in CST, while rotational micro-Doppler is introduced analytically in MATLAB.

## Author

Mridul Arora  
University of Manchester  
Third Year Individual Project
