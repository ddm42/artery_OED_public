# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

This is a MATLAB-based research codebase for Optimal Experimental Design (OED) in ultrasound elastography and vascular mechanics. The repository focuses on arterial stiffness estimation through ultrasound imaging combined with optimal experimental design techniques.

## Prerequisites

- MATLAB with Signal Processing and Image Processing toolboxes
- Field II Ultrasound Simulation Software (must be downloaded separately and added to MATLAB path)
- MUST (MATLAB UltraSound Toolbox) - included in repository

## Setup Requirements

1. **Configure MATLAB startup paths**: Copy `startup_temp.m` to your MATLAB userpath as `startup.m` and set absolute paths to both `artery_OED` and Field II repositories
2. **Optional**: Configure `getDataFolder.m` to manage dataset locations across machines

## Key Architecture

### Model Hierarchy
The codebase uses an object-oriented model architecture with inheritance:

- `model_ParentClass` (abstract): Base class defining the `solve()` interface
- `model_SuperModel`: Composite model that chains submodels together
- Domain-specific models inherit from the parent class

### Coordinate Naming System
Models use unique coordinate naming to eliminate extraction complexity:
- **Image Generation**: Outputs `rf_ts`, `rf_xs`, `rf_zs` coordinates
- **IQ Demodulation**: Expects `rf_*` inputs, outputs `iq_ts`, `iq_xs` coordinates
- **Autocorrelation**: Expects `iq_*` inputs, outputs `atcr_ts`, `atcr_xs`, `atcr_zs` coordinates
- **FFT Models**: Expect `atcr_*` inputs, output `fft_ts`, `fft_xs` coordinates
- **Dispersion Models**: Work with FFT outputs, produce dispersion curves

### Core Components

1. **Models** (`/models/`):
   - `mechanics/`: Mechanics models including dispersion curves, wave propagation
   - `image_generation/`: Ultrasound image generation using Field II/MUST
   - `motion_tracking/`: Autocorrelation-based motion estimation algorithms
   - `dispersion_curve/`: FFT and NUFFT-based dispersion analysis models
     - `model_FFT` (abstract): Base FFT class with QuadrantFilter system
     - `model_DispersionCurve` (abstract): Base dispersion class
     - `model_DispersionMax`, `model_DispersionDifferentiable`: Concrete implementations
   - Model classes follow naming convention `model_*`

2. **OED Framework** (`/OED/`):
   - Core optimization functions for experimental design
   - Error norm functions (`ErrNormL2Squared`, `ErrNormFrobSquared`) and optimization criteria
   - Global and greedy optimization strategies (`solveOEDElasticBar_Global`, `solveOEDElasticBar_Greedy`)
   - Optimality criteria functions (`OptCrtVariance`, `OptCrtEBR`)

3. **Problems** (`/problems/`):
   - `00_*`: Tutorial and example directories (MUST examples, Field II getting started)
   - `01_definingWorkflow`: Basic workflow definition and model testing
   - `02_OED-ToyProblem`: Toy problems for OED validation (elastic bar models)
   - `03_MayoDataModel`: Mayo Clinic data-based models and workflows
   - `03_USDenoising`: Ultrasound denoising and image quality studies
   - `04_*`: Advanced problem sets (RectPhant, ROM, Waveguide)

### Workflow Pattern

Most problems follow this general workflow (see `problems/03_MayoDataModel/README`):
1. `GenerateRF` - Generate RF ultrasound data
2. `PostprocessRF` - Process the RF data
3. `AddToMatfile` - Consolidate data (Mayo data workflow)
4. `OptimizeOED` - Perform optimal experimental design
5. `Generate_c_hats` - Generate parameter estimates (Mayo data workflow)
6. `AnalyzeOED` - Analyze optimization results

### QuadrantFilter System

FFT models use QuadrantFilter to specify frequency/wavenumber quadrants:
- **QuadrantFilter=1**: Q1 (+k, +f) - default, left traveling waves
- **QuadrantFilter=2**: Q2 (+k, -f) - right traveling waves
- **QuadrantFilter=3**: Q3 (-k, -f)
- **QuadrantFilter=4**: Q4 (-k, +f)

Dispersion models automatically handle frequency signs based on FFT quadrant selection.

### Key Model Types

- **Mechanics Models**: Handle wave propagation, material properties, dispersion
- **Imaging Models**: Generate ultrasound images from scatterer fields
- **Demodulation Models**: Process RF data to displacement estimates
- **Tracking Models**: Motion tracking algorithms

## Common Commands

Since this is a MATLAB research codebase, there are no build/test/lint commands. Work is typically done by:

1. Running individual `.m` scripts in MATLAB
2. Using the workflow scripts in problem directories
3. Modifying model parameters and re-running experiments

## Development Notes

- The codebase assumes Field II is installed and in the MATLAB path
- Many scripts generate large datasets and may take significant time to run
- Results are typically saved as `.mat` files for later analysis
- Progress bars are available via the `progressbar.m` utility in the root directory

## File Naming Conventions

- `model_*`: Model class definitions
- `dsp_*`: Dispersion/mechanics related functions  
- `*_one_image.m`: Single image processing scripts
- `Generate*`: Data generation scripts
- `Analyze*`: Analysis scripts
- `Optimize*`: Optimization scripts