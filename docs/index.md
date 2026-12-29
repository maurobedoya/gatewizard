<div class="gw-hero" markdown="0">
  <img src="images/splash.png" alt="GateWizard — Membrane Proteins" class="gw-hero__logo" width="136" />
</div>

# GateWizard Documentation

Welcome to GateWizard, a tool for membrane protein preparation and molecular dynamics analysis.

## Overview

GateWizard is a Python-based GUI application designed to prepare protein membrane structures for molecular dynamics simulations. It integrates various computational tools to provide a unified interface for structure preparation, analysis, and plot customization.

## Key Features

- **Protein Structure Preparation**: Clean PDB files, and add missing atoms.
- **Propka Integration**: Automatic pKa calculations with protonation state assignment
- **Protein Capping**: Add ACE/NME caps to protein termini for proper MD simulations
- **Force Field Support**: Compatible with Amber force fields (ff14SB, ff19SB, etc.)
- **Membrane System Building**: Automated membrane protein insertion and equilibration protocols
- **Trajectory Analysis**: RMSD, RMSF, distances, and radius of gyration calculations
- **Energy Analysis**: NAMD log file parsing and visualization
- **Python API**: `pip install gatewizard` for scripts and notebooks
- **Desktop app**: Electron + Svelte in [gatewizard-gui](https://github.com/franciscoadasme/gatewizard-gui) (separate install)

## Quick Start

### Installation

```bash
# Create conda environment with dependencies
conda create -n gatewizard -c conda-forge python sqlite ambertools=26 parmed=4.3.0 openmm cudatoolkit gromacs -y

# Activate environment
conda activate gatewizard

# AmberTools 26 does not ship reduce
conda install -c conda-forge -c bioconda reduce -y

# OpenMM, ParmEd, PDBFixer (short loops), and CPU MemPrO.
pip install "gatewizard[full]"
```

### Desktop app

The graphical interface is a separate project: **[gatewizard-gui](https://github.com/franciscoadasme/gatewizard-gui)**. Install it from [Releases](https://github.com/franciscoadasme/gatewizard-gui/releases) — do not expect a `gatewizard` terminal command after `pip install gatewizard`.

Use the library from Python:

```python
import gatewizard
print(gatewizard.__version__)
```

### Upgrade

```bash
pip install --upgrade gatewizard
```

For more detailed installation instructions, see the [Installation Guide](installation.md).

## Documentation Sections

- [Installation Guide](installation.md) - Detailed installation instructions for all platforms
- [User Guide](user-guide.md) - Complete guide to using GateWizard features
- [Analysis Features](analysis.md) - Trajectory and energy analysis capabilities
- [Study cases](study-cases/index.md) - STP10 (PDB 7AAQ) in the desktop app and the API, including MemPro and titration, and the prepare-systems timings
- [Roadmap](roadmap.md) - Work saved for later
- [Quick Reference](QUICK_REFERENCE.md) - Download a PDB and run the first API calls
- [API Reference](api/index.md) - Developer documentation
- [Troubleshooting](troubleshooting.md) - Common issues and solutions

## System Requirements

- **Operating System**: Linux, macOS, or Windows (with WSL recommended)
- **Python**: 3.8 or higher
- **Conda**: For managing dependencies (Miniconda or Anaconda)
- **RAM**: Minimum 4GB (8GB+ recommended for large systems)
- **Disk Space**: ~2GB for installation plus space for your projects

## Getting Help

If you encounter issues or have questions:

1. Check the [Troubleshooting Guide](troubleshooting.md)
2. Review the [User Guide](user-guide.md) for usage instructions
3. Ask in [GitHub Discussions](https://github.com/maurobedoya/gatewizard/discussions) — community forum for the API and [GUI](https://github.com/franciscoadasme/gatewizard-gui)
4. Report bugs via [API issues](https://github.com/maurobedoya/gatewizard/issues/new/choose) or [GUI issues](https://github.com/franciscoadasme/gatewizard-gui/issues/new/choose), depending on where the problem is

## Contributing

GateWizard is open-source software. Contributions are welcome. See [CONTRIBUTING.md](https://github.com/maurobedoya/gatewizard/blob/main/CONTRIBUTING.md).

## License

GateWizard is licensed under the [MIT License](https://opensource.org/licenses/MIT).

Copyright (c) 2025 Constanza González, Francisco Adasme, Mauricio González, Janin Riedelsberger, and Mauricio Bedoya

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

## Authors

- **Constanza González**
- **Francisco Adasme**
- **Mauricio González**
- **Janin Riedelsberger**
- **Mauricio Bedoya**

## Citation

If you use GateWizard in your research, please cite:

- **Software:** [https://doi.org/10.5281/zenodo.18264074](https://doi.org/10.5281/zenodo.18264074)
- **Publication:** González-Villagra, C.; Adasme-Carreño, F.; González-Reyes, M. F.; Riedelsberger, J.; Bedoya, M. GateWizard: An Open-Source Application for Automated Preparation and Analysis of Membrane Protein Molecular Dynamics Simulations. *J. Chem. Inf. Model.* **2026**. [https://doi.org/10.1021/acs.jcim.6c03857](https://doi.org/10.1021/acs.jcim.6c03857)

---

