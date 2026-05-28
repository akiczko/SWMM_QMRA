# QMRA-SWMM

**Quantitative Microbial Risk Assessment (QMRA) integrated with SWMM stormwater simulations**

A Python tool and graphical user interface for performing catchment-scale QMRA on combined sewer overflows (CSOs) using hydraulic and quality outputs from the US EPA Storm Water Management Model (SWMM).

The software implements the innovative methodology described in the peer-reviewed paper:

> Szeląg, B., De Simoni, L., Kiczko, A., Sgroi, M., Eusebi, A.L., Fatone, F. (2025).  
> **Towards stormwater reuse risk management plans: Methodology and catchment scale evaluation of QMRA**.  
> *Science of the Total Environment*, 964, 178552.  
> https://doi.org/10.1016/j.scitotenv.2025.178552

## Key Capabilities

- Load SWMM `.out` binary report files or pre-exported `.xlsx` tables
- Automatically extract overflow volumes, flows, and *E. coli* concentrations at spillways / pumping stations
- Fit theoretical probability distributions (Normal, Lognormal, GEV, Pareto, Gaussian Mixture, ...) to simulated concentrations with automatic goodness-of-fit testing
- Monte Carlo simulation of health risks (Campylobacter, Rotavirus, Cryptosporidium) for three main reuse scenarios:
  - Garden irrigation
  - Municipal irrigation
  - Toilet flushing
- Incorporate log-reduction credits from Nature-Based Solutions (NBS), UV, Performic Acid (PFA), Peracetic Acid (PAA), and other barriers
- Compute and report:
  - Annual probability of infection (pppy)
  - Annual probability of illness
  - Disability-Adjusted Life Years (DALYs) per person per year
- Compare results against WHO (10⁻⁶ DALYs) and US EPA (≈10⁻⁴ infections) health targets
- Export publication-quality Excel reports and enrich GIS shapefiles with risk attributes
- Interactive visualization of CDFs, boxplots, and threshold exceedance maps

## Authors & Contact

- **Adam Kiczko** – coding, software architecture, integration with SWMM, methods  
  Institute of Environmental Engineering, Warsaw University of Life Sciences (WULS-SGGW), Poland  
  ✉ adam_kiczko@sggw.edu.pl

- **Bartosz Szeląg** – scientific methodology, QMRA framework, case study design  
  Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU, Polytechnic University of Marche, Italy  
  Kielce University of Technology, Poland

## Installation

### Requirements

- Python 3.9+
- See [requirements.txt](requirements.txt)

### Quick Start (Linux / macOS / WSL)

```bash
git clone https://github.com/your-org/SWMM_QMRA.git
cd SWMM_QMRA
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 QMRA_SWMM_GUI.py
```

### Windows (PowerShell)

```powershell
git clone https://github.com/your-org/SWMM_QMRA.git
cd SWMM_QMRA
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python QMRA_SWMM_GUI.py
```

> **Note**: On Debian/Ubuntu you may need `sudo apt install python3-tk`.

## Basic Usage

1. **Launch the GUI**
   ```bash
   python QMRA_SWMM_GUI.py
   ```

2. **Load SWMM results**
   - Click **Open SWMM .out files** and select one or more `.out` report files produced by SWMM (continuous or event simulation).
   - Alternatively load a pre-processed `.xlsx` table exported from SWMM or external tools.

3. **Select overflow nodes**
   - Nodes with overflow (CSO) results appear in the list box.
   - Use **Select All**, manual multi-select, or load a shapefile / `.inp` to map nodes automatically.

4. **Configure QMRA scenario**
   - Choose **Preventive Measures** (log reductions): NBS, PFA, UV, etc.
   - Select **Exposure Option** (Garden irrigation, Municipal irrigation, Toilet flushing, ...).
   - Choose **Infection Factor** (pathogen / dose-response model).
   - Optionally adjust pathogen scaling factors.

5. **Run calculations**
   - Set number of events (Monte Carlo draws per year) and number of MC trials.
   - Click the compute button (implementation in the GUI controller).
   - Distribution fitting and QMRA results are computed for every selected node.

6. **Inspect & Export**
   - Open the **Graphics** window for CDF plots, boxplots, and maps.
   - Save full results to `.xlsx` (quantiles, probabilities, DALYs per node).
   - Optionally write risk attributes back to a shapefile for GIS.

Example data from the Cupra Marittima (Italy) case study is available in the original research repository or upon request.

## Documentation

- Scientific background and full mathematical formulation: see the paper (open access).
- Detailed user guide and worked examples: see [docs/USER_GUIDE.md](docs/USER_GUIDE.md)
- Parameter reference (log reductions, exposure volumes, dose-response constants): [qmra.json](qmra.json) and the `qmra` module docstrings.

## Project Structure

```
SWMM_QMRA/
├── QMRA_SWMM_GUI.py          # Main Tkinter application entry point
├── CalculationBlock.py       # SWMM reader, distribution fitting, MC engine
├── qmra.py                   # Core QMRA probabilistic calculations
├── qmraGuiGraphicFrame.py    # Embedded matplotlib visualization widgets
├── qmra.json                 # Default QMRA parameters (log reductions, routes, IFactors)
├── requirements.txt
├── README.md
├── LICENSE
├── docs/
│   └── USER_GUIDE.md
└── examples/
    └── data/                 # Sample SWMM .out / .inp / shapefiles (add your own)
```

## Citation

If you use this software in academic or professional work, please cite:

```bibtex
@article{szelag2025stormwater,
  title   = {Towards stormwater reuse risk management plans: Methodology and catchment scale evaluation of {QMRA}},
  author  = {Szeląg, Bartosz and De Simoni, Lucia and Kiczko, Adam and Sgroi, Massimiliano and Eusebi, Anna Laura and Fatone, Francesco},
  journal = {Science of the Total Environment},
  volume  = {964},
  pages   = {178552},
  year    = {2025},
  doi     = {10.1016/j.scitotenv.2025.178552}
}
```

## License

This project is released under the **Creative Commons Attribution 4.0 International (CC BY 4.0)** license. See [LICENSE](LICENSE) for details.

You are free to share and adapt the material with appropriate attribution.

## Acknowledgements and Funding

This program was developed in cooperation with the  
**Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU, Polytechnic University of Marche**.

This work was supported by the Horizon Europe WATERUN Project,  
**“Innovative methodology to prevent and mitigate diffuse pollution from urban water runoff”**,  
which has received funding from the European Union by the Horizon Europe program under grant agreement n° 101060922.

The SWMM model of Cupra Marittima was developed within the same research program.

For the full statement and institutional details, see [ACKNOWLEDGMENTS.md](ACKNOWLEDGMENTS.md).

## Disclaimer

This software is provided for research and educational purposes. Results should be interpreted by qualified professionals. The authors accept no liability for decisions made on the basis of outputs generated by this tool.

---

**For questions, bug reports, or collaboration inquiries, please contact Adam Kiczko (adam_kiczko@sggw.edu.pl).**
