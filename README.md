# Wet-Process Phosphoric Acid Simulator (Dihydrate Route)

**An open-source Python-based process simulator for modelling, analysing and optimizing wet-process phosphoric acid production.**

This project provides a modular simulation framework for the industrial dihydrate (DH) process, combining chemical reaction modelling, process engineering calculations, mass and energy balances, gypsum filtration and countercurrent washing.

## Key Features

- Chemical reaction and digestion modelling.
- Flash cooling and evaporation.
- Gypsum filtration and countercurrent washing.
- P₂O₅ recovery and loss analysis.
- Mass and energy balance calculations.
- Process performance indicators (KPIs).
- Sensitivity analysis and scenario simulation.
- Interactive Streamlit dashboard.
- Automated testing and engineering reports.

## Technology Stack

Python · NumPy · SciPy · Pandas · Matplotlib · Streamlit · Pytest

## Getting Started

```bash
git clone https://github.com/YOUR_USERNAME/wet-process-phosphoric-acid-simulator.git

cd wet-process-phosphoric-acid-simulator

python -m pip install -r requirements.txt

streamlit run app.py
```

To run the command-line simulator:

```bash
python -m wet_process_simulator.main run-reference --outdir outputs/reference
```

## Project Documentation

Detailed documentation is available in the `docs/` directory:

- `MODEL_EQUATIONS.md` – Mathematical and engineering models.
- `DATA_PROVENANCE.md` – Data sources and reference values.
- `ASSUMPTIONS_AND_LIMITATIONS.md` – Model assumptions and limitations.

## Project Scope

The current model focuses exclusively on the **dihydrate production route**, covering phosphate rock attack, digestion, flash cooling, gypsum filtration and washing.

It is an engineering research prototype based on an illustrative public reference case, not an industrially validated plant model.

## Collaboration

Contributions and scientific feedback are welcome.

I am particularly interested in connecting with:

- Chemical and Process Engineers.
- Phosphoric Acid Industry Professionals.
- Researchers in Chemical Engineering.
- Python and Scientific Computing Developers.
- Specialists in Process Modelling and Optimization.

Whether you are interested in improving the mathematical models, validating process assumptions, extending the simulation framework or contributing to the Python code, your input is welcome.

Feel free to open an Issue, start a Discussion or submit a Pull Request.

## Author

**Mohamed Amine EL MADMOUNE**

Chemical Engineering · Process Modelling · Scientific Computing · Python

[LinkedIn](https://www.linkedin.com/in/mohamed-amine-el-madmoune-15413223b/)

---

*Building transparent, reproducible and collaborative tools for chemical process engineering.*
