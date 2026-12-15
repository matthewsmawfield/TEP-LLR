# TEP-LLR Analysis Scripts

This folder contains the reproducible analysis pipeline for Paper 17 (Lunar Laser Ranging).

## Structure

```
scripts/
├── steps/           # Numbered analysis steps (step_000 through step_093, including 006b, 046b, and 056b)
│   ├── step_000_llr_data_ingestion.py      # Data acquisition
│   ├── step_001_data_preprocessing.py      # Data processing
│   ├── step_002_de430_preprocessing.py     # DE430 ephemeris
│   ├── step_003_statistical_analysis.py    # Statistical analysis
│   ├── ... (canonical scripts, including Step 056b's integrated-template
│   │          eta correlation, Step 084's matched-profile bridge, Step 085's
│   │          nested-operator LLR constraint, Step 086's coupled nonlinear
│   │          three-source PDE solve at syzygy, and Steps 087-093's lunar
│   │          interior saturation-radius, two-closure BVP on the Weber 2011
│   │          density model, transition atlas, Nakamura 2005 moonquake
│   │          catalogue test, external EP constraint, p=4 core-capacity /
│   │          Compton-resolution audit, and Blue Ghost Mission 1 LuGRE /
│   │          LMS / NGLR-1 multi-payload synthesis)
│   ├── run_all_steps.py                     # Run complete pipeline
│   └── step_079_dynamical_transfer_closure.py  # Auxiliary: ~58 min controlled
│          Earth-Moon-Sun integrator closure, run on demand (not in run_all_steps)
└── utils/           # Shared utilities
```

## Execution

Steps should be run in numerical order. Each step produces outputs in `results/outputs/`.

For a reviewer-facing audit of the evidence spine after running the pipeline:

```bash
python scripts/utils/pipeline_quality_gate.py
```

The quality gate also regenerates `results/outputs/tep_evidence_ledger.md`,
a compact reviewer-facing summary of the positive evidence and bounded risks.
