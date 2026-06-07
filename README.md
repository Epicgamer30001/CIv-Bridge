# Bridge Structural Analysis

A Python simulation for analysing the structural integrity of a matboard bridge under moving train loads. Written for the CIV102 bridge design project.

## What it does

Simulates a simply-supported beam bridge under incrementally increasing loads and checks all failure modes at each load step:

- **Flexural stress** — tension and compression in the flanges
- **Matboard shear stress** — at the neutral axis
- **Glue shear stress** — at bonded joints
- **Shear buckling** — of web panels between diaphragms
- **Plate buckling** — three cases (constrained flange, free flange, web)
- **Global buckling** — Euler critical stress across the span

The simulation stops and plots the shear force and bending moment envelopes when the first failure mode is exceeded.

## Usage

```bash
python "import matplotlib.py"
```

No arguments needed. The script runs two designs automatically:

1. **Design 0** — uniform I-section cross-section
2. **Final Design** — variable-depth I-section (deeper at mid-span)

Output per load step:
```
TEST 4: total load = 436.21 N
Tension: 12.345 MPa (crit 30) FOS = 2.43
Compression: 4.567 MPa (crit 6) FOS = 1.31
...
```

## Cross-section format

Cross-sections are defined as a list of rectangles plus glue lines:

```python
crosssection = [
    [  # rectangles: [(x0, y0), (x1, y1), plate_buckling_case]
        [(x0, y0), (x1, y1), case],
        ...
    ],
    [  # glue lines: [y_position, width]
        [y, b],
        ...
    ]
]
```

Plate buckling cases: `1` = constrained both sides, `2` = free one side, `3` = web element.

## Requirements

```
matplotlib
```

Install with:
```bash
pip install matplotlib
```
