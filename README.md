# Advanced System Theory

Study notes, step-by-step solutions and Python checks for the course
**Advanced System Theory** (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan), winter semester 2026/27.

The notes are written for someone learning system theory from scratch: every concept is explained with a recipe and worked examples, and no solution steps are skipped.

## Repository layout

```
Advanced-System-Theory/
├── README.md                                   ← you are here
├── course-material/                            ← put your local copies of the course PDFs here (not published)
├── Exercise-02_System-Properties-and-Linearization/
│   ├── README.md                               ← overview and progress of this exercise
│   ├── concepts.md                             ← Lecture 2 theory: everything needed for Exercise 2
│   ├── solutions.md                            ← step-by-step solutions
│   ├── pdf/                                    ← PDF versions of concepts.md and solutions.md
│   └── python/                                 ← scripts that verify every result, and figures
├── Exercise-03_Response-of-Linear-Systems/     ← same structure (Week 03)
├── Exercise-04_Discrete-Time-Systems-and-Discretization/ ← same structure (Week 04)
├── Exercise-05_Laplace-Transform/              ← same structure (Week 05)
├── Exercise-06_z-Transform/                    ← same structure (Week 06)
├── Exercise-07_Frequency-Response/             ← same structure (Week 07)
└── tools/
    ├── build_pdfs.sh                           ← regenerate the PDFs from the Markdown
    └── pdf-header.tex                          ← LaTeX header: bold vectors/matrices as in the lecture
```

## Exercises

| # | Lecture | Topic | Concepts | Solutions | Code | Status |
|---|---|---|---|---|---|---|
| 2 | Week 02 | System properties and linearization | [md](Exercise-02_System-Properties-and-Linearization/concepts.md) · [pdf](Exercise-02_System-Properties-and-Linearization/pdf/concepts.pdf) | [md](Exercise-02_System-Properties-and-Linearization/solutions.md) · [pdf](Exercise-02_System-Properties-and-Linearization/pdf/solutions.pdf) | [python](Exercise-02_System-Properties-and-Linearization/python) | Tasks 1–3 ✅ · checked against official solution ✅ |
| 3 | Week 03 | Response of linear systems | [md](Exercise-03_Response-of-Linear-Systems/concepts.md) · [pdf](Exercise-03_Response-of-Linear-Systems/pdf/concepts.pdf) | [md](Exercise-03_Response-of-Linear-Systems/solutions.md) · [pdf](Exercise-03_Response-of-Linear-Systems/pdf/solutions.pdf) | [python](Exercise-03_Response-of-Linear-Systems/python) | Tasks 1–4 ✅ |
| 4 | Week 04 | Discrete-time systems and discretization | [md](Exercise-04_Discrete-Time-Systems-and-Discretization/concepts.md) · [pdf](Exercise-04_Discrete-Time-Systems-and-Discretization/pdf/concepts.pdf) | [md](Exercise-04_Discrete-Time-Systems-and-Discretization/solutions.md) · [pdf](Exercise-04_Discrete-Time-Systems-and-Discretization/pdf/solutions.pdf) | [python](Exercise-04_Discrete-Time-Systems-and-Discretization/python) | Tasks 1–5 ✅ |
| 5 | Week 05 | Laplace transform | [md](Exercise-05_Laplace-Transform/concepts.md) · [pdf](Exercise-05_Laplace-Transform/pdf/concepts.pdf) | [md](Exercise-05_Laplace-Transform/solutions.md) · [pdf](Exercise-05_Laplace-Transform/pdf/solutions.pdf) | [python](Exercise-05_Laplace-Transform/python) | Tasks 1–4 ✅ |
| 6 | Week 06 | z-transform | [md](Exercise-06_z-Transform/concepts.md) · [pdf](Exercise-06_z-Transform/pdf/concepts.pdf) | [md](Exercise-06_z-Transform/solutions.md) · [pdf](Exercise-06_z-Transform/pdf/solutions.pdf) | [python](Exercise-06_z-Transform/python) | Tasks 1–3 ✅ |
| 7 | Week 07 | Frequency response | [md](Exercise-07_Frequency-Response/concepts.md) · [pdf](Exercise-07_Frequency-Response/pdf/concepts.pdf) | [md](Exercise-07_Frequency-Response/solutions.md) · [pdf](Exercise-07_Frequency-Response/pdf/solutions.pdf) | [python](Exercise-07_Frequency-Response/python) | Tasks 1–4 ✅ |

## How to use

1. Read the **concepts** file first. It builds up everything needed for the exercise sheet.
2. Try the tasks yourself, then compare with the **solutions** file.
3. Run the **Python** scripts to check the numbers:
   ```bash
   pip install numpy scipy matplotlib sympy
   python Exercise-02_System-Properties-and-Linearization/python/task1_system_properties.py
   python Exercise-02_System-Properties-and-Linearization/python/task2_linearization.py
   python Exercise-02_System-Properties-and-Linearization/python/task3_discrete_time.py
   python Exercise-03_Response-of-Linear-Systems/python/task1_modes_impulse.py
   python Exercise-03_Response-of-Linear-Systems/python/task4_cayley_hamilton.py
   python Exercise-04_Discrete-Time-Systems-and-Discretization/python/task5_discretization.py
   python Exercise-05_Laplace-Transform/python/task4_poles_zeros.py
   python Exercise-06_z-Transform/python/task1_block_diagrams.py
   python Exercise-07_Frequency-Response/python/task4_series_connection.py
   ```

The Markdown files use LaTeX math, which GitHub renders directly. The PDFs can be rebuilt with `bash tools/build_pdfs.sh` (needs `pandoc` and `xelatex`).
