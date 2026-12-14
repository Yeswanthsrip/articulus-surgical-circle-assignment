# Circle Rasterization & Best-Fit Conic Solver

## Overview
This repository contains zero-dependency solutions for:
1. **Problem 1 (`problem1_rasterizer.py`)**: Interactive $20 \times 20$ grid circle rasterizer with nearest-neighbor classification, unsnapped continuous circle center, and concentric inner/outer bounding circles.
2. **Problem 2 + Extra Credit (`problem2_best_fit.py`)**: Interactive point toggler supporting closed-form algebraic least-squares best-fit circle (`G`) and Fitzgibbon direct least-squares best-fit ellipse (`E`).

## Architecture & Design
- **`geometry.py`**: Encapsulates constants (`Config`), immutable geometric primitives (`Point2D`, `Circle`, `Ellipse`), and `CoordinateMapper` to keep continuous logical grid coordinates $[0, 19] \times [0, 19]$ strictly decoupled from screen pixel coordinates.
- **Zero Third-Party Dependencies**: Built exclusively with the Python 3 standard library (`tkinter`, `math`, `dataclasses`).

## Algorithms
1. **Nearest-Neighbor Circle Rasterization (Problem 1)**:
   - Evaluates Euclidean distance $d_{i,j} = \sqrt{(i - x_c)^2 + (j - y_c)^2}$ from the unsnapped center $(x_c, y_c)$ to each grid vertex $(i, j)$.
   - Highlights vertices satisfying $|d_{i,j} - R| \le 0.5$ (within half a grid unit of the continuous boundary) and computes concentric bounding radii $R_{\text{inner}} = \min(d_{i,j})$ and $R_{\text{outer}} = \max(d_{i,j})$.
2. **Best-Fit Circle (Problem 2 — Key `G`)**:
   - Uses centroid-shifted **Kåsa Algebraic Least-Squares** to solve $2 u_i u_c + 2 v_i v_c + K = u_i^2 + v_i^2$ in $O(N)$ time without external linear algebra libraries.
3. **Best-Fit Ellipse (Extra Credit — Key `E`)**:
   - Implements **Fitzgibbon's Direct Least-Squares Ellipse Fit** ($Ax^2 + Bxy + Cy^2 + Dx + Ey + F = 0$ subject to $4AC - B^2 > 0$) using Schur complement reduction to a $3 \times 3$ eigenproblem.

## How to Run
Requires Python 3.9+ with standard `tkinter`:
```bash
# Run Problem 1
python problem1_rasterizer.py

# Run Problem 2 (and Extra Credit Ellipse)
python problem2_best_fit.py