# Quantum PDE Solver – Schrödinger Equation (Finite Difference Method)

## Overview

This project implements a numerical solver for the time-independent Équation de Schrödinger in one spatial dimension.
The approach is based on a spatial discretization using the **finite difference method**, leading to a matrix eigenvalue problem.

---

## Mathematical Formulation

We consider the stationary Schrödinger equation:

$$
H \Psi(x) = E \Psi(x)
$$

where the Hamiltonian operator is given by:

$$
H = -\frac{\hbar^2}{2m} \frac{d^2}{dx^2} + V(x)
$$

We consider the case of the Harmonic potential:

$$
V(x) = \frac{1}{2}m\omega^2x^2
$$

---

## Numerical Method

The spatial domain is discretized on a uniform grid (a,b) with N+1 points:

$$
x_i = a + i \Delta x
$$

Where $\Delta x = \frac{b-a}{N}$.

The second derivative is approximated using a central finite difference scheme:

$$
\frac{d^2 \Psi}{dx^2}(x_i) \approx \frac{\Psi_{i+1} - 2\Psi_i + \Psi_{i-1}}{\Delta x^2}
$$

We consider $\Psi_i = \Psi(x_i)$ the eigenvector of the Schrodinger equation. This transforms the continuous problem into a discrete eigenvalue problem:

$$
H_{\text{discrete}}  \Psi_i = E \Psi_i
$$


---

## Implementation Details

* Discretization: second-order finite differences
* Matrix structure: tridiagonal Hamiltonian
* Solver: numerical diagonalization using standard linear algebra routines (Scipy)
* Boundary conditions: Fixed boundary conditions (=0), we suppose an infinite potential at the boundary (energie far larger than the eigenvalues)

---

## Features

* Computation of eigenvalues (energy levels)
* Computation of eigenvectors (wavefunctions)
* Visualization of eigenstates & Comparison with five analytical solutions.
* Convergence of the eigenvalues to their theoretical values by discretization of space

---

## Example

The code can be applied to:

* Infinite potential well
* Ricker/Mexican hat potential
* Custom potentials

---

## Possible Extensions

* Time-dependent Schrödinger equation (Crank–Nicolson scheme)
* Optimization using sparse matrix methods

---

## References

* Standard quantum mechanics textbooks
* Numerical methods for partial differential equations
