## Task 1a – Discretization of the Integral Operator

**Objective:** Construct the forward matrix $A_N$ for the numerical differentiation problem.

**Method:** Approximate the integral using the composite trapezoidal rule and express the discretized problem as

$$
\mathbf{g} \approx A_N \mathbf{f},
\qquad A_N \in \mathbb{R}^{N \times (N+1)}.
$$

Implement `formA(N)` to construct this matrix.

**Key idea:** Transform a continuous integral equation into a linear matrix-vector problem, which can later be inverted to recover the derivative.

**Reference:** Week 1 — Lecture notes, §1.2, p. 5, Eq. (2).

### From CODE
#### Matrix Dimensions

- $N+1$ columns: The number of grid points at which the function $f$ is evaluated.
- $N$ rows: The number of integral values to be computed. The integral at the initial point is already zero.

#### Trapezoidal Weights

- **First point ($h/2$):** Belongs to only one trapezoid.
- **Interior points ($h$):** Each point is shared by two adjacent trapezoids.
- **Last point ($h/2$):** Belongs to only one trapezoid.