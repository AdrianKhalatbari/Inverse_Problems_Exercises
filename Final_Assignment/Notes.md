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

## Task 1b – SVD and Moore–Penrose Pseudoinverse

#### Singular Value Decomposition (SVD)

SVD decomposes a matrix into three matrices:

$$
A = U\Sigma V^T
$$

- $U$: Left singular vectors, representing directions in the data space.
- $V$: Right singular vectors, representing directions in the solution space.
- $\Sigma$: Diagonal matrix containing the singular values in descending order.

For $N=80$, the full SVD dimensions are:

| Matrix | Dimensions |
|---|---|
| $A$ | $80 \times 81$ |
| $U$ | $80 \times 80$ |
| $\Sigma$ | $80 \times 81$ |
| $V^T$ | $81 \times 81$ |

#### Meaning of Singular Values

Singular values describe how strongly the forward operator transfers information from the solution space to the data space.

$$
Av_j = \sigma_j u_j
$$

- Large singular values: More information is preserved.
- Small singular values: Less information is preserved, making reconstruction more difficult.
- Zero singular values: Information is completely lost in the corresponding direction.

#### Moore–Penrose Pseudoinverse

Since $A$ is not square, we cannot calculate its ordinary inverse.

Instead, we use the pseudoinverse:

$$
A^\dagger = V\Sigma^\dagger U^T
$$

To construct $\Sigma^\dagger$, transpose $\Sigma$ and replace each nonzero singular value with its reciprocal ($1/\sigma_j$). Zero entries remain zero.

The pseudoinverse allows us to recover an estimate of the unknown solution:

$$
\mathbf{f}^\dagger = A^\dagger \mathbf{g}
$$

#### Minimum-Norm Least-Squares Solution

We have 80 measurements but 81 unknowns. Since our matrix has full row rank, there are infinitely many solutions.

The pseudoinverse selects the solution with the smallest Euclidean norm among all least-squares solutions.

For example, consider:

$$
f_1 + f_2 = 4
$$

Possible solutions include $(0,4)$, $(1,3)$, and $(2,2)$.

The minimum-norm solution is $(2,2)$ because it has the smallest Euclidean norm.

#### Ill-Posedness and Noise Amplification

In the forward problem, we multiply by singular values.
In the inverse problem, we divide by them:

$$
\mathbf{f}^\dagger =
\sum_{j=1}^{80}
\frac{u_j^T\mathbf{g}}{\sigma_j}v_j
$$

Small singular values amplify noise in the corresponding
data components.

For example, if the noise component is $0.05$:

| Singular value | Amplified error |
|---|---|
| $1$ | $0.05$ |
| $0.1$ | $0.5$ |
| $0.01$ | $5$ |
| $0.001$ | $50$ |

**Key idea:** Small measurement errors can cause large reconstruction
errors. This instability is the main reason why regularization
is needed.

**Reference:** Week 1 — Lecture notes, §1.2, pp. 4–6;
Appendices A–B, pp. 48–50.

#### Moore–Penrose Pseudoinverse Workflow

```mermaid
flowchart TD
    A["Forward Matrix<br/>A (80 × 81)"]
    B["Singular Value Decomposition<br/>A = UΣVᵀ"]
    C["Identify numerically nonzero singular values<br/>σⱼ > tolerance"]
    D["Invert nonzero singular values<br/>σⱼ → 1/σⱼ"]
    E["Moore–Penrose Pseudoinverse<br/>A† = VΣ†Uᵀ<br/>(81 × 80)"]

    A --> B --> C --> D --> E
```

## Task 1c – Noise-Free and Noisy Data

The objective is to simulate a real measurement experiment.
We first generate exact data and then add noise to investigate
how sensitive the inverse problem is to measurement errors.

In an ideal experiment, measurements are exact. In reality,
measurements usually contain errors.

#### 1. Ground Truth

The ground truth function represents the exact function used
to generate noise-free data.

$$
g(t)=\sin(kt)e^{\sin((k+2)t)}
$$

The parameter $k$ is determined by the student number.

#### 2. Sampling

Since computers work with discrete values, we sample the
continuous function at $N=80$ equally spaced measurement points.

$$
t_j=\frac{j\pi}{N}, \qquad j=1,\ldots,N
$$

The exact data are obtained by evaluating $g$ at these points:

$$
y_j=g(t_j)
$$

#### 3. Gaussian Noise

Gaussian noise is used to simulate random measurement errors.

$$
\eta_j \sim \mathcal{N}(0,\sigma^2)
$$

- Mean ($\mu=0$): The noise has no systematic bias.
- Standard deviation ($\sigma=0.05$): Controls the noise intensity.
- Variance ($\sigma^2=0.0025$): Measures the spread of the noise.

A larger standard deviation produces more dispersed noise values.

#### 4. Random Seed

The student number is used as a random seed to ensure reproducibility,
allowing us to generate the same random noise when repeating
the experiment under the same conditions.

#### 5. Adding Noise to the Data

We add noise to simulate realistic measurement errors and study
their effect on the inverse solution.

An independent Gaussian noise sample is generated for each
measurement and added to the exact data:

$$
y^\delta = y + \eta
$$

- $y$: Exact data.
- $\eta$: Measurement noise.
- $y^\delta$: Noisy data.

#### 6. Euclidean Norm

The Euclidean norm measures the overall magnitude of a vector.

$$
\|v\|_2=\sqrt{\sum_{j=1}^{N}v_j^2}
$$

In this task, we calculate three norms:

- $\|y\|_2$: Magnitude of the exact data.
- $\|y^\delta\|_2$: Magnitude of the noisy data.
- $\|\eta\|_2$: Magnitude of the added noise.

These values help us understand the noise level relative
to the original data.

#### 7. Standard Deviation vs. Noise Norm

- Standard deviation ($\sigma$): Describes the noise intensity
  of each individual measurement.
- Noise norm ($\|\eta\|_2$): Measures the total magnitude of
  the generated noise vector.

The theoretical root-mean-square noise norm is:

$$
\sqrt{\mathbb{E}[\|\eta\|_2^2]}
=\sigma\sqrt{N}
=0.05\sqrt{80}
\approx 0.4472
$$

The actual noise norm must be calculated from the generated
noise vector.

This is a useful theoretical reference, not an additional
requirement of Task 1c.

**Key idea:** Generate realistic measurement data to investigate
noise amplification and the need for regularization in the
following tasks.

**Reference:** Week 1 — Lecture notes, §1.1–1.2, pp. 3–6.

### From CODE
#### Measurement Points

```python
t = np.linspace(0.0, np.pi, N + 1)[1:]
```

- `np.linspace(0.0, np.pi, N + 1)` generates 81 equally spaced points in $[0,\pi]$.
- `[1:]` removes the first element ($t_0=0$), leaving 80 measurement points.
- The first point is excluded because $g(0)=0$ is already known and does not need to be measured.

#### Noise Intensity

```python
sigma = 0.05
```

The standard deviation ($\sigma$) controls the spread of measurement errors around zero. A larger $\sigma$ means stronger noise.

Note: $\sigma=0.05$ does not mean 5% relative noise.

#### Task 1c – Workflow

```mermaid
flowchart TD
    A["Define ground truth: g(t)"]
    B["Create measurement points: t"]
    C["Generate exact data: y_clean"]
    D["Generate Gaussian noise: eta"]
    E["Noisy data: y_noisy = y_clean + eta"]
    F["Calculate the three Euclidean norms"]

    A --> B --> C --> E --> F
    D --> E
```

## Task 1d – Minimum-Norm Solutions

The objective is to reconstruct the derivative of the original
function using both noise-free and noisy data, and investigate
the instability of the inverse problem.

#### 1. Forward vs. Inverse Problem

| Forward Problem | Inverse Problem |
|---|---|
| Integration | Differentiation |
| Given the original function | Given the measured data |
| $y \approx Af$ | $f^\dagger=A^\dagger y$ |
| 81 unknown values → 80 measurements | 80 measurements → 81 reconstructed values |

#### 2. Analytical Derivative

The analytical derivative is calculated using the Product Rule
and Chain Rule.

Given:

$$
g(t)=\sin(kt)e^{\sin((k+2)t)}
$$

The true derivative is:

$$
g'(t)=e^{\sin((k+2)t)}
\left[k\cos(kt)+(k+2)\sin(kt)\cos((k+2)t)\right]
$$

The analytical derivative serves as the ground truth for
evaluating the quality of the reconstructions.

#### 3. Inverse Reconstruction

We use the Moore–Penrose pseudoinverse calculated in Task 1b
to reconstruct the derivative.

$$
f^\dagger=A^\dagger y
$$

| Reconstruction | Formula |
|---|---|
| Noise-free | $f^\dagger_{\text{clean}}=A^\dagger y_{\text{clean}}$ |
| Noisy | $f^\dagger_{\text{noisy}}=A^\dagger y_{\text{noisy}}$ |

Both reconstructions use the same pseudoinverse but different
input data.

#### 4. Minimum-Norm Solution

Since $A$ has 80 rows, 81 columns, and full row rank,
the system has infinitely many solutions.

The pseudoinverse selects the solution with the smallest
Euclidean norm:

$$
f^\dagger=\underset{Af=y}{\arg\min}\|f\|_2
$$

For example, the equation $x_1+x_2=4$ has infinitely many
solutions, but $(2,2)$ is the minimum-norm solution.

#### 5. Discretization Error

Even with noise-free data, the reconstructed derivative
may differ from the analytical derivative because:

- The trapezoidal rule approximates the integration operator.
- The minimum-norm solution is not necessarily the true solution.
- Information in the null space cannot be recovered from the data.

#### 6. Noise Amplification

Applying the pseudoinverse to noisy data gives:

$$
f^\dagger_{\text{noisy}}
=A^\dagger y_{\text{clean}}+A^\dagger\eta
$$

The propagated noise is:

$$
A^\dagger\eta
=\sum_{j=1}^{80}\frac{u_j^T\eta}{\sigma_j}v_j
$$

Small singular values amplify the corresponding noise components.

For our matrix:

$$
\sigma_{\min}\approx0.000381
$$

The maximum noise amplification factor is approximately:

$$
\frac{1}{\sigma_{\min}}\approx2625
$$

#### 7. Ill-Posedness

Small measurement errors can cause large reconstruction errors.

The continuous inverse problem is ill-posed, while its
discretized version is ill-conditioned.

This explains why regularization is needed to obtain
more stable reconstructions from noisy data.

#### 8. Dimension Alignment

| Variable | Shape |
|---|---:|
| Measurement points | 80 |
| Noise-free data | 80 |
| Noisy data | 80 |
| Pseudoinverse | 81 × 80 |
| Reconstructed derivative | 81 |

The reconstruction includes the point $t_0=0$, whereas
the measurement grid starts at $t_1$.

Therefore, we exclude the first reconstructed value when
plotting against the measurement points.

#### 9. Task 1d – Workflow

```mermaid
flowchart TD
    A["Ground Truth: g(t)"] --> B["Analytical derivative: g'(t)"]
    C["Clean data"] --> D["Minimum-norm reconstruction"]
    E["Noisy data"] --> F["Minimum-norm reconstruction"]
    H["Moore–Penrose pseudoinverse"] --> D
    H --> F
    B --> G["Plot and compare"]
    D --> G
    F --> G
    G --> I["Observe noise amplification"]
    I --> J["Understand the need for regularization"]
```

**Key idea:** A mathematically correct pseudoinverse does not
necessarily produce an accurate reconstruction from noisy data.

**Reference:** Week 1 — Lecture notes, §1.1–1.2, pp. 3–6;
§2.1, p. 9; Appendix B, pp. 49–50.

## Task 1e – Truncated Singular Value Decomposition (TSVD)

The objective is to reduce noise amplification and obtain
a more stable reconstruction using Truncated SVD (TSVD)
as a regularization method.

TSVD uses the existing SVD decomposition and excludes small
singular values that strongly amplify measurement noise.

#### 1. Truncated SVD (TSVD)

Unlike the standard pseudoinverse, TSVD excludes small singular
values that strongly amplify measurement noise.

$$
A_\tau^\dagger=V\Sigma_\tau^\dagger U^T
$$

The truncated inverse singular values are defined as:

$$
(\Sigma_\tau^\dagger)_{jj}=
\begin{cases}
1/\sigma_j & \sigma_j>\tau\\
0 & \sigma_j\leq\tau
\end{cases}
$$

The threshold $\tau$ is the regularization parameter.

#### 2. Truncation Thresholds

The assignment requires four different thresholds:

| Case | Threshold | Retained singular values |
|---|---:|---|
| I | 0.0003 | $\sigma_j>0.0003$ |
| II | 0.003 | $\sigma_j>0.003$ |
| III | 0.03 | $\sigma_j>0.03$ |
| IV | 0.3 | $\sigma_j>0.3$ |

Since the smallest singular value is approximately 0.000381,
the first threshold does not remove any singular values.
Therefore, it produces the same noisy reconstruction as Task 1d.

#### 3. Regularized Reconstruction

For each threshold, reconstruct the derivative using the
truncated pseudoinverse:

$$
f_\tau=A_\tau^\dagger y_{\text{noisy}}
$$

All four reconstructions must use the same noisy data
generated in Task 1c.

#### 4. Plotting and Comparison

Plot five curves in a single figure:

- Ground truth derivative.
- Four TSVD reconstructions, one for each threshold.

Exclude the first reconstructed component when plotting
to align the reconstructions with the measurement grid.

#### 5. Regularization Trade-off

Increasing the threshold reduces noise amplification but
may also remove useful information.

| Threshold | Noise amplification | Information loss |
|---|---|---|
| Small | High | Low |
| Moderate | Reduced | Moderate |
| Large | Low | High |

This is known as the bias–variance trade-off.

The goal is to find a balance between noise reduction
and information preservation.

#### 6. Task 1e – Workflow

```mermaid
flowchart TD
    A["Existing SVD: U, Σ, Vᵀ"]
    B["Define four truncation thresholds"]
    C["Discard singular values ≤ threshold"]
    D["Construct truncated pseudoinverse"]
    E["Existing noisy data"]
    F["Compute four TSVD reconstructions"]
    G["Ground truth derivative"]
    H["Plot all five curves"]
    I["Compare reconstruction quality"]

    A --> C
    B --> C --> D --> F
    E --> F
    F --> H
    G --> H
    H --> I
```

**Key idea:** Regularization improves reconstruction stability
by sacrificing some information to reduce noise amplification.

**Reference:** Lecture notes, §1.2, pp. 6;
§2.2 – Truncated SVD, p. 12.

---
---
---
---
---
### Task 2a – Construction of the Forward Operator

The objective is to discretize the modified heat equation
and construct a matrix that maps the initial heat distribution
to the final heat distribution.

#### 1. Modified Heat Equation

$$
\frac{\partial u}{\partial t}
=\frac{\partial^2u}{\partial x^2}-u
$$

- $\partial_t u$: Temperature change over time.
- $\partial_{xx}u$: Heat diffusion.
- $-u$: Additional damping.

#### 2. Initial and Boundary Conditions

Initial condition:

$$
u(x,0)=f(x)
$$

Dirichlet boundary conditions:

$$
u(0,t)=u(\pi,t)=0
$$

| Boundary Condition | Fixed Quantity |
|---|---|
| Dirichlet | Function value |
| Neumann | Derivative value |

#### 3. Spatial Discretization

Divide the interval $[0,\pi]$ into $N=99$ intervals.

$$
h=\frac{\pi}{N},\qquad x_j=jh
$$

- Total grid points: 100.
- Interior points: 98.
- Measurement points: 99.

The discrete temperature is represented by:

$$
U_j(t)=u(x_j,t)
$$

#### 4. Finite Difference Method

Approximate the second spatial derivative using the
central finite difference formula:

$$
\partial_{xx}u(x_j,t)\approx
\frac{U_{j-1}-2U_j+U_{j+1}}{h^2}
$$

#### 5. Conversion of PDE to ODE

Substitute the finite difference approximation into the PDE
at the interior grid points:

$$
\frac{dU_j}{dt}
=\frac{U_{j-1}}{h^2}
+\left(-\frac{2}{h^2}-1\right)U_j
+\frac{U_{j+1}}{h^2}
$$

The resulting system can be written in matrix form:

$$
\frac{dU}{dt}=BU
$$

#### 6. Tridiagonal Matrix

The interior matrix contains three nonzero diagonals:

| Diagonal | Value |
|---|---|
| Main diagonal | $-2/h^2-1$ |
| Upper diagonal | $1/h^2$ |
| Lower diagonal | $1/h^2$ |

The additional $-1$ comes from the damping term in the PDE.

Boundary handling requires special attention because
the assignment includes $x_N=\pi$ in the state vector,
although its temperature is fixed at zero.

#### 7. Matrix Exponential

The solution of the ODE system is:

$$
U(t)=e^{tB}F
$$

At the final time $T=0.1$:

$$
U(T)=e^{TB}F
$$

Use `scipy.linalg.expm()` to calculate the matrix exponential.

#### 8. Forward Operator

Define the forward operator as:

$$
A=e^{TB}
$$

The final discrete forward model is:

$$
U(T)=AF
$$

| Matrix / Vector | Dimensions |
|---|---|
| B | 99 × 99 |
| A | 99 × 99 |
| F | 99 × 1 |
| U(T) | 99 × 1 |

#### 9. Task 2a – Workflow

```mermaid
flowchart TD
    A["Modified Heat Equation"]
    B["Define spatial grid"]
    C["Apply Dirichlet boundary conditions"]
    D["Approximate second derivative using finite differences"]
    E["Convert PDE to ODE system"]
    F["Construct tridiagonal matrix B"]
    G["Compute matrix exponential: A = exp(TB)"]
    H["Forward model: U(T) = AF"]

    A --> B --> C --> D --> E --> F --> G --> H
```

**Key idea:** Convert a continuous PDE into a discrete linear
forward model that can later be used to solve the inverse problem.

**Reference:** Week 1 — Lecture notes, §1.3,
Inverse Heat Equation, pp. 6–8.

### From CODE:

#### Interior Points

```python
x_interior = x[1:-1]
```

Slicing removes the first and last elements of the spatial grid.

$$
x_{\text{interior}}=[x_1,x_2,\ldots,x_{98}]
$$

This leaves 98 interior points.

**Why do we need interior points?**

The heat equation is discretized using the Finite Difference Method
at the interior points because the temperature at the boundary
points is already known.

#### Boundary Points

```python
x_boundary = x[[0, -1]]
```

Selects the first and last elements of the spatial grid.

$$
x_{\text{boundary}}=[0,\pi]
$$

**Why do we need boundary points?**

Boundary points are identified separately to correctly apply
the Dirichlet boundary conditions:

$$
u(0,t)=u(\pi,t)=0
$$

Their temperature values are fixed and do not need to be solved
using the heat equation.

Separating interior and boundary points helps construct
the discrete forward operator correctly.

#### Difference Between Matrix B and Matrix A

| Matrix | Purpose | Mathematical Representation |
|---|---|---|
| $B$ | Describes the instantaneous rate of temperature change. | $\frac{dU}{dt}=BU$ |
| $A$ | Maps the initial temperature distribution directly to the final temperature distribution. | $U(T)=AF$ |

The forward operator $A$ is obtained from $B$ using the matrix exponential:

$$
A=e^{TB}
$$

**Key idea:** Matrix $B$ describes how temperature changes over time,
while matrix $A$ describes the overall effect of heat evolution
from the initial time to the final time $T$.


## Task 2c (First) – Measurement Data and Reference Function

The objective is to visualize the provided noisy measurements
and the reference initial heat distribution before solving
the inverse problem.

#### 1. Measurement Data

The assignment provides two noisy datasets, $y_1$ and $y_2$,
representing the final temperature distributions at $T=0.1$.

Both datasets are plotted together using `x[1:]`, which
contains 99 measurement points.

The two datasets are very similar, with a maximum pointwise
difference of 0.032.

#### 2. Reference Initial Heat Distribution

At least one dataset corresponds to the following initial
temperature distribution:

$$
f(x)=\frac{1}{10}x(3x-\pi)(4x-3\pi)(x-\pi)
$$

The reference function satisfies the Dirichlet boundary conditions:

$$
f(0)=f(\pi)=0
$$

It is plotted separately using all 100 spatial grid points
and will serve as a reference for evaluating the reconstructions.

#### 3. Information Loss

Heat diffusion smooths the initial temperature distribution
and suppresses fine details over time.

Therefore, similar final temperature distributions do not
necessarily imply similar initial temperature distributions.

#### 4. Workflow

```mermaid
flowchart TD
    A["Provided noisy data: y1 and y2"]
    B["Select 99 measurement points"]
    C["Plot both datasets together"]
    D["Define reference function f(x)"]
    E["Evaluate at all 100 grid points"]
    F["Plot reference function separately"]

    A --> B --> C
    D --> E --> F
```

**Key idea:** Heat diffusion causes information loss, making
the reconstruction of the initial temperature distribution
an ill-posed inverse problem.

No inverse reconstruction or regularization is performed
at this stage.

## Task 2c (Second) – Tikhonov Regularization

The objective is to reconstruct the initial heat distributions
from two noisy datasets using Tikhonov Regularization and
select appropriate regularization parameters using the
Morozov Discrepancy Principle.

#### 1. Why Regularization Is Needed

The forward model is:

$$
y=AF+\eta
$$

Heat diffusion suppresses fine details of the initial temperature
distribution. Direct inversion strongly amplifies measurement noise.

Regularization is used to obtain a more stable reconstruction.

#### 2. Tikhonov Regularization

Tikhonov Regularization minimizes the following objective function:

$$
J_\alpha(F)=\|AF-y\|_2^2+\alpha\|F\|_2^2
$$

| Term | Purpose |
|---|---|
| $\|AF-y\|_2^2$ | Data Fidelity Term |
| $\alpha\|F\|_2^2$ | Regularization Term |
| $\alpha$ | Regularization Parameter |

#### 3. Data Fidelity Term

$$
\|AF-y\|_2^2
$$

Measures how closely the predicted data ($AF$) match the
measured data ($y$).

A smaller value means a better fit to the measurements,
but fitting noisy data too closely can lead to overfitting.

#### 4. Regularization Term

$$
\alpha\|F\|_2^2
$$

Penalizes solutions with excessively large norms and helps
control noise amplification.

This is called **Zero-Order Tikhonov Regularization** because
it penalizes the solution itself rather than its derivatives.

#### 5. Regularization Parameter

The parameter $\alpha$ controls the balance between
data fidelity and regularization.

| Alpha | Data Fitting | Regularization |
|---|---|---|
| Small | Strong | Weak |
| Moderate | Balanced | Balanced |
| Large | Weak | Strong |

- Too small: Noise amplification (Underregularization).
- Too large: Information loss (Overregularization).

This balance is known as the **Bias–Variance Trade-off**.

#### 6. Mathematical Derivation of the Tikhonov Solution

Minimize the objective function:

$$
F_\alpha=\arg\min_F J_\alpha(F)
$$

Calculate the gradient:

$$
\nabla J_\alpha(F)=2A^T(AF-y)+2\alpha F
$$

Set the gradient equal to zero:

$$
A^TAF-A^Ty+\alpha F=0
$$

Rearrange to obtain the normal equations:

$$
(A^TA+\alpha I)F_\alpha=A^Ty
$$

The unconstrained Tikhonov solution is:

$$
F_\alpha=(A^TA+\alpha I)^{-1}A^Ty
$$

In Python, use `np.linalg.solve()` instead of explicitly
calculating the matrix inverse.

#### 7. TSVD vs. Tikhonov Regularization

Both methods reduce noise amplification but use different
filtering strategies.

| Property | TSVD | Tikhonov |
|---|---|---|
| Filtering | Hard filtering | Soft filtering |
| Small singular-value components | Removed | Gradually suppressed |
| Parameter | Threshold $\tau$ | Parameter $\alpha$ |

The standard pseudoinverse uses the coefficient:

$$
\frac{1}{\sigma_j}
$$

Tikhonov replaces it with:

$$
\frac{\sigma_j}{\sigma_j^2+\alpha}
$$

Therefore, small singular values no longer cause
uncontrolled noise amplification.

#### 8. Residual

The residual is the difference between the predicted
and measured data.

$$
r=AF_\alpha-y
$$

The residual norm is:

$$
r(\alpha)=\|AF_\alpha-y\|_2
$$

| Quantity | Formula |
|---|---|
| Residual norm | $\|AF_\alpha-y\|_2$ |
| Reconstruction error | $\|F_\alpha-F_{\text{true}}\|_2$ |

The residual can be calculated without knowing the true solution.

#### 9. Morozov Discrepancy Principle

The Morozov Discrepancy Principle selects the regularization
parameter based on the noise level.

The idea is to avoid fitting the measurements more accurately
than the noise level justifies.

$$
\|AF_\alpha-y\|_2\approx\delta
$$

For this assignment:

$$
\sigma=0.01,\qquad N=99
$$

The theoretical root-mean-square noise norm is:

$$
\delta=\sigma\sqrt{N}
=0.01\sqrt{99}
\approx0.099499
$$

Increasing $\alpha$ generally increases the residual norm.

#### 10. Selecting Alpha

The assignment provides 20 logarithmically spaced
candidate parameters:

```python
alphas = np.logspace(-1, -6, num=20)
```

For each candidate alpha:

1. Compute the Tikhonov solution.
2. Calculate the residual norm.
3. Compare the residual norm with the target noise level.

Select the parameter that approximately satisfies
the Morozov Discrepancy Principle:

$$
\alpha_*=\arg\min_\alpha
\left|\|AF_\alpha-y\|_2-\delta\right|
$$

Refine the parameter search if necessary.

The parameter selection is performed separately for
the datasets `y1` and `y2`.

#### 11. Dirichlet Boundary Conditions

The reconstructed initial temperature must satisfy:

$$
f(0)=f(\pi)=0
$$

Our 99-component state includes 98 interior values and
the right boundary value.

The right boundary component must remain zero:

$$
F_{99}=0
$$

To enforce this constraint, use the interior columns
of the forward operator:

$$
A_{\text{int}}=A[:,\,0:98]
$$

Solve the Tikhonov problem for the 98 interior unknowns:

$$
(A_{\text{int}}^TA_{\text{int}}+\alpha I_{98})
F_{\text{int}}=A_{\text{int}}^Ty
$$

Append the zero boundary value to obtain the full
99-component reconstruction.

All 99 measurements must be included in the residual
calculation, including the noisy right boundary observation.

Note: This constrained formulation is our implementation
choice to preserve the physical boundary conditions.

#### 12. Workflow

```mermaid
flowchart TD
    A["Existing forward operator A"]
    B["Noisy datasets y1 and y2"]
    C["Tikhonov functional"]
    D["Candidate alpha values"]
    E["Solve Tikhonov system for each alpha"]
    F["Calculate residuals"]
    G["Noise level: δ = 0.0995"]
    H["Morozov discrepancy principle"]
    I["Select optimal alpha for each dataset"]
    J["Final reconstructions"]
    K["Compare with reference function"]

    A --> C
    B --> C
    C --> E
    D --> E
    E --> F
    F --> H
    G --> H
    H --> I --> J --> K
```

#### 13. Implementation Steps

| Step | Description |
|---:|---|
| 1 | Mathematical Derivation of Tikhonov Regularization |
| 2 | Implementation of Tikhonov Solver |
| 3 | Regularization Parameters and Noise Level |
| 4 | Morozov Discrepancy Principle |
| 5 | Final Reconstruction of Both Datasets |
| 6 | Plotting and Comparison of Results |
| 7 | Verification and Conclusion |

**Key idea:** Tikhonov Regularization provides a stable
reconstruction, while the Morozov Discrepancy Principle
provides a method for selecting the regularization parameter.

**Reference:** Week 2 — Lecture notes, §2.1–2.3, pp. 9–14.

### From Code:
#### Implementation of the Tikhonov Solver

The solver reconstructs the initial heat distribution for
a given dataset $y$ and regularization parameter $\alpha$.

1. Flatten the measurement data into a one-dimensional array.
2. Remove the last column of $A$ to enforce the zero boundary condition.
3. Construct the Tikhonov normal equations:

$$
(M^TM+\alpha I)z_\alpha=M^Ty
$$

4. Solve the system using `np.linalg.solve()` instead of
   explicitly computing the matrix inverse.
5. Append a zero boundary value to obtain the full reconstruction.
6. Calculate the residual norm using all 99 measurements:

$$
r(\alpha)=\|AF_\alpha-y\|_2
$$

| Output | Description |
|---|---|
| `F` | Reconstructed initial temperature (99 values) |
| `residual_norm` | Difference between predicted and measured data, measured in the Euclidean norm |

#### Solver Workflow

```mermaid
flowchart TD
    A["Inputs: A, y, alpha"]
    B["Flatten measurement data"]
    C["Remove boundary column from A"]
    D["Construct Tikhonov normal matrix"]
    E["Solve for 98 interior values"]
    F["Append zero boundary value"]
    G["Calculate residual norm"]
    H["Return reconstruction and residual norm"]

    A --> B --> C --> D --> E --> F --> G --> H
```

**Key idea:** The solver computes a regularized reconstruction
for a given $\alpha$. The residual norm will be used later
to select an appropriate $\alpha$ using the Morozov
Discrepancy Principle.