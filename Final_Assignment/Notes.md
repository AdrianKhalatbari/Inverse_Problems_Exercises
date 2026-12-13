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