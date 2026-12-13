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

