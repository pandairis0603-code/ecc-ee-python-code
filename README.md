[README.md](https://github.com/user-attachments/files/35542020/README.md)
# Python Programs for the Mathematics Extended Essay

This repository contains the Python programs developed for the investigation *Mathematical Analysis and Simulation of Elliptic Curve Cryptography*. Together, the programs support the essay's two connected lines of investigation: the efficiency of legitimate elliptic-curve scalar multiplication and ECDH key exchange, and the computational difficulty of solving the Elliptic Curve Discrete Logarithm Problem (ECDLP).

## Project structure

| File | Corresponding appendix | Purpose |
|---|---|---|
| `code1_scalar_multiplication.py` | Appendix C | Allows the user to enter a positive integer scalar, carries out double-and-add scalar multiplication, records intermediate points and point-operation counts, and visualises the resulting multiples on the curve. |
| `code2_key_exchange.py` | Appendix D | Illustrates the four stages of an ECDH-style exchange: agreement on the curve and base point, generation of public keys, exchange of public keys, and independent derivation of the same shared secret by Alice and Bob. It also reports the point-operation counts for the calculations. |
| `code3_encryption_complexity.py` | Appendix E | Systematically examines values of `c = a + b`, searches the positive integer pairs `(a, b)` for the maximum full-exchange operation count, records `N_a`, `N_b` and `N_total`, and plots the results with a logarithmic regression. |
| `code4_decryption_complexity.py` | Appendix F | Produces the visual material used to explain the Pollard's Rho idea, including the public information available to an attacker, the partition rule, the walk, cycle detection and collision-based algebraic recovery. It also records the point additions in this illustrative run. |
| `code5_complexity_comparison.py` | Appendix G | Brings the two sides of the investigation together quantitatively. It tabulates the full ECDH operation counts and Pollard's Rho expected-cost estimates, plots their growth trends, and extends the comparison to key bit-lengths up to 256 bits. |

## How the programs fit together

### 1. Legitimate key generation and exchange — Appendices C–E

Appendix C explores the underlying point operations and the double-and-add method. Appendix D applies scalar multiplication to the stages of an ECDH-style key exchange. Appendix E then generalises the worked example: for each sampled value of `c = a + b`, it finds the pair `(a, b)` that produces the largest operation count and examines how the count changes as `c` increases.

In Appendix E, `N_a` and `N_b` each represent the number of point operations in one scalar multiplication. The full exchange count is defined consistently as:

```text
N_total = 2(N_a + N_b)
```

The factor of 2 accounts for both public-key generation and shared-secret derivation by Alice and Bob.

### 2. Pollard's Rho and the attack-side comparison — Appendices F–G

Appendix F provides a step-by-step visual explanation of the Pollard's Rho approach. It shows how a walk is constructed, how two sequences can meet at a collision, and how the associated coefficients lead to an equation for the unknown scalar. The program also logs the point additions in its illustrative small example.

Appendix G has a different role: it is the quantitative comparison program. It calculates the expected Pollard's Rho group-operation estimate from the standard square-root complexity, approximately `2^(n/2)` for an `n`-bit subgroup order, and compares this growth with the ECDH operation counts. It includes a 256-bit reference, for which the expected generic Pollard's Rho work is approximately `2^128` group operations.

The small `c`-range comparison uses the bit-length of `c` as a proxy to display the relative growth trends on a shared horizontal axis. The bit-length figure separately presents the theoretical scaling directly from 1 to 256 bits. The Pollard's Rho values are expected-cost estimates from the complexity model, rather than a claim that a 256-bit attack was executed.

## Mathematical setting

The geometric programs in Appendices C, D and F use the real curve

```text
y^2 = x^3 - x + 3
```

with base point `P = (1, sqrt(3))` to make the group operations and the ideas behind the algorithms visible. These visual examples accompany the mathematical discussion; the complexity comparison in Appendix G uses the theoretical operation-count model for an elliptic-curve subgroup.

## Requirements

- Python 3
- NumPy
- Matplotlib
- SciPy (used for regression in Appendices E and G)

Install the dependencies with:

```bash
python -m pip install numpy matplotlib scipy
```

## Running a program

Run a script from the repository directory. For example:

```bash
python code1_scalar_multiplication.py
python code2_key_exchange.py
python code3_encryption_complexity.py
python code4_decryption_complexity.py
python code5_complexity_comparison.py
```

The programs open Matplotlib figures and save their generated figures in the current working directory. Appendix C also prompts the user to enter a scalar.

## AI-use acknowledgement

The programs were developed iteratively with assistance from generative AI tools. The mathematical aims, requirements, test cases, review of outputs and subsequent adjustments were directed by the student. The relevant AI contributions are acknowledged in the accompanying Extended Essay's methodology and reference list. This repository provides the English-commented program files corresponding to Appendices C–G.
