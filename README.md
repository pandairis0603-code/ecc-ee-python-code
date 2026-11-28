# Python Programs for the Mathematics Extended Essay

This repository contains the four Python programs accompanying the essay *Mathematical Analysis and Simulation of Elliptic Curve Cryptography*.

## Files

- `code1_scalar_multiplication.py` — visualises point addition and double-and-add scalar multiplication on the real curve `y^2 = x^3 - x + 3`.
- `code2_key_exchange.py` — visualises the four stages of an ECDH key exchange using the same real-valued curve as a geometric illustration.
- `code3_encryption_complexity.py` — counts the operations for one scalar multiplication by `a` and `b`, then calculates the full ECDH exchange count `N_total = 2(N_a + N_b)`.
- `code4_decryption_complexity.py` — a conceptual visualisation inspired by Pollard's Rho, using real-number curve arithmetic.

## Mathematical scope and limitations

Programs 1 and 2 use a curve over the real numbers for geometric illustration. They are not implementations of practical ECC over a finite field.

Program 3 counts double-and-add point-operation steps; it does not perform elliptic-curve point arithmetic. `N_a` and `N_b` each count one scalar multiplication. The factor of 2 in `N_total = 2(N_a + N_b)` accounts for both public-key generation and shared-secret derivation by Alice and Bob.

Program 4 is a conceptual illustration only. It is **not** a valid implementation of Pollard's Rho for the ECDLP over a finite elliptic-curve group. It uses real-number arithmetic rather than arithmetic modulo a prime, and its walk/collision logic should not be interpreted as a working cryptanalytic attack or as experimental verification of the theoretical complexity.

## Requirements

Python 3 is required. The programs use NumPy, Matplotlib, and (for Program 3) SciPy.

Install the packages, if needed, with:

```bash
python -m pip install numpy matplotlib scipy
```

Run a program from a terminal with, for example:

```bash
python code1_scalar_multiplication.py
```

## Attribution

The programs were developed and refined with assistance from generative AI tools. The specific contributions of each tool are acknowledged in the accompanying essay's methodology and references. The code should be checked against the mathematical derivations and the stated limitations before being used.
