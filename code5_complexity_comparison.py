"""
ECC Efficiency and Security: Quantitative Complexity Comparison

Appendix G (Code 5)

This program brings together the operation counts from the ECDH key-exchange
analysis and the expected group-operation cost of Pollard's Rho for the ECDLP.

Part 1 — ECDH key exchange
    For each c = a + b (10, 20, ..., 1000), find the positive integer pair
    (a, b) that maximises the full exchange count:

        N_total = 2(N_a + N_b)

    N_a and N_b each count the double-and-add operations for one scalar
    multiplication. The factor of 2 accounts for public-key generation and
    shared-secret derivation by both parties.

Part 2 — Pollard's Rho estimate
    For an n-bit subgroup order, the expected generic Pollard's Rho work is
    proportional to sqrt(r), approximately 2^(n/2) group operations when
    r is approximately 2^n.

    The first comparison uses the bit-length of c as a small-scale proxy so
    that both trends can be displayed over the same c range. The final figure
    then plots the theoretical trends directly against key bit-length,
    including the 256-bit reference value 2^128.

Outputs
    1. ecc_complexity_comparison_table.png
    2. ecc_complexity_comparison_curves.png
    3. ecc_complexity_comparison_bitlength.png

Requirements: Python 3, NumPy, Matplotlib, SciPy.
"""

import math
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress


# ---------------------------------------------------------------------
# Part 1: Count ECDH double-and-add operations
# ---------------------------------------------------------------------

def double_and_add_ops(k):
    """Return the number of point operations needed to calculate kP."""
    if k < 1:
        raise ValueError("The scalar k must be a positive integer.")
    bits = bin(k)[2:]
    doublings = len(bits) - 1
    additions = bits[1:].count("1")
    return doublings + additions


def max_exchange_ops_for_c(c):
    """Find the (a, b) pair maximising N_total for a + b = c."""
    if c < 2:
        raise ValueError("c must be at least 2.")

    best = None
    for a in range(1, c):
        b = c - a
        n_a = double_and_add_ops(a)
        n_b = double_and_add_ops(b)

        # Each party performs two scalar multiplications in the full exchange.
        n_total = 2 * (n_a + n_b)
        candidate = (a, b, n_a, n_b, n_total)

        if best is None or n_total > best[4]:
            best = candidate

    return best


# ---------------------------------------------------------------------
# Part 2: Estimate Pollard's Rho expected group-operation count
# ---------------------------------------------------------------------

def pollard_rho_expected_ops(bit_length):
    """Return the standard 2^(n/2) estimate for an n-bit subgroup order."""
    if bit_length < 1:
        raise ValueError("The bit length must be positive.")
    return 2.0 ** (bit_length / 2.0)


def bit_length_of(value):
    """Return the binary bit-length of a positive integer."""
    return int(value).bit_length()


# Sample the same c range used in the ECDH operation-count investigation.
c_values = list(range(10, 1001, 10))
exchange_rows = []

for c in c_values:
    a, b, n_a, n_b, n_total = max_exchange_ops_for_c(c)
    n_bits = bit_length_of(c)
    rho_estimate = pollard_rho_expected_ops(n_bits)
    exchange_rows.append((c, a, b, n_a, n_b, n_total, n_bits, rho_estimate))

c_array = np.array([row[0] for row in exchange_rows], dtype=float)
exchange_array = np.array([row[5] for row in exchange_rows], dtype=float)
rho_raw_array = np.array([row[7] for row in exchange_rows], dtype=float)


# ---------------------------------------------------------------------
# Regression for the ECDH data
# ---------------------------------------------------------------------
log_c = np.log(c_array)
enc_slope, enc_intercept, enc_r, _, _ = linregress(log_c, exchange_array)
enc_r_squared = enc_r ** 2


def ecdh_regression(x):
    return enc_slope * np.log(x) + enc_intercept


# For visual comparison on the same c-range, normalise the Pollard curve
# at the first sample. The raw expected estimates remain in the table.
rho_scale = exchange_array[0] / rho_raw_array[0]
rho_normalised = rho_raw_array * rho_scale
sqrt_c = np.sqrt(c_array)
rho_slope, rho_intercept, rho_r, _, _ = linregress(sqrt_c, rho_normalised)
rho_r_squared = rho_r ** 2


def rho_shape_fit(x):
    return rho_slope * np.sqrt(x) + rho_intercept


# ---------------------------------------------------------------------
# Figure 1: Numerical comparison table
# ---------------------------------------------------------------------
fig1, axes = plt.subplots(1, 4, figsize=(18, 15))
fig1.patch.set_facecolor("white")
fig1.suptitle(
    "ECDH Key-Exchange Operations and Pollard's Rho Estimates\n"
    "c = a + b, sampled from 10 to 1000",
    fontsize=14, fontweight="bold", color="#111111", y=0.995
)

headers = ["c", "N_a", "N_b", "N_total", "N_Rho (est.)"]
for block_index, ax in enumerate(axes):
    start = block_index * 25
    block = exchange_rows[start:start + 25]
    ax.axis("off")
    table_data = []
    for c, a, b, n_a, n_b, n_total, n_bits, rho_est in block:
        table_data.append([
            str(c), str(n_a), str(n_b), str(n_total), f"{rho_est:.2f}"
        ])

    table = ax.table(
        cellText=table_data,
        colLabels=headers,
        cellLoc="center",
        colLoc="center",
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7.3)
    table.scale(1.0, 1.45)

    for column in range(len(headers)):
        table[(0, column)].set_facecolor("#dce6f0")
        table[(0, column)].set_text_props(weight="bold", color="#1a3d6d")
    for row_index in range(1, len(block) + 1):
        for column in range(len(headers)):
            table[(row_index, column)].set_facecolor(
                "#f3f6fa" if row_index % 2 == 0 else "white"
            )
        table[(row_index, 4)].set_text_props(color="#a01010")
        table[(row_index, 3)].set_text_props(color="#a05000")

fig1.tight_layout(rect=[0, 0, 1, 0.965])
fig1.savefig("ecc_complexity_comparison_table.png", dpi=160,
             bbox_inches="tight", facecolor="white")
print("[Saved] ecc_complexity_comparison_table.png")


# ---------------------------------------------------------------------
# Figure 2: Compare the two trends over the sampled c-range
# ---------------------------------------------------------------------
fig2, (ax_linear, ax_log) = plt.subplots(1, 2, figsize=(15, 6.5))
fig2.patch.set_facecolor("white")
fig2.suptitle(
    "ECDH Key Exchange vs. Pollard's Rho: Operation-Count Trends",
    fontsize=14, fontweight="bold", color="#111111"
)

smooth_c = np.linspace(c_array.min(), c_array.max(), 800)

for ax in (ax_linear, ax_log):
    ax.set_facecolor("white")
    ax.grid(True, color="#dddddd", linewidth=0.8)
    ax.set_xlabel("c = a + b", fontsize=10)
    ax.set_ylabel("Operations (Pollard curve normalised for shape comparison)", fontsize=9)
    ax.tick_params(colors="#333333")
    for spine in ax.spines.values():
        spine.set_color("#aaaaaa")

ax_linear.set_title("Linear y-scale", fontsize=11, fontweight="bold")
ax_linear.scatter(c_array, exchange_array, s=20, label="Full ECDH exchange", zorder=3)
ax_linear.plot(smooth_c, ecdh_regression(smooth_c), linestyle="--",
               label=(f"Log fit: {enc_slope:.2f} ln(c) + {enc_intercept:.2f}\n"
                      f"$R^2$ = {enc_r_squared:.4f}"))
ax_linear.scatter(c_array, rho_normalised, s=20,
                  label="Pollard's Rho expected-cost trend (normalised)", zorder=3)
ax_linear.plot(smooth_c, rho_shape_fit(smooth_c), linestyle=":",
               label=f"Square-root fit ($R^2$ = {rho_r_squared:.4f})")
ax_linear.legend(fontsize=8)

ax_log.set_title("Logarithmic y-scale", fontsize=11, fontweight="bold")
ax_log.set_yscale("log")
ax_log.scatter(c_array, exchange_array, s=20, label="Full ECDH exchange", zorder=3)
ax_log.plot(smooth_c, ecdh_regression(smooth_c), linestyle="--",
            label="ECDH logarithmic fit")
ax_log.scatter(c_array, rho_normalised, s=20,
               label="Pollard's Rho expected-cost trend (normalised)", zorder=3)
ax_log.plot(smooth_c, rho_shape_fit(smooth_c), linestyle=":",
            label="Square-root fit")
ax_log.legend(fontsize=8)

fig2.tight_layout(rect=[0, 0, 1, 0.94])
fig2.savefig("ecc_complexity_comparison_curves.png", dpi=160,
             bbox_inches="tight", facecolor="white")
print("[Saved] ecc_complexity_comparison_curves.png")


# ---------------------------------------------------------------------
# Figure 3: Theoretical scaling against key bit-length
# ---------------------------------------------------------------------
bit_lengths = np.arange(1, 257, dtype=int)

# A conservative upper bound: each of a and b is treated as an n-bit scalar.
# One scalar multiplication needs at most 2n - 2 point operations, and the
# full ECDH exchange count is 2(N_a + N_b).
ecdh_upper_bound = 2 * ((2 * bit_lengths - 2) + (2 * bit_lengths - 2))
ecdh_upper_bound = np.maximum(ecdh_upper_bound, 0)
rho_bitlength_estimate = np.array(
    [pollard_rho_expected_ops(int(n)) for n in bit_lengths], dtype=float
)

fig3, (ax_bits_linear, ax_bits_log) = plt.subplots(1, 2, figsize=(15, 6.5))
fig3.patch.set_facecolor("white")
fig3.suptitle(
    "Theoretical Operation Growth with Key Bit-Length",
    fontsize=14, fontweight="bold", color="#111111"
)

for ax in (ax_bits_linear, ax_bits_log):
    ax.set_facecolor("white")
    ax.grid(True, color="#dddddd", linewidth=0.8)
    ax.set_xlabel("Key bit-length n", fontsize=10)
    ax.set_ylabel("Estimated group / point operations", fontsize=10)
    ax.tick_params(colors="#333333")
    for spine in ax.spines.values():
        spine.set_color("#aaaaaa")

ax_bits_linear.set_title("Linear y-scale", fontsize=11, fontweight="bold")
ax_bits_linear.plot(bit_lengths, ecdh_upper_bound,
                    label="ECDH upper bound: 8n - 8")
ax_bits_linear.plot(bit_lengths, rho_bitlength_estimate,
                    label="Pollard's Rho: $2^{n/2}$")
ax_bits_linear.set_ylim(0, rho_bitlength_estimate[64])
ax_bits_linear.legend(fontsize=8)
ax_bits_linear.axvline(256, linestyle=":", linewidth=1)
ax_bits_linear.text(0.04, 0.94,
                    "At 256 bits, Pollard's Rho is approximately $2^{128}$ operations.",
                    transform=ax_bits_linear.transAxes, va="top", fontsize=8)

ax_bits_log.set_title("Logarithmic y-scale", fontsize=11, fontweight="bold")
ax_bits_log.set_yscale("log")
ax_bits_log.plot(bit_lengths, ecdh_upper_bound,
                 label="ECDH upper bound: 8n - 8")
ax_bits_log.plot(bit_lengths, rho_bitlength_estimate,
                 label="Pollard's Rho: $2^{n/2}$")
ax_bits_log.axvline(256, linestyle=":", linewidth=1, label="256-bit reference")
ax_bits_log.legend(fontsize=8)

fig3.tight_layout(rect=[0, 0, 1, 0.94])
fig3.savefig("ecc_complexity_comparison_bitlength.png", dpi=160,
             bbox_inches="tight", facecolor="white")
print("[Saved] ecc_complexity_comparison_bitlength.png")


# ---------------------------------------------------------------------
# Console summary and sample rows
# ---------------------------------------------------------------------
print("\n" + "=" * 68)
print("ECDH KEY-EXCHANGE OPERATION COUNTS")
print(f"Logarithmic fit: N_total = {enc_slope:.4f} ln(c) + {enc_intercept:.4f}")
print(f"R-squared: {enc_r_squared:.5f}")
print("The mathematical argument establishes O(log c); regression is empirical support.")

print("\nPOLLARD'S RHO EXPECTED-COST MODEL")
print("For an n-bit subgroup order r approximately 2^n:")
print("Expected group operations are proportional to sqrt(r) approximately 2^(n/2).")
print("The c-range table uses bit_length(c) as a proxy for n to compare growth trends.")

print("\n256-BIT REFERENCE")
print(f"ECDH conservative upper bound: {int(ecdh_upper_bound[-1]):,} point operations")
print(f"Pollard's Rho estimate: 2^128 = {rho_bitlength_estimate[-1]:.3e} group operations")
print("=" * 68)

print("\nSample rows:")
print(f"{'c':>6} {'a':>6} {'b':>6} {'N_a':>6} {'N_b':>6} {'N_total':>9} {'N_Rho':>12}")
for row in exchange_rows[::10]:
    c, a, b, n_a, n_b, n_total, n_bits, rho_est = row
    print(f"{c:6d} {a:6d} {b:6d} {n_a:6d} {n_b:6d} {n_total:9d} {rho_est:12.3f}")

plt.show()
