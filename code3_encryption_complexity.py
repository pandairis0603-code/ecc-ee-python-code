"""
ECC Operation Count Analysis
For each c = a + b (c = 10, 20, 30, ..., 1000),
find the pair (a, b) with a + b = c that maximises the total number
of point operations in a complete ECDH key exchange.

N_a = operations for one scalar multiplication by a
N_b = operations for one scalar multiplication by b
N_total = 2(N_a + N_b), accounting for both public-key generation
          and shared-secret derivation by Alice and Bob.

Output:
  Figure 1 — Table: c | N_a | N_b | N_total
  Figure 2 — Scatter + logarithmic regression of N_total vs c
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.gridspec import GridSpec
from scipy.stats import linregress

# ── double-and-add step counter (no ECC point arithmetic needed) ──

def ops_for(k):
    """Number of point-additions to compute kP via double-and-add."""
    if k <= 1:
        return 0
    bits = bin(k)[2:]
    # leading bit ignored; for each remaining bit: 1 double, +1 add if bit='1'
    return len(bits) - 1 + bits[1:].count('1')


def max_ops_for_c(c):
    """
    Over all pairs (a, b) with a >= 1, b >= 1, a + b = c,
    return (a, b, N_a, N_b, N_total) that maximises N_total = N_a + N_b.
    """
    best = None
    for a in range(1, c):          # b = c - a
        b = c - a
        na = ops_for(a)
        nb = ops_for(b)
        # Each party performs two scalar multiplications:
        # Alice: aP and a(bP); Bob: bP and b(aP).
        nt = 2 * (na + nb)
        if best is None or nt > best[4]:
            best = (a, b, na, nb, nt)
    return best


# ── Compute table ─────────────────────────────────────────────────
c_values = list(range(10, 1001, 10))   # 10, 20, ..., 1000

rows = []   # (c, a, b, N_a, N_b, N_total)
for c in c_values:
    a, b, na, nb, nt = max_ops_for_c(c)
    rows.append((c, a, b, na, nb, nt))

c_arr  = np.array([r[0] for r in rows], dtype=float)
nt_arr = np.array([r[5] for r in rows], dtype=float)

# ── Logarithmic regression  N_total ≈ α·ln(c) + β ───────────────
log_c = np.log(c_arr)
slope, intercept, r_value, p_value, _ = linregress(log_c, nt_arr)
r2 = r_value ** 2

def regression(c):
    return slope * np.log(c) + intercept

reg_label = (f"Regression: $N_{{total}} = {slope:.3f}\\,\\ln(c) + {intercept:.3f}$\n"
             f"$R^2 = {r2:.4f}$")

# ════════════════════════════════════════════════════════════════
#  FIGURE 1 — Table
# ════════════════════════════════════════════════════════════════
# Show every row in a scrollable-style table figure.
# We'll display all 100 rows split across columns to keep it readable.

COL_WIDTH = 5    # rows per sub-table column group
N_ROWS    = len(rows)   # 100
N_GROUPS  = N_ROWS // COL_WIDTH   # 20 groups of 5

# Layout: 20 column-groups, each group = 5 rows × 4 cols (c, Na, Nb, Ntotal)
# We arrange them as 4 side-by-side blocks of 5 groups = 4 × (5 groups × 5 rows)

BLOCKS     = 4     # horizontal blocks on page
GROUPS_PER_BLOCK = N_GROUPS // BLOCKS   # 5

fig1_height = COL_WIDTH * GROUPS_PER_BLOCK * 0.38 + 2.0
fig1 = plt.figure(figsize=(18, fig1_height))
fig1.patch.set_facecolor("#ffffff")

title_ax = fig1.add_axes([0, 0.94, 1, 0.06])
title_ax.axis("off")
title_ax.text(0.5, 0.5,
              "Maximum ECDH Operations for Each c = a + b  (c = 10, 20, …, 1000)",
              ha="center", va="center",
              fontsize=14, fontweight="bold", color="#111111",
              fontfamily="monospace")

# Header + data colours
HDR_COLOR  = "#dce6f0"
ROW_COLORS = ["#ffffff", "#f3f6fa"]
HDR_TEXT   = "#1a56aa"
DATA_TEXT  = "#111111"
ACC_TEXT   = "#c05000"   # accent for N_total column

# Block layout
block_w = 1.0 / BLOCKS
for block_idx in range(BLOCKS):
    start_group = block_idx * GROUPS_PER_BLOCK
    end_group   = start_group + GROUPS_PER_BLOCK

    # Gather rows for this block
    block_rows = []
    for gi in range(start_group, end_group):
        for ri in range(COL_WIDTH):
            idx = gi * COL_WIDTH + ri
            if idx < N_ROWS:
                block_rows.append(rows[idx])

    n_data_rows = len(block_rows)

    # Position axes
    left   = block_idx * block_w + 0.005
    width  = block_w - 0.01
    bottom = 0.02
    height = 0.90

    ax = fig1.add_axes([left, bottom, width, height])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n_data_rows + 1)
    ax.axis("off")
    ax.set_facecolor("#ffffff")

    # Column headers
    headers = ["c", "Nₐ", "N_b", "N_total"]
    col_x   = [0.08, 0.33, 0.58, 0.80]
    row_h   = height / (n_data_rows + 1)   # not used directly — we use data coords

    # Header bar
    ax.add_patch(plt.Rectangle((0, n_data_rows), 1, 1,
                                transform=ax.transData,
                                color=HDR_COLOR, zorder=1))
    for j, (hdr, cx) in enumerate(zip(headers, col_x)):
        color = ACC_TEXT if j == 3 else HDR_TEXT
        ax.text(cx, n_data_rows + 0.5, hdr,
                ha="center", va="center",
                fontsize=8.5, fontweight="bold",
                color=color, fontfamily="monospace")

    # Data rows
    for i, (c, a, b, na, nb, nt) in enumerate(reversed(block_rows)):
        row_y = i
        bg    = ROW_COLORS[i % 2]
        ax.add_patch(plt.Rectangle((0, row_y), 1, 1,
                                    transform=ax.transData,
                                    color=bg, zorder=1))
        vals = [str(c), str(na), str(nb), str(nt)]
        for j, (val, cx) in enumerate(zip(vals, col_x)):
            col = ACC_TEXT if j == 3 else DATA_TEXT
            ax.text(cx, row_y + 0.5, val,
                    ha="center", va="center",
                    fontsize=8, color=col,
                    fontfamily="monospace")

fig1.savefig("ecc_table.png", dpi=150, bbox_inches="tight",
             facecolor=fig1.get_facecolor())
print("[Saved] ecc_table.png")

# ════════════════════════════════════════════════════════════════
#  FIGURE 2 — Scatter + regression
# ════════════════════════════════════════════════════════════════
fig2, ax2 = plt.subplots(figsize=(11, 6.5))
fig2.patch.set_facecolor("#ffffff")
ax2.set_facecolor("#ffffff")

# Scatter
ax2.scatter(c_arr, nt_arr,
            color="#58a6ff", s=28, alpha=0.85,
            zorder=4, label="Max $N_{total}$ per $c$")

# Regression curve
c_smooth = np.linspace(c_arr.min(), c_arr.max(), 1000)
ax2.plot(c_smooth, regression(c_smooth),
         color="#f0883e", lw=2.2, zorder=5, label=reg_label)

# Reference O(log c) shape annotation
ax2.text(0.97, 0.08,
         r"Time complexity: $O(\log c)$",
         transform=ax2.transAxes,
         ha="right", va="bottom",
         fontsize=11, color="#1a7a34",
         fontfamily="monospace",
         bbox=dict(boxstyle="round,pad=0.4",
                   facecolor="#eafaf0",
                   edgecolor="#1a7a34",
                   linewidth=1.2))

# Axes styling
for spine in ax2.spines.values():
    spine.set_color("#aaaaaa")
ax2.tick_params(colors="#333333", labelsize=9)
ax2.xaxis.label.set_color("#333333")
ax2.yaxis.label.set_color("#333333")
ax2.set_xlabel("c  =  a + b", fontsize=11, labelpad=8)
ax2.set_ylabel("$N_{total}$  (full ECDH point operations)", fontsize=11, labelpad=8)
ax2.set_title(
    "ECDH Key Exchange: Maximum Operations vs. $c = a + b$\n"
    r"Testing the predicted $O(\log c)$ growth",
    fontsize=13, fontweight="bold", color="#111111", pad=12
)
ax2.grid(True, color="#dddddd", linewidth=0.8, zorder=0)
ax2.set_xlim(0, 1010)

legend = ax2.legend(fontsize=9.5, facecolor="#ffffff",
                    edgecolor="#aaaaaa", labelcolor="#111111",
                    loc="upper left")

fig2.tight_layout()
fig2.savefig("ecc_regression.png", dpi=150, bbox_inches="tight",
             facecolor=fig2.get_facecolor())
print("[Saved] ecc_regression.png")

# ── Console summary ───────────────────────────────────────────────
print(f"\nRegression:  N_total = {slope:.4f} · ln(c) + {intercept:.4f}")
print(f"R² = {r2:.5f}  →  strength of the logarithmic fit (theoretical proof establishes O(log c))")
print(f"\nSample rows:")
print(f"{'c':>6}  {'a':>6}  {'b':>6}  {'N_a':>5}  {'N_b':>5}  {'N_total':>7}")
for c, a, b, na, nb, nt in rows[::10]:
    print(f"{c:>6}  {a:>6}  {b:>6}  {na:>5}  {nb:>5}  {nt:>7}")

plt.show()
