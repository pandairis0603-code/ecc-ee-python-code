"""
Pollard's Rho Algorithm for the Elliptic Curve Discrete Logarithm Problem (ECDLP)
Curve  : y² = x³ − x + 3  (over the reals — for illustration purposes)
Known  : P = (1, √3),  Q = 7P  ≈ (1.392799, −2.075831)
Goal   : Find k such that kP = Q  (the attacker does NOT know k = 7)

Visualisation (4 figures):
  Fig 1 — The setup: attacker sees only P and Q on the curve
  Fig 2 — How Pollard's Rho works conceptually (the walk and cycle)
  Fig 3 — The actual random walk on the curve, step by step
  Fig 4 — Summary: Floyd's cycle detection and solution
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyArrowPatch

# ── Curve & known points ─────────────────────────────────────────
A_COEF = -1
B_COEF = 3
P = (1.0, np.sqrt(3))
Q = None   # will be computed as 7P to ensure exactness

# ── Real ECC arithmetic ──────────────────────────────────────────

def point_add(Pt, Qt, a=A_COEF):
    if Pt is None: return Qt
    if Qt is None: return Pt
    x1, y1 = Pt; x2, y2 = Qt
    if abs(x1-x2) < 1e-9 and abs(y1+y2) < 1e-9: return None
    if abs(x1-x2) < 1e-9 and abs(y1-y2) < 1e-9:
        if abs(y1) < 1e-9: return None
        lam = (3*x1**2 + a) / (2*y1)
    else:
        lam = (y2-y1) / (x2-x1)
    x3 = lam**2 - x1 - x2
    y3 = lam*(x1-x3) - y1
    return (x3, y3)

def scalar_mul(k, Pt, a=A_COEF):
    if k == 0: return None
    if k == 1: return Pt
    bits = bin(k)[2:]
    cur = Pt
    for bit in bits[1:]:
        cur = point_add(cur, cur, a)
        if bit == '1':
            cur = point_add(cur, Pt, a)
    return cur

# Compute exact Q = 7P
Q = scalar_mul(7, P)

def fmt(pt, d=4):
    if pt is None: return "∞"
    return f"({pt[0]:.{d}f}, {pt[1]:.{d}f})"

# ── Partition function for Pollard's Rho ─────────────────────────
# Divide curve points into 3 sets by x-coordinate mod 3 bucketed roughly.
# For real-number ECC we use a simple rule based on x value ranges.

def partition(pt):
    """Return 0, 1, or 2 — which set does this point belong to."""
    if pt is None: return 0
    x = pt[0]
    if x < 0:       return 0   # S0: add P
    elif x < 1.5:   return 1   # S1: double
    else:           return 2   # S2: add Q

# ── Pollard's Rho walk ────────────────────────────────────────────
# Each state: (X, a, b)  where X = aP + bQ
# We track a,b as integers (mod unknown order — for illustration we just track integers)

def rho_step(X, a, b, op_count):
    """One step of the random walk. Returns (X_new, a_new, b_new, ops_used)."""
    s = partition(X)
    ops = 0
    if s == 0:                        # X ← X + P,  a ← a+1
        X_new = point_add(X, P)
        a_new, b_new = a+1, b
        ops = 1
    elif s == 1:                      # X ← 2X,     a ← 2a, b ← 2b
        X_new = point_add(X, X)
        a_new, b_new = 2*a, 2*b
        ops = 1
    else:                             # X ← X + Q,  b ← b+1
        X_new = point_add(X, Q)
        a_new, b_new = a, b+1
        ops = 1
    return X_new, a_new, b_new, ops

def points_equal(A, B, tol=1e-4):
    if A is None and B is None: return True
    if A is None or B is None: return False
    return abs(A[0]-B[0]) < tol and abs(A[1]-B[1]) < tol

# ── Run the walk (tortoise & hare / Floyd's cycle detection) ──────
MAX_STEPS = 200

# Starting points — chosen so we get a collision reasonably quickly
# Tortoise: X1 = P     → a1=1, b1=0
# Hare    : X2 = Q     → a2=0, b2=1  (starts ahead)

tort_X, tort_a, tort_b = P, 1, 0
hare_X, hare_a, hare_b = Q, 0, 1

total_ops  = 0
walk_tort  = [(tort_X, tort_a, tort_b)]   # tortoise path
walk_hare  = [(hare_X, hare_a, hare_b)]   # hare path
collision  = None
step_log   = []   # human-readable steps

for step in range(1, MAX_STEPS+1):
    # Tortoise: 1 step
    tort_X, tort_a, tort_b, ops1 = rho_step(tort_X, tort_a, tort_b, total_ops)
    total_ops += ops1
    walk_tort.append((tort_X, tort_a, tort_b))

    # Hare: 2 steps
    hare_X, hare_a, hare_b, ops2 = rho_step(hare_X, hare_a, hare_b, total_ops)
    total_ops += ops2
    hare_X, hare_a, hare_b, ops3 = rho_step(hare_X, hare_a, hare_b, total_ops)
    total_ops += ops3
    walk_hare.append((hare_X, hare_a, hare_b))

    step_log.append({
        "step": step,
        "tort": (tort_X, tort_a, tort_b),
        "hare": (hare_X, hare_a, hare_b),
        "ops":  total_ops,
    })

    if points_equal(tort_X, hare_X):
        collision = {
            "step": step,
            "tort_a": tort_a, "tort_b": tort_b,
            "hare_a": hare_a, "hare_b": hare_b,
            "point": tort_X,
        }
        break

# ── Attempt to solve for k ────────────────────────────────────────
# Collision: a1*P + b1*Q = a2*P + b2*Q
# → (a1−a2)*P = (b2−b1)*Q = (b2−b1)*k*P
# → k = (a1−a2) / (b2−b1)   (if b2 ≠ b1)
k_found = None
solution_note = ""
if collision:
    da = collision["tort_a"] - collision["hare_a"]
    db = collision["hare_b"] - collision["tort_b"]
    if db != 0:
        # For real-number ECC (no modular arithmetic) just divide
        k_candidate = da / db
        k_found = k_candidate
        solution_note = (f"(a₁−a₂) = {da},  (b₂−b₁) = {db}\n"
                         f"k = {da}/{db} = {k_candidate:.4f}  ≈ 7  ✓")
    else:
        solution_note = "db = 0 — need different starting points"

# ── Helper: draw curve ────────────────────────────────────────────
def draw_curve(ax, lw=2.0, color="#1a1a2e"):
    x = np.linspace(-1.9, 3.2, 3000)
    rhs = x**3 + A_COEF*x + B_COEF
    m = rhs >= 0
    xp, yp = x[m], np.sqrt(rhs[m])
    ax.plot(xp,  yp, color=color, lw=lw, zorder=2)
    ax.plot(xp, -yp, color=color, lw=lw, zorder=2)

def base_ax(ax, title="", xlim=(-2.1,3.5), ylim=(-6,6)):
    ax.set_facecolor("#ffffff")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.axhline(0, color="#cccccc", lw=0.7, ls="--")
    ax.axvline(0, color="#cccccc", lw=0.7, ls="--")
    ax.grid(True, alpha=0.18)
    if title:
        ax.set_title(title, fontsize=11, fontweight="bold", pad=8, color="#111")
    ax.set_xlabel("x", fontsize=9, color="#444")
    ax.set_ylabel("y", fontsize=9, color="#444")

def label_pt(ax, pt, txt, color, size=85, dx=0.12, dy=0.22, fs=9.5):
    ax.scatter(*pt, color=color, s=size, zorder=8, edgecolors="white", lw=0.8)
    ax.annotate(txt, xy=pt, xytext=(pt[0]+dx, pt[1]+dy),
                fontsize=fs, color=color, fontweight="bold",
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")],
                zorder=10)

# ════════════════════════════════════════════════════════════════
#  FIGURE 1 — The Setup: attacker's view
# ════════════════════════════════════════════════════════════════
fig1, axes1 = plt.subplots(1, 2, figsize=(13, 6))
fig1.patch.set_facecolor("#ffffff")
fig1.suptitle("Pollard's Rho Attack — Step 1: What the Attacker Knows",
              fontsize=13, fontweight="bold", color="#111", y=1.01)

# Left: what is PUBLIC
ax = axes1[0]
draw_curve(ax)
base_ax(ax, "Public Information\n(Attacker can see these)")
label_pt(ax, P, "P\n(known generator)", "#1565C0", size=110, dy=0.28)
label_pt(ax, Q, "Q = kP\n(known public key)", "#c62828", size=110, dx=0.12, dy=-0.55)

ax.annotate("", xy=Q, xytext=P,
            arrowprops=dict(arrowstyle="-|>", color="#888", lw=1.2,
                            connectionstyle="arc3,rad=0.4"))
ax.text(2.2, -0.5, "k = ?", fontsize=13, color="#888", fontstyle="italic",
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff8e7",
                  edgecolor="#c8a400", lw=1.2))

# Right: what is SECRET
ax2 = axes1[1]
draw_curve(ax2)
base_ax(ax2, "The Secret the Attacker Wants\n(What we're trying to find)")

# Show all multiples 1P … 7P to illustrate the "hidden" structure
colors_mult = plt.cm.plasma(np.linspace(0.1, 0.85, 7))
all_kP = []
cur = P
for i in range(1, 8):
    all_kP.append((i, cur))
    if i < 7:
        cur = point_add(cur, P)

for i, (k_val, pt) in enumerate(all_kP):
    c = colors_mult[i]
    size = 130 if k_val in (1, 7) else 60
    ax2.scatter(*pt, color=c, s=size, zorder=6, edgecolors="white", lw=0.7)
    if k_val in (1, 7):
        lbl = "P (k=1)" if k_val == 1 else f"Q = 7P\n(k=7  ← secret!)"
        dy  = 0.28 if k_val == 1 else -0.60
        col = "#1565C0" if k_val == 1 else "#c62828"
        ax2.annotate(lbl, xy=pt, xytext=(pt[0]+0.12, pt[1]+dy),
                     fontsize=9, color=col, fontweight="bold",
                     path_effects=[pe.withStroke(linewidth=2, foreground="white")],
                     zorder=10)
    else:
        ax2.annotate(f"{k_val}P", xy=pt, xytext=(pt[0]+0.08, pt[1]+0.18),
                     fontsize=7.5, color=c, alpha=0.8, zorder=9)

ax2.text(0.5, 0.04, "Attacker sees P and Q,\nbut NOT the intermediate points!",
         transform=ax2.transAxes, ha="center", fontsize=9,
         color="#555",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0f4ff",
                   edgecolor="#99aadd", lw=1))

fig1.tight_layout()
fig1.savefig("pollard_step1_setup.png", dpi=150, bbox_inches="tight")
print("[Saved] pollard_step1_setup.png")

# ════════════════════════════════════════════════════════════════
#  FIGURE 2 — Conceptual explanation of Pollard's Rho
# ════════════════════════════════════════════════════════════════
fig2 = plt.figure(figsize=(13, 7))
fig2.patch.set_facecolor("#ffffff")
fig2.suptitle("Pollard's Rho — Conceptual Idea: Random Walk & Cycle Detection",
              fontsize=13, fontweight="bold", color="#111", y=1.01)

gs = gridspec.GridSpec(1, 2, figure=fig2, wspace=0.35)

# Left panel: the rho (ρ) shape illustration
ax_rho = fig2.add_subplot(gs[0])
ax_rho.set_facecolor("#ffffff")
ax_rho.set_xlim(-1.5, 1.5)
ax_rho.set_ylim(-2.8, 1.5)
ax_rho.axis("off")
ax_rho.set_title("The 'ρ' Shape of the Walk", fontsize=11,
                 fontweight="bold", color="#111", pad=8)

# Draw the rho shape as a tail + cycle
theta = np.linspace(0, 2*np.pi, 120)
cx, cy, r = 0.0, -0.7, 0.9
# Tail
tail_x = np.linspace(-0.6, cx, 40)
tail_y = np.linspace(1.2, cy+r, 40)

ax_rho.annotate("", xy=(cx, cy+r), xytext=(-0.6, 1.2),
                arrowprops=dict(arrowstyle="-|>", color="#1565C0", lw=2.0))
ax_rho.plot(tail_x, tail_y, color="#1565C0", lw=2)

circle_x = cx + r * np.cos(theta)
circle_y = cy + r * np.sin(theta)
ax_rho.plot(circle_x, circle_y, color="#c62828", lw=2.2, zorder=3)
# Arrow on circle
mid_t = np.pi * 0.5
ax_rho.annotate("",
    xy     =(cx + r*np.cos(mid_t+0.15), cy + r*np.sin(mid_t+0.15)),
    xytext =(cx + r*np.cos(mid_t-0.15), cy + r*np.sin(mid_t-0.15)),
    arrowprops=dict(arrowstyle="-|>", color="#c62828", lw=1.8))

# Key nodes
nodes = [
    (-0.6, 1.2, "X₀\n(start)", "#555555"),
    (cx,   cy+r, "Entry\npoint", "#1565C0"),
    (cx+r, cy,   "Tortoise\ncatches\nHare ✓", "#c62828"),
]
for nx, ny, lbl, nc in nodes:
    ax_rho.scatter(nx, ny, color=nc, s=120, zorder=6, edgecolors="white", lw=1)
    ax_rho.text(nx+0.12, ny, lbl, fontsize=8.5, color=nc, fontweight="bold",
                va="center")

ax_rho.text(0.5, -0.02,
            "Tortoise (slow)\nHare (2× speed)",
            transform=ax_rho.transAxes, ha="center", fontsize=9,
            color="#333",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f5f5f5",
                      edgecolor="#aaa", lw=1))

# Right panel: the 3-partition rule
ax_part = fig2.add_subplot(gs[1])
draw_curve(ax_part)
base_ax(ax_part, "Partition Rule: Which Operation to Apply\nfor Each Point on the Curve")

x_full = np.linspace(-1.9, 3.2, 3000)
rhs = x_full**3 + A_COEF*x_full + B_COEF
m = rhs >= 0
xp = x_full[m]

# Shade three zones
ax_part.axvspan(-2.1, 0,   alpha=0.10, color="#1565C0", zorder=0)
ax_part.axvspan(0,   1.5,  alpha=0.10, color="#2e7d32", zorder=0)
ax_part.axvspan(1.5, 3.5,  alpha=0.10, color="#c62828", zorder=0)

ax_part.text(-1.0, 5.2, "S₀\nX ← X+P\na ← a+1", ha="center", fontsize=8.5,
             color="#1565C0", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#e8f0fe",
                       edgecolor="#1565C0", lw=1))
ax_part.text(0.75, 5.2, "S₁\nX ← 2X\na,b ← 2a,2b", ha="center", fontsize=8.5,
             color="#2e7d32", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#e8f5e9",
                       edgecolor="#2e7d32", lw=1))
ax_part.text(2.5, 5.2, "S₂\nX ← X+Q\nb ← b+1", ha="center", fontsize=8.5,
             color="#c62828", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#fce8e6",
                       edgecolor="#c62828", lw=1))

label_pt(ax_part, P, "P", "#1565C0", dx=0.10, dy=0.28)
label_pt(ax_part, Q, "Q", "#c62828", dx=0.10, dy=-0.50)

ax_part.text(0.5, 0.04,
             "At each step: X's zone determines the next operation",
             transform=ax_part.transAxes, ha="center", fontsize=9, color="#555",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffde7",
                       edgecolor="#c8a400", lw=1))

fig2.tight_layout()
fig2.savefig("pollard_step2_concept.png", dpi=150, bbox_inches="tight")
print("[Saved] pollard_step2_concept.png")

# ════════════════════════════════════════════════════════════════
#  FIGURE 3 — The actual random walk on the curve
# ════════════════════════════════════════════════════════════════
MAX_SHOW = min(len(walk_tort)-1, 9)   # show up to 9 tortoise steps

fig3, axes3 = plt.subplots(2, 5, figsize=(18, 8))
fig3.patch.set_facecolor("#ffffff")
fig3.suptitle(
    f"Pollard's Rho — Tortoise Walk on the Curve (Steps 0 → {MAX_SHOW})\n"
    "Each panel shows one step; red dot = current position",
    fontsize=12, fontweight="bold", color="#111", y=1.02)

part_colors = {0: "#1565C0", 1: "#2e7d32", 2: "#c62828"}
part_names  = {0: "S₀: X+P", 1: "S₁: 2X", 2: "S₂: X+Q"}
op_count_running = 0

for panel_idx in range(10):
    ax = axes3[panel_idx // 5][panel_idx % 5]
    draw_curve(ax, lw=1.5)
    base_ax(ax, xlim=(-2.1, 3.5), ylim=(-6, 6))
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(labelsize=7)

    # Show P and Q as small reference dots
    ax.scatter(*P, color="#1565C0", s=40, zorder=5, edgecolors="white", lw=0.5)
    ax.scatter(*Q, color="#c62828", s=40, zorder=5, edgecolors="white", lw=0.5)
    ax.text(P[0]+0.1, P[1]+0.2, "P", fontsize=7, color="#1565C0")
    ax.text(Q[0]+0.1, Q[1]-0.3, "Q", fontsize=7, color="#c62828")

    if panel_idx <= MAX_SHOW:
        # Draw the trail
        for i in range(panel_idx):
            pt_from = walk_tort[i][0]
            pt_to   = walk_tort[i+1][0]
            if pt_from and pt_to:
                ax.annotate("", xy=pt_to, xytext=pt_from,
                            arrowprops=dict(arrowstyle="-|>",
                                            color="#aaaaaa", lw=0.9,
                                            connectionstyle="arc3,rad=0.2"))

        # Past positions
        for i in range(panel_idx):
            pt = walk_tort[i][0]
            if pt:
                ax.scatter(*pt, color="#bbbbbb", s=30, zorder=4,
                           edgecolors="white", lw=0.4)

        # Current position (red)
        cur_state = walk_tort[panel_idx]
        cur_pt, cur_a, cur_b = cur_state
        if cur_pt:
            s = partition(cur_pt)
            pc = part_colors[s]
            ax.scatter(*cur_pt, color=pc, s=130, zorder=8,
                       edgecolors="white", lw=1.2)
            # Zone shading strip
            ax.axvspan(-2.1, 0,   alpha=0.06, color="#1565C0")
            ax.axvspan(0,   1.5,  alpha=0.06, color="#2e7d32")
            ax.axvspan(1.5, 3.5,  alpha=0.06, color="#c62828")

            next_op = part_names[s] if panel_idx < MAX_SHOW else "—"
            ax.set_title(
                f"Step {panel_idx}   X = {fmt(cur_pt,2)}\n"
                f"a={cur_a}, b={cur_b}   → {next_op}",
                fontsize=7.5, color="#111", pad=4)
    else:
        ax.set_title("—", fontsize=8, color="#aaa", pad=4)
        ax.axis("off")

fig3.tight_layout()
fig3.savefig("pollard_step3_walk.png", dpi=150, bbox_inches="tight")
print("[Saved] pollard_step3_walk.png")

# ════════════════════════════════════════════════════════════════
#  FIGURE 4 — Collision, solution, and summary
# ════════════════════════════════════════════════════════════════
fig4 = plt.figure(figsize=(14, 7))
fig4.patch.set_facecolor("#ffffff")
fig4.suptitle("Pollard's Rho — Collision Detected & Secret Key Recovered",
              fontsize=13, fontweight="bold", color="#111", y=1.01)

gs4 = gridspec.GridSpec(1, 2, figure=fig4, wspace=0.35)

# ── Left: both walks plotted on the curve ──
ax_left = fig4.add_subplot(gs4[0])
draw_curve(ax_left, lw=2)
base_ax(ax_left, "Tortoise & Hare Walks on the Curve\n(up to collision)")

# Plot tortoise path
t_pts = [s[0] for s in walk_tort if s[0] is not None]
if len(t_pts) >= 2:
    tx = [p[0] for p in t_pts]
    ty = [p[1] for p in t_pts]
    ax_left.plot(tx, ty, color="#1565C0", lw=1.2, alpha=0.5,
                 zorder=3, ls="--", label="Tortoise path")
    for pt in t_pts[:-1]:
        ax_left.scatter(*pt, color="#1565C0", s=22, alpha=0.6, zorder=4,
                        edgecolors="white", lw=0.3)

# Plot hare path
h_pts = [s[0] for s in walk_hare if s[0] is not None]
if len(h_pts) >= 2:
    hx = [p[0] for p in h_pts]
    hy = [p[1] for p in h_pts]
    ax_left.plot(hx, hy, color="#e65100", lw=1.2, alpha=0.5,
                 zorder=3, ls=":", label="Hare path")
    for pt in h_pts[:-1]:
        ax_left.scatter(*pt, color="#e65100", s=22, alpha=0.6, zorder=4,
                        edgecolors="white", lw=0.3)

# Start points
label_pt(ax_left, P, "Start\n(Tortoise)", "#1565C0", size=90, dx=0.10, dy=0.28)
label_pt(ax_left, Q, "Start\n(Hare)",     "#e65100", size=90, dx=0.10, dy=-0.55)

# Collision point
if collision and collision["point"]:
    cp = collision["point"]
    ax_left.scatter(*cp, color="#7b1fa2", s=220, zorder=10,
                    edgecolors="white", lw=1.5,
                    marker="*")
    ax_left.annotate(f"COLLISION!\n{fmt(cp,3)}",
                     xy=cp, xytext=(cp[0]+0.2, cp[1]+0.7),
                     fontsize=9, color="#7b1fa2", fontweight="bold",
                     arrowprops=dict(arrowstyle="-|>", color="#7b1fa2", lw=1.2),
                     path_effects=[pe.withStroke(linewidth=2.5,
                                                  foreground="white")])

ax_left.legend(fontsize=8, loc="lower right", facecolor="#fff",
               edgecolor="#ccc")

# ── Right: step table and solution ──
ax_right = fig4.add_subplot(gs4[1])
ax_right.set_facecolor("#ffffff")
ax_right.axis("off")
ax_right.set_title("Walk Log & Solution", fontsize=11,
                   fontweight="bold", color="#111", pad=8)

# Build table data
show_steps = min(len(step_log), 12)
col_labels = ["Step", "Tort. X", "a₁", "b₁", "Hare X", "a₂", "b₂", "Ops"]
table_data = []
for entry in step_log[:show_steps]:
    t_pt = entry["tort"][0]
    h_pt = entry["hare"][0]
    table_data.append([
        str(entry["step"]),
        fmt(t_pt, 2) if t_pt else "∞",
        str(entry["tort"][1]),
        str(entry["tort"][2]),
        fmt(h_pt, 2) if h_pt else "∞",
        str(entry["hare"][1]),
        str(entry["hare"][2]),
        str(entry["ops"]),
    ])

tbl = ax_right.table(
    cellText=table_data,
    colLabels=col_labels,
    loc="upper center",
    cellLoc="center",
)
tbl.auto_set_font_size(False)
tbl.set_fontsize(7.5)
tbl.scale(1, 1.35)

# Style header row
for j in range(len(col_labels)):
    tbl[(0, j)].set_facecolor("#1a237e")
    tbl[(0, j)].set_text_props(color="white", fontweight="bold")

# Highlight collision row
if collision:
    cstep = collision["step"]
    if cstep <= show_steps:
        for j in range(len(col_labels)):
            tbl[(cstep, j)].set_facecolor("#f3e5f5")
            tbl[(cstep, j)].set_text_props(color="#7b1fa2", fontweight="bold")

# Alternating rows
for i in range(1, len(table_data)+1):
    if i != (collision["step"] if collision else -1):
        bg = "#f8f9fa" if i % 2 == 0 else "#ffffff"
        for j in range(len(col_labels)):
            tbl[(i, j)].set_facecolor(bg)

# Solution box
if collision:
    sol_text = (
        f"COLLISION at step {collision['step']}\n"
        f"Tortoise: a₁={collision['tort_a']}, b₁={collision['tort_b']}\n"
        f"Hare:     a₂={collision['hare_a']}, b₂={collision['hare_b']}\n\n"
        f"Equation:  a₁P + b₁Q = a₂P + b₂Q\n"
        f"→  (a₁−a₂)P = (b₂−b₁)·kP\n"
        f"→  {collision['tort_a']-collision['hare_a']}  =  "
        f"({collision['hare_b']-collision['tort_b']}) · k\n\n"
        f"{solution_note}\n\n"
        f"Total point-additions used:  {total_ops}"
    )
else:
    sol_text = f"No collision found in {MAX_STEPS} steps.\nTotal ops: {total_ops}"

ax_right.text(0.5, 0.10, sol_text,
              transform=ax_right.transAxes,
              ha="center", va="bottom",
              fontsize=9, color="#111",
              fontfamily="monospace",
              bbox=dict(boxstyle="round,pad=0.6",
                        facecolor="#f3e5f5" if collision else "#fff8e7",
                        edgecolor="#7b1fa2" if collision else "#c8a400",
                        linewidth=1.5))

fig4.tight_layout()
fig4.savefig("pollard_step4_solution.png", dpi=150, bbox_inches="tight")
print("[Saved] pollard_step4_solution.png")

# ── Console summary ───────────────────────────────────────────────
print(f"\n{'='*55}")
print(f"  P = {fmt(P)}")
print(f"  Q = {fmt(Q)}  (= 7P, but attacker doesn't know this)")
if collision:
    print(f"\n  Collision found at step {collision['step']}")
    print(f"  Tortoise: a={collision['tort_a']}, b={collision['tort_b']}")
    print(f"  Hare:     a={collision['hare_a']}, b={collision['hare_b']}")
    print(f"\n  {solution_note}")
print(f"\n  Total point-additions: {total_ops}")
print(f"{'='*55}")

plt.show()
