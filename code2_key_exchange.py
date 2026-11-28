"""
ECC Diffie-Hellman Key Exchange — 4-Step Visual Story
Curve: y^2 = x^3 - x + 3  (over the reals)
Base Point P = (1, sqrt(3))
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

# ── Curve parameters ──────────────────────────────────────────────
A_COEF = -1
B_COEF = 3
P_BASE = (1.0, np.sqrt(3))

# ── ECC arithmetic ────────────────────────────────────────────────

def point_add(P, Q, a=A_COEF):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P;  x2, y2 = Q
    if abs(x1-x2) < 1e-10 and abs(y1+y2) < 1e-10:
        return None
    if abs(x1-x2) < 1e-10 and abs(y1-y2) < 1e-10:
        if abs(y1) < 1e-10: return None
        lam = (3*x1**2 + a) / (2*y1)
    else:
        lam = (y2-y1) / (x2-x1)
    x3 = lam**2 - x1 - x2
    y3 = lam*(x1-x3) - y1
    return (x3, y3)

def scalar_multiply(k, P, a=A_COEF):
    if k == 1: return P, 0
    bits  = bin(k)[2:]
    cur   = P
    steps = 0
    for bit in bits[1:]:
        cur = point_add(cur, cur, a); steps += 1
        if bit == '1':
            cur = point_add(cur, P, a); steps += 1
    return cur, steps

def coord_str(pt, d=5):
    if pt is None: return "∞"
    return f"({pt[0]:.{d}f}, {pt[1]:.{d}f})"

# ── Drawing helpers ───────────────────────────────────────────────

def draw_curve(ax, color="#222222"):
    x = np.linspace(-2.0, 3.2, 3000)
    rhs = x**3 + A_COEF*x + B_COEF
    m = rhs >= 0
    xp, yp = x[m], np.sqrt(rhs[m])
    ax.plot(xp,  yp, color=color, lw=2.0, zorder=2)
    ax.plot(xp, -yp, color=color, lw=2.0, zorder=2)

def base_style(ax, title, owner_label, owner_color):
    ax.set_facecolor("#fafaf8")
    ax.axhline(0, color="#bbb", lw=0.7, ls="--", zorder=1)
    ax.axvline(0, color="#bbb", lw=0.7, ls="--", zorder=1)
    ax.set_xlim(-2.3, 3.8)
    ax.set_ylim(-6.5, 7.5)
    ax.set_xlabel("x", fontsize=10)
    ax.set_ylabel("y", fontsize=10)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=6)
    ax.grid(True, alpha=0.2, zorder=0)
    ax.text(0.03, 0.96, owner_label,
            transform=ax.transAxes,
            fontsize=13, fontweight="bold",
            color=owner_color, va="top",
            bbox=dict(boxstyle="round,pad=0.3",
                      facecolor="white", edgecolor=owner_color,
                      linewidth=1.5, alpha=0.9))

def smart_offset(pt, existing, base_dx=0.12, base_dy=0.25):
    """Pick an offset that avoids crowding existing points."""
    dx, dy = base_dx, base_dy
    for ep in existing:
        if abs(pt[0]-ep[0]) < 0.6 and abs(pt[1]-ep[1]) < 1.0:
            dy = -0.55   # push label below if points are close
            break
    return dx, dy

def put_point(ax, pt, labels_colors, marker_color="#111111",
              size=90, dx=0.12, dy=0.25):
    """
    Plot a point and stack multiple text labels.
    labels_colors: list of (text, color)
    """
    ax.scatter(*pt, color=marker_color, s=size, zorder=8,
               edgecolors="white", linewidths=0.9)
    for i, (txt, col) in enumerate(labels_colors):
        y_shift = dy - i * 0.42
        ax.annotate(
            txt,
            xy=pt,
            xytext=(pt[0]+dx, pt[1]+y_shift),
            fontsize=9.5, color=col, fontweight="bold",
            path_effects=[pe.withStroke(linewidth=2.5,
                                        foreground="white")],
            zorder=10
        )

def step_box(fig, text):
    fig.text(0.5, 0.005, text,
             ha="center", fontsize=9,
             color="#333",
             bbox=dict(boxstyle="round,pad=0.45",
                       facecolor="#fff8e7",
                       edgecolor="#c8a400",
                       linewidth=1.2,
                       alpha=0.95))

# ═════════════════════════════════════════════════════════════════
#  MAIN
# ═════════════════════════════════════════════════════════════════

def main():
    print("╔══════════════════════════════════════════════════════╗")
    print("║  ECC Diffie-Hellman  ·  y² = x³ − x + 3             ║")
    print(f"║  Base point P = (1, √3) ≈ (1.00000, 1.73205)        ║")
    print("╚══════════════════════════════════════════════════════╝\n")

    while True:
        try:
            a = int(input("Alice's private key  a (positive integer): "))
            b = int(input("Bob's   private key  b (positive integer): "))
            if a >= 1 and b >= 1: break
            print("  Both must be ≥ 1.\n")
        except ValueError:
            print("  Please enter integers.\n")

    # ── Compute all points ───────────────────────────────────────
    aP,  s_aP  = scalar_multiply(a, P_BASE)
    bP,  s_bP  = scalar_multiply(b, P_BASE)
    abP, s_abP = scalar_multiply(a, bP)
    baP, s_baP = scalar_multiply(b, aP)

    total_pub    = s_aP + s_bP
    total_shared = s_abP + s_baP
    grand_total  = total_pub + total_shared

    print(f"\n  P      = {coord_str(P_BASE)}")
    print(f"  aP     = {coord_str(aP)}   [{s_aP} ops]")
    print(f"  bP     = {coord_str(bP)}   [{s_bP} ops]")
    print(f"  a(bP)  = {coord_str(abP)}   [{s_abP} ops]")
    print(f"  b(aP)  = {coord_str(baP)}   [{s_baP} ops]")
    print(f"\n  Public-key ops  : {total_pub}")
    print(f"  Shared-key ops  : {total_shared}")
    print(f"  ━━ Grand total  : {grand_total}\n")

    ALICE = "#1565C0"   # blue
    BOB   = "#2E7D32"   # green
    BLACK = "#000000"
    RED   = "#cc0000"

    # ════════════════════════════════════════════════════════
    #  FIGURE 1  — Shared curve, only base point P
    # ════════════════════════════════════════════════════════
    fig1, (axA, axB) = plt.subplots(1, 2, figsize=(13, 6.5))
    fig1.patch.set_facecolor("#f5f5f0")
    fig1.suptitle("Step 1 — Both parties agree on the public elliptic curve and base point P",
                  fontsize=12, fontweight="bold")

    for ax, name, col in [(axA, "Alice", ALICE), (axB, "Bob", BOB)]:
        draw_curve(ax)
        base_style(ax, r"$y^2 = x^3 - x + 3$", name, col)
        put_point(ax, P_BASE, [("P", BLACK)], marker_color=BLACK, size=110,
                  dx=0.12, dy=0.28)

    step_box(fig1, "Step 1 / 4  ·  Curve and base point P publicly known  ·  0 point-additions so far")
    fig1.tight_layout(rect=[0, 0.06, 1, 0.97])
    fig1.savefig("ecc_step1.png", dpi=150, bbox_inches="tight")
    print("[Saved] ecc_step1.png")

    # ════════════════════════════════════════════════════════
    #  FIGURE 2  — Each party generates their public key
    # ════════════════════════════════════════════════════════
    fig2, (axA, axB) = plt.subplots(1, 2, figsize=(13, 6.5))
    fig2.patch.set_facecolor("#f5f5f0")
    fig2.suptitle("Step 2 — Each party uses their private key to compute a public key",
                  fontsize=12, fontweight="bold")

    # Alice — shows P and aP
    draw_curve(axA)
    base_style(axA, f"Alice: private key a = {a},  public key = aP", "Alice", ALICE)
    put_point(axA, P_BASE, [("P", BLACK)], marker_color=BLACK, size=80, dx=0.12, dy=0.28)
    # Choose offset for aP to avoid overlap with P if they're close
    aP_dx, aP_dy = 0.12, 0.28
    if abs(aP[0]-P_BASE[0]) < 0.7 and abs(aP[1]-P_BASE[1]) < 1.5:
        aP_dx, aP_dy = 0.12, -0.55
    put_point(axA, aP,
              [("aP  (public key)", BLACK),
               (f"{a}P", RED)],
              marker_color=BLACK, size=120, dx=aP_dx, dy=aP_dy)

    # Bob — shows P and bP
    draw_curve(axB)
    base_style(axB, f"Bob: private key b = {b},  public key = bP", "Bob", BOB)
    put_point(axB, P_BASE, [("P", BLACK)], marker_color=BLACK, size=80, dx=0.12, dy=0.28)
    bP_dx = -1.1 if abs(bP[0]-P_BASE[0]) < 0.7 else 0.12
    bP_dy = 0.70
    put_point(axB, bP,
              [("bP  (public key)", BLACK),
               (f"{b}P", RED)],
              marker_color=BLACK, size=120, dx=bP_dx, dy=bP_dy)

    step_box(fig2,
             f"Step 2 / 4  ·  "
             f"aP = {a}P needs {s_aP} point-addition(s)  |  "
             f"bP = {b}P needs {s_bP} point-addition(s)  |  "
             f"Sub-total = {total_pub} ops")
    fig2.tight_layout(rect=[0, 0.06, 1, 0.97])
    fig2.savefig("ecc_step2.png", dpi=150, bbox_inches="tight")
    print("[Saved] ecc_step2.png")

    # ════════════════════════════════════════════════════════
    #  FIGURE 3  — Public keys exchanged
    # ════════════════════════════════════════════════════════
    fig3, (axA, axB) = plt.subplots(1, 2, figsize=(13, 6.5))
    fig3.patch.set_facecolor("#f5f5f0")
    fig3.suptitle("Step 3 — Public keys are exchanged over the open channel",
                  fontsize=12, fontweight="bold")

    def offset_for(pt, others, default_dx=0.12, default_dy=0.50):
        """Return (dx, dy) offset pushing label away from nearby points."""
        for other in others:
            if other is not None and abs(pt[0]-other[0]) < 0.8 and abs(pt[1]-other[1]) < 1.6:
                return default_dx, -0.75
        return default_dx, default_dy

    # ── Alice's view: P  +  aP (own)  +  bP (received from Bob) ──
    draw_curve(axA)
    base_style(axA, "Alice receives bP from Bob", "Alice", ALICE)

    p_dx3A,  p_dy3A  = 0.12, 0.50
    aP_dx3A, aP_dy3A = offset_for(aP,  [P_BASE, bP])
    bP_dx3A, bP_dy3A = offset_for(bP,  [P_BASE, aP])

    put_point(axA, P_BASE, [("P", BLACK)],
              marker_color=BLACK, size=80, dx=p_dx3A, dy=p_dy3A)
    put_point(axA, aP,
              [("aP  (own)", BLACK), (f"{a}P", RED)],
              marker_color=BLACK, size=110, dx=aP_dx3A, dy=aP_dy3A)
    put_point(axA, bP,
              [("bP  (received from Bob)", BLACK), (f"{b}P", BLACK)],
              marker_color=BLACK, size=110, dx=bP_dx3A, dy=bP_dy3A)

    # ── Bob's view: P  +  bP (own)  +  aP (received from Alice) ──
    draw_curve(axB)
    base_style(axB, "Bob receives aP from Alice", "Bob", BOB)

    p_dx3B,  p_dy3B  = 0.12, 0.50
    bP_dx3B, bP_dy3B = offset_for(bP,  [P_BASE, aP])
    aP_dx3B, aP_dy3B = offset_for(aP,  [P_BASE, bP])

    put_point(axB, P_BASE, [("P", BLACK)],
              marker_color=BLACK, size=80, dx=p_dx3B, dy=p_dy3B)
    put_point(axB, bP,
              [("bP  (own)", BLACK), (f"{b}P", RED)],
              marker_color=BLACK, size=110, dx=bP_dx3B, dy=bP_dy3B)
    put_point(axB, aP,
              [("aP  (received from Alice)", BLACK), (f"{a}P", BLACK)],
              marker_color=BLACK, size=110, dx=aP_dx3B, dy=aP_dy3B)

    # Central exchange label
    fig3.text(0.505, 0.60, "Alice sends aP  ──▶",
              ha="center", fontsize=10, color=ALICE, fontweight="bold")
    fig3.text(0.505, 0.48, "◀──  Bob sends bP",
              ha="center", fontsize=10, color=BOB, fontweight="bold")

    step_box(fig3, "Step 3 / 4  ·  Public keys exchanged over open channel  ·  No new point-additions")
    fig3.tight_layout(rect=[0, 0.06, 1, 0.97])
    fig3.savefig("ecc_step3.png", dpi=150, bbox_inches="tight")
    print("[Saved] ecc_step3.png")

    # ════════════════════════════════════════════════════════
    #  FIGURE 4  — Shared secret only
    # ════════════════════════════════════════════════════════
    fig4, (axA, axB) = plt.subplots(1, 2, figsize=(13, 6.5))
    fig4.patch.set_facecolor("#f5f5f0")
    fig4.suptitle("Step 4 — Both parties independently derive the same shared secret",
                  fontsize=12, fontweight="bold")

    def ss_offset(pt):
        """Push shared-secret label upward, or downward if near top of plot."""
        if pt[1] > 3.5:
            return 0.12, -0.90
        return 0.12, 0.60

    # ── Alice: only show a(bP) in red ────────────────────────────
    draw_curve(axA)
    base_style(axA, f"Alice computes  a(bP)  =  {a}({b}P)", "Alice", ALICE)
    if abP is not None:
        sdx, sdy = ss_offset(abP)
        put_point(axA, abP,
                  [(f"{a}({b}P)  =  Private Key", RED)],
                  marker_color=RED, size=170, dx=sdx, dy=sdy)

    # ── Bob: only show b(aP) in red ──────────────────────────────
    draw_curve(axB)
    base_style(axB, f"Bob computes  b(aP)  =  {b}({a}P)", "Bob", BOB)
    if baP is not None:
        sdx2, sdy2 = ss_offset(baP)
        put_point(axB, baP,
                  [(f"{b}({a}P)  =  Private Key", RED)],
                  marker_color=RED, size=170, dx=sdx2, dy=sdy2)

    match = (abP is not None and baP is not None and
             abs(abP[0]-baP[0]) < 1e-5 and abs(abP[1]-baP[1]) < 1e-5)
    match_str = "✓  a(bP) = b(aP)  —  shared secret verified!" if match else "✗  mismatch"

    step_box(fig4,
             f"Step 4 / 4  ·  "
             f"a(bP): {s_abP} ops  |  b(aP): {s_baP} ops  |  "
             f"Sub-total = {total_shared} ops  |  "
             f"Grand total = {grand_total} point-addition(s)  ·  {match_str}")
    fig4.tight_layout(rect=[0, 0.06, 1, 0.97])
    fig4.savefig("ecc_step4.png", dpi=150, bbox_inches="tight")
    print("[Saved] ecc_step4.png")

    plt.show()
    print("\nAll done. Files: ecc_step1.png  ecc_step2.png  ecc_step3.png  ecc_step4.png")


if __name__ == "__main__":
    main()
