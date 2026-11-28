"""
ECC (Elliptic Curve Cryptography) Visualizer
Elliptic curve: y² = x³ - x + 3
Base point P = (1, √3)
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from fractions import Fraction
import math

# ─────────────────────────────────────────
# Curve parameters (over the real numbers, not a finite field)
# ─────────────────────────────────────────
A = -1      # y² = x³ + Ax + B
B = 3

# ─────────────────────────────────────────
# Elliptic-curve point arithmetic over the real numbers
# ─────────────────────────────────────────

def point_add(P, Q):
    """
    Elliptic-curve point addition over the real numbers.
    P and Q are (x, y) tuples, or None (the point at infinity).
    """
    if P is None:
        return Q
    if Q is None:
        return P

    x1, y1 = P
    x2, y2 = Q

    # P + (-P) is the point at infinity
    if abs(x1 - x2) < 1e-10 and abs(y1 + y2) < 1e-10:
        return None

    # Tangent line (point doubling)
    if abs(x1 - x2) < 1e-10 and abs(y1 - y2) < 1e-10:
        if abs(y1) < 1e-10:
            return None
        lam = (3 * x1**2 + A) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)

    x3 = lam**2 - x1 - x2
    y3 = lam * (x1 - x3) - y1
    return (x3, y3)


def scalar_multiply(k, P):
    """
    Compute kP using the double-and-add algorithm,
    while recording each intermediate point and operation type.
    """
    if k == 0:
        return None, [], 0

    steps = []          # Record each operation
    add_count = 0       # Count point operations, including doublings

    # Convert k to binary (the leading 1 is handled by the initial point)
    bits = bin(k)[2:]   # e.g. k=7 → '111'

    R = P               # Current result
    N = P               # Current doubled point

    # Record the initial point P
    steps.append({
        'operation': 'init',
        'description': f'Initial point P',
        'point': R,
        'label': 'P',
        'n': 1
    })

    n_current = 1       # Multiple represented by N

    for bit in bits[1:]:
        # Double
        N = point_add(N, N)
        n_current *= 2
        add_count += 1
        steps.append({
            'operation': 'double',
            'description': f'Doubling: {n_current//2}P → {n_current}P',
            'point': N,
            'label': f'{n_current}P',
            'n': n_current
        })

        if bit == '1':
            R = point_add(R, N)
            add_count += 1
            r_n = None  # The intermediate result is tracked through the step log
            steps.append({
                'operation': 'add',
                'description': f'Addition: current result + {n_current}P',
                'point': R,
                'label': f'Intermediate result',
                'n': None
            })

    # Label the final result
    steps[-1]['label'] = f'{k}P'
    steps[-1]['n'] = k

    return R, steps, add_count


def double_and_add_count(k):
    """
    Count only the point operations required by double-and-add, including doublings.
    """
    bits = bin(k)[2:]
    doubles = len(bits) - 1
    adds = bits[1:].count('1')
    return doubles + adds


# ─────────────────────────────────────────
# Plotting functions
# ─────────────────────────────────────────

COLORS = {
    'curve': '#1a73e8',
    'background': '#0f1117',
    'grid': '#2a2d3a',
    'text': '#e8eaf0',
    'point_colors': [
        '#ff6b6b',  # P
        '#ffd166',  # 2P
        '#06d6a0',  # 4P
        '#a8dadc',  # 6P
        '#f4a261',  # 7P (or kP)
        '#c77dff',
        '#48cae4',
        '#e9c46a',
    ]
}


def plot_curve_only(ax=None):
    """Plot the elliptic curve on the given axes (without points) and return ax."""
    if ax is None:
        fig, ax = plt.subplots()

    x_vals = np.linspace(-2.5, 3.0, 2000)
    y_sq = x_vals**3 + A * x_vals + B
    x_valid = x_vals[y_sq >= 0]
    y_sq_valid = y_sq[y_sq >= 0]

    y_pos = np.sqrt(y_sq_valid)
    y_neg = -y_pos

    ax.plot(x_valid, y_pos, color=COLORS['curve'], lw=2.2, label=r'$y^2 = x^3 - x + 3$')
    ax.plot(x_valid, y_neg, color=COLORS['curve'], lw=2.2)

    return ax


def task1_plot():
    """Task 1: plot the elliptic curve and mark P = (1, √3)."""
    fig, ax = plt.subplots(figsize=(9, 7),
                           facecolor=COLORS['background'])
    ax.set_facecolor(COLORS['background'])

    plot_curve_only(ax)

    # Point P
    px, py = 1.0, math.sqrt(3)
    ax.scatter([px], [py], color='#ff6b6b', s=90, zorder=5)
    ax.annotate(f'  P = (1, √3)\n  ≈ (1, {py:.4f})',
                xy=(px, py), fontsize=10, color='#ff6b6b',
                va='bottom')

    # Style the plot
    ax.axhline(0, color=COLORS['grid'], lw=0.8)
    ax.axvline(0, color=COLORS['grid'], lw=0.8)
    ax.grid(True, color=COLORS['grid'], linestyle='--', lw=0.5, alpha=0.6)
    ax.set_xlabel('x', color=COLORS['text'], fontsize=12)
    ax.set_ylabel('y', color=COLORS['text'], fontsize=12)
    ax.set_title(r'Elliptic curve  $y^2 = x^3 - x + 3$  and base point $P$',
                 color=COLORS['text'], fontsize=14, pad=14)
    ax.tick_params(colors=COLORS['text'])
    for spine in ax.spines.values():
        spine.set_edgecolor(COLORS['grid'])
    ax.legend(facecolor='#1e2130', edgecolor=COLORS['grid'],
              labelcolor=COLORS['text'], fontsize=10)

    plt.tight_layout()
    plt.show()


def task3_plot(k, P_base):
    """
    Task 3: compute kP using double-and-add,
    and mark all intermediate milestone points (P, 2P, 4P, …, kP) on the plot.
    """
    _, steps, add_count = scalar_multiply(k, P_base)

    # Collect points worth displaying: powers-of-two multiples and the final result
    milestone_ns = set()
    n = 1
    while n <= k:
        milestone_ns.add(n)
        n *= 2
    milestone_ns.add(k)

    milestones = {}   # n → point
    for s in steps:
        if s['n'] in milestone_ns and s['point'] is not None:
            milestones[s['n']] = s['point']

    # ── Determine the plotting range ──────────────────────────────
    all_x = [P_base[0]] + [pt[0] for pt in milestones.values() if pt]
    all_y = [P_base[1]] + [pt[1] for pt in milestones.values() if pt]

    pad_x = max(2.0, (max(all_x) - min(all_x)) * 0.25)
    pad_y = max(2.0, (max(all_y) - min(all_y)) * 0.25)

    x_min = min(all_x) - pad_x
    x_max = max(all_x) + pad_x
    y_min = min(all_y) - pad_y
    y_max = max(all_y) + pad_y

    # Ensure the curve is also within the plotting range
    x_min = min(x_min, -2.5)
    x_max = max(x_max, 3.0)

    # ── Draw the plot ─────────────────────────────────────
    fig, ax = plt.subplots(figsize=(11, 8),
                           facecolor=COLORS['background'])
    ax.set_facecolor(COLORS['background'])

    # Elliptic curve
    x_vals = np.linspace(x_min - 1, x_max + 1, 3000)
    y_sq = x_vals**3 + A * x_vals + B
    mask = y_sq >= 0
    ax.plot(x_vals[mask], np.sqrt(y_sq[mask]),
            color=COLORS['curve'], lw=2.2,
            label=r'$y^2 = x^3 - x + 3$')
    ax.plot(x_vals[mask], -np.sqrt(y_sq[mask]),
            color=COLORS['curve'], lw=2.2)

    # Mark the milestone points
    sorted_ns = sorted(milestones.keys())
    legend_handles = []

    for i, n in enumerate(sorted_ns):
        pt = milestones[n]
        if pt is None:
            continue
        color = COLORS['point_colors'][i % len(COLORS['point_colors'])]
        label_str = 'P' if n == 1 else f'{n}P'

        ax.scatter([pt[0]], [pt[1]], color=color, s=100,
                   zorder=6, edgecolors='white', linewidths=0.6)
        ax.annotate(f' {label_str}\n ({pt[0]:.3f}, {pt[1]:.3f})',
                    xy=(pt[0], pt[1]),
                    fontsize=8.5, color=color,
                    xytext=(8, 6), textcoords='offset points',
                    bbox=dict(boxstyle='round,pad=0.2',
                              facecolor='#1e2130', alpha=0.7,
                              edgecolor=color, lw=0.8))
        patch = mpatches.Patch(color=color, label=f'{label_str} = ({pt[0]:.4f}, {pt[1]:.4f})')
        legend_handles.append(patch)

    # Style the plot
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.axhline(0, color=COLORS['grid'], lw=0.8)
    ax.axvline(0, color=COLORS['grid'], lw=0.8)
    ax.grid(True, color=COLORS['grid'], linestyle='--', lw=0.5, alpha=0.5)
    ax.set_xlabel('x', color=COLORS['text'], fontsize=12)
    ax.set_ylabel('y', color=COLORS['text'], fontsize=12)
    ax.set_title(
        f'Scalar multiplication on $y^2 = x^3 - x + 3$  with $k = {k}\n'
        f'Double-and-add requires {add_count} point operations',
        color=COLORS['text'], fontsize=13, pad=14)
    ax.tick_params(colors=COLORS['text'])
    for spine in ax.spines.values():
        spine.set_edgecolor(COLORS['grid'])

    curve_patch = mpatches.Patch(color=COLORS['curve'],
                                 label=r'$y^2=x^3-x+3$')
    ax.legend(handles=[curve_patch] + legend_handles,
              facecolor='#1e2130', edgecolor=COLORS['grid'],
              labelcolor=COLORS['text'], fontsize=9,
              loc='best')

    plt.tight_layout()
    plt.show()

    return milestones, add_count


# ─────────────────────────────────────────
# Main program
# ─────────────────────────────────────────

def main():
    P_base = (1.0, math.sqrt(3))

    print("=" * 55)
    print("  ECC elliptic-curve scalar multiplication demonstration")
    print("  Curve: y² = x³ - x + 3")
    print(f"  Base point: P = (1, √3) ≈ (1, {math.sqrt(3):.6f})")
    print("=" * 55)

    # ── Task 1: plot the curve and P ──────────────────────────
    print("\n[Task 1] Plotting the elliptic curve and base point P ...")
    task1_plot()

    # ── Tasks 2 and 3: prompt the user to enter k ──────────────────────
    while True:
        try:
            k_input = input("\nEnter a positive integer k to calculate kP, or q to quit: ").strip()
            if k_input.lower() == 'q':
                print("Program ended.")
                break

            k = int(k_input)
            if k <= 0:
                print("  Please enter a positive integer.")
                continue

            # Task 2: count point operations
            count = double_and_add_count(k)
            print(f"\n[Task 2] Using the double-and-add algorithm:")
            print(f"  k = {k}  →  Binary representation = {bin(k)}")
            print(f"  Required point operations (including doublings): {count}")
            print(f"    · Point doublings: {len(bin(k)[2:]) - 1}")
            print(f"    · Point additions: {bin(k)[2:][1:].count('1')}")

            # Task 3: plot the points and print their coordinates
            print(f"\n[Task 3] Computing and plotting P, intermediate multiples, and {k}P ...")
            milestones, _ = task3_plot(k, P_base)

            print(f"\n  Coordinates of key points (over the real numbers):")
            for n in sorted(milestones.keys()):
                pt = milestones[n]
                label = 'P' if n == 1 else f'{n}P'
                if pt is None:
                    print(f"  {label:6s} = Point at infinity")
                else:
                    print(f"  {label:6s} = ({pt[0]:.8f},  {pt[1]:.8f})")

        except ValueError:
            print("  Invalid input. Please enter an integer.")
        except KeyboardInterrupt:
            print("\nProgram interrupted.")
            break


if __name__ == "__main__":
    main()
