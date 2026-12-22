"""Диаграмма p-u задачи Римана по сохранённым волновым кривым."""

from .style import DARK, ACCENT, LIGHT, SAND, make_axes


def riemann_pu(calc):
    p = calc.load("curve_pressure")
    u_left = calc.load("curve_u_left")
    u_right = calc.load("curve_u_right")

    states = calc.task.states

    fig, ax = make_axes("", "u", "p")

    for u, side, color in (
        (u_left, "left", DARK),
        (u_right, "right", ACCENT),
    ):
        p0 = states[side]["pressure"]
        rarefaction = p <= p0
        shock = p >= p0
        ax.plot(u[rarefaction], p[rarefaction], color=color, linestyle="--",
                linewidth=2, label=side + ": rarefaction wave")
        ax.plot(u[shock], p[shock], color=color, linewidth=2, label=side + ": shock wave")
        ax.scatter(states[side]["velocity"], p0, color=color, s=65, zorder=4,
                   edgecolors=LIGHT)

    u_star = calc.load("u_star")[0]
    p_star = calc.load("p_star")[0]
    ax.scatter(u_star, p_star, facecolor="none", marker="o", s=60,
               edgecolors=SAND, lw=2, zorder=4, label="start state")

    positive = p[p > 0]
    if positive.size and positive.max() / positive.min() > 100:
        ax.set_yscale("log")

    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
              frameon=False, labelcolor=DARK, fontsize=12)
    return fig, ax
