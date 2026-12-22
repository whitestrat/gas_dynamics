"""Диаграмма x-t задачи Римана."""

from .style import MUTED, SAND, DARK, make_axes


def riemann_xt(calc):
    t = calc.load("t")
    x = calc.load("x")

    fig, ax = make_axes("", "x", "t")

    def draw(name, label=None, width=2):
        positions = calc.load(name)
        ax.plot(positions, t, color=SAND, linestyle="-", linewidth=width, label=label)

    for side, title in (("left", "Left"), ("right", "Right")):

        shock = f"x_{side}_shock"
        if shock in calc.quantities:
            draw(shock, f"{title} shock", width=2.5)
            continue

        # Волна разрежения
        head = f"x_{side}_head"
        tail = f"x_{side}_tail"

        if head in calc.quantities and tail in calc.quantities:
            draw(head, f"{title} rarefaction")
            draw(tail)

            for i in range(1, 6):
                fan = f"x_{side}_fan_{i}"
                if fan in calc.quantities:
                    draw(fan, width=1)

    # Контактный разрыв
    if "x_contact" in calc.quantities:
        ax.plot(
            calc.load("x_contact"), t,
            color=MUTED,
            linestyle="--",
            linewidth=2,
            label="Contact discontinuity"
        )

    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(t.min(), t.max())

    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
              frameon=False, labelcolor=DARK, fontsize=12)

    return fig, ax
