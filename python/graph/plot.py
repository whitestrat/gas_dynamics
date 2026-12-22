"""Графики величин, зависящих только от x или только от t."""

from .style import DARK, LINES, make_axes


def plot(calc, *names):
    if not names:
        raise ValueError("Укажите хотя бы одну величину")

    kinds = set()
    for name in names:
        if name not in calc.quantities:
            raise ValueError(f"Величина {name!r} не найдена")
        kinds.add(calc.quantities[name]["type"])

    if kinds == {"f_x"}:
        axis = "x"
    elif kinds == {"f_t"}:
        axis = "t"
    else:
        raise ValueError("plot() принимает величины одного типа: f_x или f_t")

    coordinates = calc.load(axis)
    title = names[0] if len(names) == 1 else ""
    fig, ax = make_axes(title, axis, title)

    for i, name in enumerate(names):
        color = LINES[i % len(LINES)]
        ax.plot(coordinates, calc.load(name), color=color, linewidth=2, label=name.replace("_", " "))

    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
              frameon=False, labelcolor=DARK, fontsize=12)
    return fig, ax
