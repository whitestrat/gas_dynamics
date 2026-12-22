"""Пространственные профили величин f_xt в выбранный момент времени."""

from .style import DARK, LINES, make_axes


def plot_time_layer(calc, *names, layer=-1):
    if not names:
        raise ValueError("Укажите хотя бы одну величину")

    for name in names:
        if name not in calc.quantities:
            raise ValueError(f"Величина {name!r} не найдена")
        if calc.quantities[name]["type"] != "f_xt":
            raise ValueError(f"'{name}' не относится к f_xt")

    x = calc.load("x")
    time = calc.load("t")[layer]
    values = calc.load_layer(layer)
    y_label = names[0] if len(names) == 1 else ""
    fig, ax = make_axes(f"t = {time:.4g}", r"$x$", ylabel=y_label)

    for i, name in enumerate(names):
        color = LINES[i % len(LINES)]
        ax.plot(x, values[name], color=color, linewidth=2, label=name)

    if len(names) > 1:
        ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
                  labelcolor=DARK)
    return fig, ax
