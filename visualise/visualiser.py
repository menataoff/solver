from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import PowerNorm


class Visualiser:
    def _read_csv(self, csv_paths, labels):
        if isinstance(csv_paths, (str, Path)):
            csv_paths = [csv_paths]

        paths = [Path(path) for path in csv_paths]
        tables = [pd.read_csv(path) for path in paths]
        if not tables or any(table.empty for table in tables):
            raise ValueError("Нет данных для построения графика")

        if labels is None:
            labels = [path.stem for path in paths]
            if len(set(labels)) < len(paths):
                labels = [f"{path.parent.name} / {path.stem}" for path in paths]

        return paths, tables, labels

    def _get_save_path(self, paths, save_path, kind, extension="png"):
        if save_path:
            path = Path(save_path)
        else:
            folder = paths[0].parent
            name = paths[0].stem
            if len(paths) > 1:
                name = "comparison"
                if any(path.parent != folder for path in paths):
                    folder = Path("results/compare")
            path = folder / f"{name}_{kind}.{extension}"

        path.parent.mkdir(parents=True, exist_ok=True)
        return path if path.suffix else path.with_suffix("." + extension)

    def _create_figure(self, variables, xlabel, title):
        height = 2.6 * len(variables) + 1.4
        fig, axes = plt.subplots(len(variables), figsize=(10, height),
                                 sharex=True, squeeze=False, layout="constrained")
        axes = axes[:, 0]
        if title:
            fig.suptitle(title, fontsize=15, fontweight="bold")

        names = {"rho": "Плотность  ρ", "u": "Скорость  u", "p": "Давление  p", "t": "Время  t"}
        for ax, variable in zip(axes, variables):
            ax.set_ylabel(names.get(variable, variable))
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(alpha=0.22)
            ax.margins(x=0.02)

        axes[-1].set_xlabel(xlabel)
        return fig, axes

    def _save_figure(self, fig, path, show):
        fig.savefig(path, dpi=180)
        if show:
            plt.show()
        plt.close(fig)
        return path

    def _variables(self, table, variables):
        if isinstance(variables, str):
            return [variables]
        return variables or (["q"] if "q" in table else ["rho", "u", "p"])

    def line_format(self, style):
        # один маркер на каждую ячейку, без прореживания сетки
        formats = {"line": "-", "points": "o", "both": "-o"}
        return formats[style]

    def _plot(self, csv_paths, x, variables, kind, labels, title, save_path, show, style="line", *,
              legend_above=False):
        paths, tables, labels = self._read_csv(csv_paths, labels)
        variables = self._variables(tables[0], variables)
        fig, axes = self._create_figure(variables, x, title)

        styles = [style] * len(tables) if isinstance(style, str) else style
        for table, label, mode in zip(tables, labels, styles, strict=True):
            if "t" in table and "curve" not in table:
                if kind == "xt" and table.t.duplicated().any():
                    raise ValueError("Для нескольких траекторий нужен столбец curve")
                if kind != "xt":
                    table = table[table.t == table.t.max()]

            # отдельные ветви диаграммы не соединяем между собой
            curves = table.groupby("curve", sort=False) if "curve" in table else [(None, table)]
            for name, curve in curves:
                legend = label if name is None else f"{label} · {name}"
                for ax, variable in zip(axes, variables):
                    ax.plot(curve[x], curve[variable], self.line_format(mode),
                            label=legend, linewidth=1.3, markersize=3)

        if legend_above:
            axes[0].legend(frameon=False, ncol=len(tables), loc="lower center", bbox_to_anchor=(.5, 1))
        else:
            axes[0].legend(frameon=False, ncol=2)
        path = self._get_save_path(paths, save_path, kind)
        return self._save_figure(fig, path, show)

    def plot_profile(self, csv_paths, variables=None, labels=None, title=None,
                     save_path=None, show=True, style="both", *, legend_above=False):
        """Стиль последнего слоя — line, points, both или список стилей по файлам."""
        return self._plot(csv_paths, "x", variables, "profile", labels, title, save_path, show, style,
                          legend_above=legend_above)

    def plot_xt(self, csv_paths, labels=None, title=None, save_path=None, show=True):
        """Траектории в координатах x,t. Столбец curve разделяет характеристики."""
        return self._plot(csv_paths, "x", ["t"], "xt", labels, title, save_path, show)

    def plot_pu(self, csv_paths, labels=None, title=None, save_path=None, show=True):
        """Кривые на плоскости u,p в порядке строк CSV. Каждая ветвь имеет свой curve."""
        return self._plot(csv_paths, "u", ["p"], "pu", labels, title, save_path, show)

    def animate_profile(self, csv_paths, variables=None, labels=None, title=None,
                        save_path=None, show=True, fps=15, style="both"):
        """GIF из истории решения. Для сравнения нужны одинаковые моменты времени t."""
        paths, tables, labels = self._read_csv(csv_paths, labels)
        variables = self._variables(tables[0], variables)
        layers = [table.groupby("t") for table in tables]
        times = sorted(layers[0].groups)
        if any(sorted(layer.groups) != times for layer in layers):
            raise ValueError("Для сравнения нужны одинаковые моменты времени t")

        fig, axes = self._create_figure(variables, "x", title)
        lines = []
        for table, label in zip(tables, labels, strict=True):
            # границы осей определяем по всей истории, чтобы масштаб не прыгал
            lines.append([ax.plot(table.x, table[var], self.line_format(style), label=label, markersize=3)[0]
                          for ax, var in zip(axes, variables)])

        axes[0].legend(frameon=False, ncol=2)
        for ax in axes:
            ax.autoscale_view()
            ax.set_autoscale_on(False)
        clock = axes[0].set_title("", loc="right")

        def update(t):
            clock.set_text(f"t = {t:.6g}")
            for layer, curves in zip(layers, lines):
                frame = layer.get_group(t)
                for line, var in zip(curves, variables):
                    line.set_data(frame.x, frame[var])

        path = self._get_save_path(paths, save_path, "profile", "gif")
        animation = FuncAnimation(fig, update, frames=times, interval=1000 / fps)
        animation.save(path, writer="pillow", fps=fps)
        if show:
            plt.show()
        plt.close(fig)
        return path

    def visualise_cavity(self, profile, fps=4):
        path = Path(profile)
        def time(file):
            return float(file.stem.split("_t_")[-1])

        files = sorted(path.parent.glob(path.stem + "_t_*.csv"), key=time)
        if not files:
            raise FileNotFoundError(f"Нет временных слоёв для {path}")

        first = pd.read_csv(files[0])
        x, y = np.unique(first.x), np.unique(first.y)
        fig, ax = plt.subplots(figsize=(7, 6), layout="constrained")
        ax.set(xlabel="x", ylabel="y", aspect="equal")
        fig.suptitle("Каверна с движущейся крышкой", fontsize=16)
        # общая шкала для всех слоёв, чтобы видеть движение и при малых скоростях
        norm = PowerNorm(0.5, vmin=0, vmax=max(abs(first.u).max(), 1e-10))
        field = ax.pcolormesh(x, y, np.zeros((len(y), len(x))), cmap="magma", norm=norm)
        fig.colorbar(field, ax=ax, label="Модуль скорости")
        step = max(1, len(x) // 19)
        grid = np.s_[::step, ::step]
        X, Y = np.meshgrid(x, y)
        arrows = ax.quiver(X[grid], Y[grid], X[grid], Y[grid], color="white",
                           pivot="mid", scale=24, width=0.003, minlength=0)

        writer = PillowWriter(fps=fps)
        with writer.saving(fig, str(path.with_suffix(".gif")), dpi=110):
            for file in files:
                data = pd.read_csv(file).sort_values(["y", "x"])
                u, v = data[["u", "v"]].to_numpy().T.reshape(2, len(y), len(x))
                speed = np.hypot(u, v)
                field.set_array(speed.ravel())
                scale = np.maximum(speed, 0.02 * norm.vmax)
                arrows.set_UVC((u / scale)[grid], (v / scale)[grid])
                ax.set_title(f"t = {time(file):.3f}")
                writer.grab_frame()
        plt.close(fig)
        return path.with_suffix(".gif")
