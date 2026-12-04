import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    from itertools import product

    import marimo as mo
    import numpy as np
    from matplotlib.figure import Figure

    return Figure, mo, np, product


@app.cell
def _(mo):
    mo.md("""
    # Build the α-uranium lattice

    Add cells along X, Y, or Z and drag the plot to rotate it.
    The darker outline marks the original cell, with its three vectors and four labeled atoms.
    """)
    return


@app.cell
def _(mo):
    x_cells, y_cells, z_cells = [
        mo.ui.slider(1, 6, step=1, value=1, label=f"{axis} cells", show_value=True, debounce=True)
        for axis in ("X", "Y", "Z")
    ]
    mo.hstack([x_cells, y_cells, z_cells], widths="equal", gap=1)
    return x_cells, y_cells, z_cells


@app.cell
def _(np):
    # Cell vectors in Å and atom positions in fractional coordinates from relax.lmp.
    vectors = np.diag([2.8361, 5.7604, 4.9551])
    basis = np.array([
        [0.0, 0.1015, 0.25],
        [0.0, 0.8985, 0.75],
        [0.5, 0.6015, 0.25],
        [0.5, 0.3985, 0.75],
    ])
    return basis, vectors


@app.cell
def _(basis, np, product, vectors, x_cells, y_cells, z_cells):
    counts = (int(x_cells.value), int(y_cells.value), int(z_cells.value))
    cell_origins = np.array(list(product(*(range(count) for count in counts))))
    atoms = (cell_origins[:, None, :] + basis) @ vectors
    return atoms, counts


@app.cell
def _(Figure):
    figure = Figure(figsize=(7.1, 5.4), facecolor="white")
    ax = figure.add_axes((0.02, 0.07, 0.96, 0.92), projection="3d", proj_type="ortho")
    ax.view_init(elev=20, azim=-53)
    return ax, figure


@app.cell
def _(atoms, ax, counts, figure, mo, np, product, vectors):
    # Keep the viewing angle when any cell count changes.
    elev, azim, roll = ax.elev, ax.azim, ax.roll
    ax.clear()
    ax.view_init(elev=elev, azim=azim, roll=roll)
    ax.set_axis_off()

    for dimensions, color, width in [(counts, "#c6cfd7", 0.7), ((1, 1, 1), "#708292", 1.25)]:
        # Draw continuous grid lines along each axis through the cell corners.
        for axis, vector in enumerate(vectors):
            corner_ranges = [range(count + 1) for count in dimensions]
            corner_ranges[axis] = range(1)
            for corner in product(*corner_ranges):
                start = np.array(corner) @ vectors
                end = start + dimensions[axis] * vector
                ax.plot(*np.stack((start, end)).T, color=color, lw=width)

    blue, orange, green = "#1768a6", "#b94d16", "#17604e"
    # The dashed rectangle shows the midplane of the original cell.
    yz_corners = [(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)]
    midplane = np.array([(0.5, y, z) for y, z in yz_corners]) @ vectors
    ax.plot(*midplane.T, color=orange, linestyle="--", linewidth=1.0, alpha=0.55)

    for index, vector in enumerate(vectors, start=1):
        ax.quiver(0, 0, 0, *vector, color=green, linewidth=2.2, arrow_length_ratio=0.08)
        ax.text(*(vector * 1.12), f"$\\mathbf{{a}}_{index}$", color=green,
                fontsize=14, ha="center", va="center")

    for start, color, label in [(0, blue, "On each cell's face"), (2, orange, "Halfway along X")]:
        if len(atoms) > 1:
            copies = atoms[1:, start:start + 2].reshape(-1, 3)
            ax.scatter(*copies.T, s=42, c=color, edgecolors="white",
                       linewidths=0.55, alpha=0.72, depthshade=False)
        ax.scatter(*atoms[0, start:start + 2].T, s=135, c=color, edgecolors="white",
                   linewidths=1.5, depthshade=False, label=label)
    for index, atom in enumerate(atoms[0], start=1):
        label_pos = atom + np.array([0, 0, 0.30])
        ax.text(*label_pos, f"$\\mathrm{{U}}_{index}$", color=blue if index <= 2 else orange,
                fontsize=12, ha="center", va="bottom")

    lengths = np.array(counts) * np.linalg.norm(vectors, axis=1)
    for set_limits, length in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), lengths):
        set_limits(-0.15 * length, 1.20 * length)
    ax.set_box_aspect(lengths, zoom=1.15)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.035), ncols=2, frameon=False)
    dimensions_label = " × ".join(map(str, counts))
    mo.vstack([mo.md(f"**{dimensions_label} cells · {atoms.shape[0] * atoms.shape[1]} uranium atoms**"),
               mo.mpl.interactive(figure)])
    return


if __name__ == "__main__":
    app.run()
