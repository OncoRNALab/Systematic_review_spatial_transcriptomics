#!/usr/bin/env python
"""High-resolution flowcell scatter plot with interactive coordinate picker.

Generates:
  - flowcell_fiducials_highres.png  (full view)
  - zoom_top_left.png               (corner zoom)
  - fiducial_picker.html            (click anywhere to capture X,Y)

On HPC (no DISPLAY), open fiducial_picker.html in your browser.
"""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GRID_BINS = 3000


def load_barcodes(path):
    print("1. Loading barcode file...")
    df = pd.read_csv(
        path,
        sep="_",
        header=None,
        usecols=[2, 3],
        names=["X", "Y"],
    )
    print(f"   Loaded {len(df):,} coordinates")
    return df


def build_density_grid(df, nbins=GRID_BINS):
    print(f"2. Building {nbins}x{nbins} density grid...")
    grid, xedges, yedges = np.histogram2d(
        df["X"], df["Y"], bins=nbins,
    )
    extent = (xedges[0], xedges[-1], yedges[0], yedges[-1])
    occupied = int(np.count_nonzero(grid))
    print(f"   {occupied:,} occupied bins")
    return grid, extent


def save_static_pngs(df, grid, extent, output_wide, output_zoom):
    xmin, xmax, ymin, ymax = extent
    print("3. Generating high-contrast scatter plot...")

    fig, ax = plt.subplots(figsize=(20, 20), dpi=300)
    ax.scatter(df["X"], df["Y"], s=0.01, c="black", alpha=0.15, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("Find the White Concentric Circle Voids")
    ax.set_xlabel("X (Nanometers)")
    ax.set_ylabel("Y (Nanometers)")

    print(f"4. Saving wide high-res plot to {output_wide}...")
    fig.savefig(output_wide, dpi=300, bbox_inches="tight")

    print("5. Saving cropped zoom-in...")
    ax.set_xlim(xmin, xmin + (xmax - xmin) * 0.25)
    ax.set_ylim(ymin, ymin + (ymax - ymin) * 0.25)
    fig.savefig(output_zoom, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"   Saved: {output_wide}, {output_zoom}")


def write_interactive_html(grid, extent, output_path, n_points, output_coords_name):
    import plotly.graph_objects as go

    xmin, xmax, ymin, ymax = extent
    print(f"6. Writing interactive picker ({n_points:,} points)...")

    x_centers = np.linspace(xmin, xmax, grid.shape[0])
    y_centers = np.linspace(ymin, ymax, grid.shape[1])

    fig = go.Figure(
        data=go.Heatmap(
            x=x_centers,
            y=y_centers,
            z=np.log1p(grid.T),
            colorscale=[
                [0.0, "white"],
                [0.3, "#cccccc"],
                [0.7, "#333333"],
                [1.0, "black"],
            ],
            showscale=True,
            colorbar=dict(title="log(1 + density)"),
            hovertemplate="X: %{x:,.0f}<br>Y: %{y:,.0f}<extra></extra>",
        )
    )
    fig.update_layout(
        title=f"Click to capture coordinates ({n_points:,} barcodes)",
        xaxis_title="X (Nanometers)",
        yaxis_title="Y (Nanometers)",
        yaxis_scaleanchor="x",
        yaxis_scaleratio=1,
        width=1100,
        height=1000,
        dragmode="zoom",
    )

    plot_div = fig.to_html(
        full_html=False,
        include_plotlyjs="cdn",
        div_id="fiducial-plot",
        config={"scrollZoom": True, "displayModeBar": True},
    )

    html = f"""<!DOCTYPE html>
<html>
<head>
  <meta charset="utf-8">
  <title>Fiducial Coordinate Picker</title>
  <style>
    body {{ font-family: sans-serif; margin: 20px; }}
    .toolbar {{ margin-bottom: 12px; display: flex; gap: 10px; align-items: center; flex-wrap: wrap; }}
    button {{ padding: 8px 14px; font-size: 14px; cursor: pointer; }}
    #coords-table {{ border-collapse: collapse; margin-top: 16px; }}
    #coords-table th, #coords-table td {{ border: 1px solid #ccc; padding: 6px 12px; text-align: right; }}
    #coords-table th {{ background: #f0f0f0; }}
    .hint {{ color: #555; margin-bottom: 8px; }}
    #cursor-pos {{ font-family: monospace; color: #333; }}
  </style>
</head>
<body>
  <h2>Fiducial Coordinate Picker</h2>
  <p class="hint">
    <b>Click anywhere</b> on the plot to capture X,Y coordinates (works on voids too).
    Zoom in first for precision. Markers appear on captured points.
  </p>
  <div class="toolbar">
    <button onclick="downloadCoords('json')">Download JSON</button>
    <button onclick="downloadCoords('csv')">Download CSV</button>
    <button onclick="clearCoords()">Clear all</button>
    <button onclick="undoLast()">Undo last</button>
    <span id="cursor-pos">Hover over plot to preview coordinates</span>
  </div>
  {plot_div}
  <table id="coords-table">
    <thead><tr><th>#</th><th>X (nm)</th><th>Y (nm)</th><th></th></tr></thead>
    <tbody id="coords-body"></tbody>
  </table>
  <script>
    const captured = [];
    const gd = document.getElementById("fiducial-plot");

    function pixelToData(event) {{
      const fl = gd._fullLayout;
      const xax = fl.xaxis;
      const yax = fl.yaxis;
      const offset = gd.getBoundingClientRect();
      const xPx = event.clientX - offset.left - fl.margin.l;
      const yPx = event.clientY - offset.top - fl.margin.t;
      const x = xax.p2l(xPx);
      const y = yax.p2l(yPx);
      return {{ x: Math.round(x), y: Math.round(y) }};
    }}

    gd.addEventListener("mousemove", function (event) {{
      if (!gd._fullLayout) return;
      const c = pixelToData(event);
      document.getElementById("cursor-pos").textContent =
        "Cursor: X=" + c.x.toLocaleString() + "  Y=" + c.y.toLocaleString() + " nm  (click to capture)";
    }});

    gd.addEventListener("click", function (event) {{
      if (!gd._fullLayout) return;
      if (event.target.closest(".modebar")) return;
      const c = pixelToData(event);
      captured.push(c);
      updateMarkers();
      updateTable();
    }});

    function updateMarkers() {{
      const xs = captured.map(c => c.x);
      const ys = captured.map(c => c.y);
      const labels = captured.map((_, i) => String(i + 1));
      const trace = {{
        x: xs, y: ys, mode: "markers+text", text: labels,
        textposition: "top center",
        marker: {{ size: 12, color: "red", symbol: "cross", line: {{ width: 2, color: "darkred" }} }},
        textfont: {{ color: "red", size: 11 }},
        name: "selected", hovertemplate: "#%{{text}}<br>X: %{{x:,.0f}}<br>Y: %{{y:,.0f}}<extra></extra>",
      }};
      const idx = gd.data.length > 1 ? 1 : -1;
      if (idx >= 0) {{
        Plotly.restyle(gd, {{ x: [xs], y: [ys], text: [labels] }}, [1]);
      }} else {{
        Plotly.addTraces(gd, trace);
      }}
    }}

    function updateTable() {{
      const tbody = document.getElementById("coords-body");
      tbody.innerHTML = "";
      captured.forEach((c, i) => {{
        const row = document.createElement("tr");
        row.innerHTML =
          "<td>" + (i + 1) + "</td>" +
          "<td>" + c.x.toLocaleString() + "</td>" +
          "<td>" + c.y.toLocaleString() + "</td>" +
          '<td><button onclick="removeCoord(' + i + ')">remove</button></td>';
        tbody.appendChild(row);
      }});
    }}

    function removeCoord(i) {{
      captured.splice(i, 1);
      updateMarkers();
      updateTable();
    }}

    function undoLast() {{
      if (captured.length) {{
        captured.pop();
        updateMarkers();
        updateTable();
      }}
    }}

    function clearCoords() {{
      captured.length = 0;
      if (gd.data.length > 1) Plotly.deleteTraces(gd, 1);
      updateTable();
    }}

    function downloadCoords(fmt) {{
      if (!captured.length) {{
        alert("No coordinates captured yet. Click on the plot first.");
        return;
      }}
      let content, mime, filename;
      if (fmt === "csv") {{
        content = "index,X,Y\\n" + captured.map((c, i) =>
          (i + 1) + "," + c.x + "," + c.y).join("\\n");
        mime = "text/csv";
        filename = "selected_coordinates.csv";
      }} else {{
        content = JSON.stringify({{ n_selected: captured.length, coordinates: captured }}, null, 2);
        mime = "application/json";
        filename = "{output_coords_name}";
      }}
      const blob = new Blob([content], {{ type: mime }});
      const url = URL.createObjectURL(blob);
      const link = document.createElement("a");
      link.href = url;
      link.download = filename;
      link.click();
      URL.revokeObjectURL(url);
    }}
  </script>
</body>
</html>
"""
    output_path = Path(output_path).resolve()
    output_path.write_text(html, encoding="utf-8")
    print(f"   Saved: {output_path}")
    return output_path


def main():
    parser = argparse.ArgumentParser(description="Flowcell scatter plot + coordinate picker")
    parser.add_argument("--barcodes", required=True, help="Barcode table path.")
    parser.add_argument("--output-wide", default="flowcell_fiducials_highres.png", help="Full-view PNG.")
    parser.add_argument("--output-zoom", default="zoom_top_left.png", help="Zoomed PNG.")
    parser.add_argument("--output-html", default="fiducial_picker.html", help="Interactive picker HTML.")
    parser.add_argument(
        "--output-coords-name",
        default="selected_coordinates.json",
        help="Default downloaded JSON filename inside HTML.",
    )
    parser.add_argument("--grid-bins", type=int, default=GRID_BINS, help="Histogram bins per axis.")
    parser.add_argument(
        "--no-png",
        action="store_true",
        help="Skip PNG generation (faster if you only need the interactive picker)",
    )
    parser.add_argument(
        "--html-only",
        action="store_true",
        help="Only generate the interactive HTML picker",
    )
    args = parser.parse_args()

    df = load_barcodes(args.barcodes)
    x_min, x_max = int(df["X"].min()), int(df["X"].max())
    y_min, y_max = int(df["Y"].min()), int(df["Y"].max())
    print(f"   Data ranges: X=[{x_min:,}, {x_max:,}], Y=[{y_min:,}, {y_max:,}]")

    grid, extent = build_density_grid(df, nbins=args.grid_bins)

    if not args.html_only and not args.no_png:
        save_static_pngs(df, grid, extent, args.output_wide, args.output_zoom)

    html_path = write_interactive_html(
        grid, extent, args.output_html, len(df), args.output_coords_name
    )

    print()
    print("*** Done ***")
    if not args.html_only and not args.no_png:
        print(f"  PNG (full):   {Path(args.output_wide).resolve()}")
        print(f"  PNG (zoom):   {Path(args.output_zoom).resolve()}")
    print(f"  HTML picker:  {html_path}")
    print()
    print("Open fiducial_picker.html in your browser.")
    print("  - Hover to preview coordinates")
    print("  - Click to capture a position (works on voids too)")
    print("  - Download JSON or CSV when done")


if __name__ == "__main__":
    main()
