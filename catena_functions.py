"""
Processing functions for catena_carbon.py
==========================================
Axis detection, classification, analysis, and output generation.

You should not normally need to edit this file. User-facing controls
live at the top of catena_carbon.py.
"""
import os
import sys
import textwrap

import numpy as np
from PIL import Image
from scipy.ndimage import median_filter

from catena_defaults import (
    LAB_REFS_DEFAULT, LAB_MAX_DIST, LAB_BG_DIST, LAB_LINES_DIST,
    OVERLAY_TINTS, CHART_COLORS, FACIES_LABELS, FILE_FACIES_CODE_MAP,
)


# ════════════════════════════════════════════════════════════════════════
# CN / BD FILE READING: derive %C and BD per facies from measurements
# ════════════════════════════════════════════════════════════════════════
def _parse_bd_depth(val):
    """Parse BD depth value: numeric or interval string -> mid-point in cm."""
    import re as _re
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return np.nan
    s = str(val).strip()
    try:
        return float(s)
    except (ValueError, TypeError):
        pass
    nums = _re.findall(r"\d+(?:\.\d+)?", s)
    if len(nums) >= 2:
        a, b = float(nums[0]), float(nums[1])
        return (min(a, b) + max(a, b)) / 2.0
    return np.nan


def read_cn_file(cn_path):
    """Read CN file (xls/xlsx) with columns Depth, %C, Facies.

    Returns list of dicts: [{facies_code, depth_cm, %C}, ...]
    Facies codes are uppercased.
    """
    try:
        import pandas as pd
    except ImportError:
        raise ImportError("pandas and openpyxl are required for --cn-file. "
                          "Install with: pip install pandas openpyxl")

    df = pd.read_excel(cn_path, sheet_name=0)

    # Find columns (case-insensitive)
    col_map = {c.strip().lower(): c for c in df.columns}

    depth_col = None
    for candidate in ["depth", "depth (cm)", "depth_cm"]:
        if candidate in col_map:
            depth_col = col_map[candidate]
            break
    if depth_col is None:
        # First column fallback
        depth_col = df.columns[0]

    # Carbon column: first match in C_COLUMN_CANDIDATES (catena_defaults.py),
    # ignoring capitals and spaces; organic carbon is preferred over total %C.
    import re as _re
    from catena_defaults import C_COLUMN_CANDIDATES
    _norm = lambda x: _re.sub(r"\s+", "", str(x)).lower()
    _cols = {_norm(c): c for c in df.columns}
    pctc_col = None
    for candidate in C_COLUMN_CANDIDATES:
        if _norm(candidate) in _cols:
            pctc_col = _cols[_norm(candidate)]
            break
    if pctc_col is None:
        raise ValueError(f"{cn_path}: cannot find a carbon column "
                         f"(looked for {C_COLUMN_CANDIDATES}). Available: {list(df.columns)}")
    print(f"  CN carbon column: '{pctc_col}'")

    facies_col = None
    for candidate in ["facies", "facies_code", "lithology"]:
        if candidate in col_map:
            facies_col = col_map[candidate]
            break
    if facies_col is None:
        raise ValueError(f"{cn_path}: cannot find Facies column. "
                         f"Available: {list(df.columns)}")

    import re as _re
    records = []
    for _, row in df.iterrows():
        # Extract trailing number from depth string (e.g. RC_DB130 -> 130)
        depth_str = str(row[depth_col])
        m = _re.search(r"(\d+)\s*$", depth_str)
        if not m:
            continue
        depth_cm = float(m.group(1))

        pct_c = row[pctc_col]
        try:
            pct_c = float(pct_c)
        except (ValueError, TypeError):
            continue
        if np.isnan(pct_c):
            continue

        facies = str(row[facies_col]).strip().upper()
        if facies in ("", "NAN", "NONE"):
            continue

        records.append({"facies_code": facies, "depth_cm": depth_cm, "%C": pct_c})

    return records


def read_bd_file(bd_path):
    """Read BD file (xls/xlsx): col1 = depth, col2 = bulk density (g/cm3).

    Returns list of dicts: [{depth_cm, bd}, ...]
    """
    try:
        import pandas as pd
    except ImportError:
        raise ImportError("pandas and openpyxl are required for --bd-file. "
                          "Install with: pip install pandas openpyxl")

    df = pd.read_excel(bd_path, sheet_name=0, header=None)
    if df.shape[1] < 2:
        raise ValueError(f"{bd_path}: expected at least 2 columns (depth, density).")

    # Skip header row
    df = df.iloc[1:].copy()

    records = []
    for _, row in df.iterrows():
        depth_cm = _parse_bd_depth(row.iloc[0])
        try:
            bd = float(row.iloc[1])
        except (ValueError, TypeError):
            continue
        if np.isnan(depth_cm) or np.isnan(bd):
            continue
        records.append({"depth_cm": depth_cm, "bd": bd})

    if records and max(r["bd"] for r in records) > 2.0:
        print(f"  [!] Warning: max BD = {max(r['bd'] for r in records):.2f} in {bd_path}. "
              "Expected g/cm3 (typical 0.05-1.8). Check units.")

    return records


def assign_facies_to_bd(bd_records, cn_records):
    """Assign facies to BD measurements using CN facies-depth midpoint boundaries.

    Uses the same nearest-sample midpoint rule as CarbonStock_vs_Age.py:
    each BD depth gets the facies of the nearest CN sample, with boundaries
    at midpoints between CN samples.
    """
    # Build facies-depth axis from CN records (unique depths, sorted)
    facies_depths = {}
    for r in cn_records:
        facies_depths[r["depth_cm"]] = r["facies_code"]

    fd = np.array(sorted(facies_depths.keys()))
    fc = np.array([facies_depths[d] for d in fd])

    if len(fd) == 0:
        return bd_records  # no facies info, return as-is

    # Midpoint boundaries
    if len(fd) == 1:
        for r in bd_records:
            r["facies_code"] = fc[0]
    else:
        edges = (fd[:-1] + fd[1:]) / 2.0
        for r in bd_records:
            idx = int(np.searchsorted(edges, r["depth_cm"], side="right"))
            r["facies_code"] = fc[idx]

    return bd_records


def compute_params_from_files(cn_records, bd_records, detected_facies, code_map):
    """Compute mean %C and BD per facies from CN and BD file records.

    Args:
        cn_records: list of {facies_code, depth_cm, %C}
        bd_records: list of {depth_cm, bd, facies_code}
        detected_facies: list of internal facies names detected in the catena
        code_map: FILE_FACIES_CODE_MAP mapping file codes to internal names

    Returns:
        params dict {facies_name: {%C, bd}}, and list of facies needing manual entry
    """
    # Reverse map: internal name -> list of file codes
    name_to_codes = {}
    for code, name in code_map.items():
        name_to_codes.setdefault(name, []).append(code)

    # Aggregate %C per facies
    pctc_by_facies = {}
    for r in cn_records:
        fname = code_map.get(r["facies_code"])
        if fname:
            pctc_by_facies.setdefault(fname, []).append(r["%C"])

    # Aggregate BD per facies
    bd_by_facies = {}
    for r in bd_records:
        fcode = r.get("facies_code")
        if fcode:
            fname = code_map.get(fcode)
            if fname:
                bd_by_facies.setdefault(fname, []).append(r["bd"])

    params = {}
    missing = []

    for f in detected_facies:
        c_vals = pctc_by_facies.get(f, [])
        bd_vals = bd_by_facies.get(f, [])

        has_c = len(c_vals) > 0
        has_bd = len(bd_vals) > 0

        if has_c and has_bd:
            mean_c = float(np.mean(c_vals))
            mean_bd = float(np.mean(bd_vals))
            params[f] = {"%C": mean_c, "bd": mean_bd}
            print(f"    {f:18s}: %C = {mean_c:.2f} (n={len(c_vals)}), "
                  f"BD = {mean_bd:.3f} (n={len(bd_vals)})")
        elif has_c:
            mean_c = float(np.mean(c_vals))
            print(f"    {f:18s}: %C = {mean_c:.2f} (n={len(c_vals)}), BD = MISSING")
            missing.append((f, "bd", mean_c))
        elif has_bd:
            mean_bd = float(np.mean(bd_vals))
            print(f"    {f:18s}: %C = MISSING, BD = {mean_bd:.3f} (n={len(bd_vals)})")
            missing.append((f, "%C", mean_bd))
        else:
            print(f"    {f:18s}: NOT IN FILES")
            missing.append((f, "both", None))

    return params, missing


def prompt_missing_params(missing, existing_params):
    """Prompt user for missing facies parameters.

    Shows the default values for all uncovered facies and asks once whether
    to accept them all (Enter/Y) or enter values manually (N).

    Args:
        missing: list of (facies_name, what_is_missing, partial_value)
        existing_params: FACIES_PROPERTIES defaults to suggest

    Returns:
        dict of {facies_name: {"%C", "bd"}} for the missing facies
    """
    # Display all missing facies with their defaults
    print(f"\n  The following {len(missing)} facies are not fully covered by CN/BD files:")
    for f, what, partial in missing:
        defaults = existing_params.get(f, {"%C": 0.0, "bd": 1.0})
        if what == "both":
            print(f"    {f:18s}  ->  %C = {defaults['%C']},  BD = {defaults['bd']}  (both from defaults)")
        elif what == "bd":
            print(f"    {f:18s}  ->  %C = {partial:.2f} (file),  BD = {defaults['bd']} (default)")
        elif what == "%C":
            print(f"    {f:18s}  ->  %C = {defaults['%C']} (default),  BD = {partial:.3f} (file)")

    # Single prompt: accept all defaults or enter manually?
    try:
        choice = input("\n  Accept these default values? [Y]/N: ").strip().lower()
    except EOFError:
        choice = ""

    use_defaults = choice in ("", "y", "yes")

    filled = {}
    for f, what, partial in missing:
        defaults = existing_params.get(f, {"%C": 0.0, "bd": 1.0})

        if use_defaults:
            # Accept defaults without further prompts
            if what == "both":
                filled[f] = {"%C": defaults["%C"], "bd": defaults["bd"]}
            elif what == "bd":
                filled[f] = {"%C": partial, "bd": defaults["bd"]}
            elif what == "%C":
                filled[f] = {"%C": defaults["%C"], "bd": partial}
        else:
            # Manual entry per facies
            if what == "both":
                try:
                    c_in = input(f"    Enter %C for {f} [{defaults['%C']}]: ").strip()
                    pct_c = float(c_in) if c_in else defaults["%C"]
                except (ValueError, EOFError):
                    pct_c = defaults["%C"]
                try:
                    bd_in = input(f"    Enter BD for {f} [{defaults['bd']}]: ").strip()
                    bd = float(bd_in) if bd_in else defaults["bd"]
                except (ValueError, EOFError):
                    bd = defaults["bd"]
                filled[f] = {"%C": pct_c, "bd": bd}

            elif what == "bd":
                try:
                    bd_in = input(f"    Enter BD for {f} [{defaults['bd']}]: ").strip()
                    bd = float(bd_in) if bd_in else defaults["bd"]
                except (ValueError, EOFError):
                    bd = defaults["bd"]
                filled[f] = {"%C": partial, "bd": bd}

            elif what == "%C":
                try:
                    c_in = input(f"    Enter %C for {f} [{defaults['%C']}]: ").strip()
                    pct_c = float(c_in) if c_in else defaults["%C"]
                except (ValueError, EOFError):
                    pct_c = defaults["%C"]
                filled[f] = {"%C": pct_c, "bd": partial}

    if use_defaults:
        print("  Using default values for all uncovered facies.")

    return filled


# ════════════════════════════════════════════════════════════════════════
# IMAGE LOADING
# ════════════════════════════════════════════════════════════════════════
def load_image(path):
    """Load a catena image as a uint8 RGB array (H, W, 3).

    Transparent pixels are stored as black with zero alpha, and a plain
    convert("RGB") keeps the black. Transparent images are therefore
    flattened onto white first.
    """
    img = Image.open(path)
    if "A" in img.getbands() or "transparency" in img.info:
        img = img.convert("RGBA")
        white = Image.new("RGBA", img.size, (255, 255, 255, 255))
        img = Image.alpha_composite(white, img)
        print("  Transparent background flattened onto white.")
    return np.array(img.convert("RGB"), dtype=np.uint8)


# ════════════════════════════════════════════════════════════════════════
# RGB to CIELAB conversion (pure NumPy, no skimage dependency)
# ════════════════════════════════════════════════════════════════════════
def _srgb_to_linear(c):
    """Linearise sRGB channel (vectorised)."""
    out = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return out


def rgb_to_lab(rgb_uint8):
    """Convert uint8 RGB array (H, W, 3) to CIELAB float64 (H, W, 3).

    Uses D65 illuminant. Matches skimage.color.rgb2lab output to within
    ~0.01 LAB units.
    """
    rgb = rgb_uint8.astype(np.float64) / 255.0

    # sRGB -> linear RGB
    lin = _srgb_to_linear(rgb)

    # Linear RGB -> XYZ (D65)
    # Matrix from IEC 61966-2-1
    r, g, b = lin[:, :, 0], lin[:, :, 1], lin[:, :, 2]
    x = 0.4124564 * r + 0.3575761 * g + 0.1804375 * b
    y = 0.2126729 * r + 0.7151522 * g + 0.0721750 * b
    z = 0.0193339 * r + 0.1191920 * g + 0.9503041 * b

    # D65 reference white
    xn, yn, zn = 0.95047, 1.00000, 1.08883

    # XYZ -> LAB
    def f(t):
        delta = 6.0 / 29.0
        return np.where(t > delta ** 3, np.cbrt(t), t / (3 * delta ** 2) + 4.0 / 29.0)

    fx = f(x / xn)
    fy = f(y / yn)
    fz = f(z / zn)

    L = 116.0 * fy - 16.0
    a = 500.0 * (fx - fy)
    b_ch = 200.0 * (fy - fz)

    return np.stack([L, a, b_ch], axis=2)


# ════════════════════════════════════════════════════════════════════════
# AXIS DETECTION
# ════════════════════════════════════════════════════════════════════════
def detect_axes(arr, verbose=True, x_tick_spacing=None, y_tick_spacing=None):
    """Detect plot boundaries, tick marks, and calibrate axes.

    Returns a dict with calibration values.
    """
    H, W, _ = arr.shape

    # --- Find plot frame ---
    # Y-axis: find the leftmost continuous vertical black line (>50% dark in mid-height)
    yaxis_x = None
    for x in range(50, W // 3):
        col = arr[H // 4 : 3 * H // 4, x]
        dark = np.sum((col[:, 0] < 50) & (col[:, 1] < 50) & (col[:, 2] < 50))
        if dark > len(col) * 0.8:  # strong threshold: must be mostly dark
            yaxis_x = x
            break
    if yaxis_x is None:
        # Fallback: try lower threshold
        for x in range(50, W // 3):
            col = arr[H // 4 : 3 * H // 4, x]
            dark = np.sum((col[:, 0] < 50) & (col[:, 1] < 50) & (col[:, 2] < 50))
            if dark > len(col) * 0.3:
                yaxis_x = x
                break
    if yaxis_x is None:
        yaxis_x = W // 10
        if verbose:
            print(f"  [!] Could not detect y-axis, using fallback x={yaxis_x}")

    # X-axis: find the bottommost horizontal black line
    xaxis_y = None
    for y in range(H - 50, H // 2, -1):
        row = arr[y, yaxis_x:W - 50]
        dark = np.sum((row[:, 0] < 50) & (row[:, 1] < 50) & (row[:, 2] < 50))
        if dark > len(row) * 0.5:
            xaxis_y = y
            break
    if xaxis_y is None:
        xaxis_y = H - 400
        if verbose:
            print(f"  [!] Could not detect x-axis, using fallback y={xaxis_y}")

    # Right edge: scan from right for vertical dark line
    plot_right = None
    for x in range(W - 20, W // 2, -1):
        col = arr[max(200, xaxis_y - 500) : xaxis_y, x]
        dark = np.sum((col[:, 0] < 50) & (col[:, 1] < 50) & (col[:, 2] < 50))
        if dark > len(col) * 0.5:
            plot_right = x
            break
    if plot_right is None:
        plot_right = None  # will be set after x-tick detection

    # Top edge: scan from top for horizontal dark line
    plot_top = None
    scan_right = plot_right if plot_right else yaxis_x + 500
    for y in range(50, H // 2):
        row = arr[y, yaxis_x:min(scan_right, yaxis_x + 500)]
        dark = np.sum((row[:, 0] < 50) & (row[:, 1] < 50) & (row[:, 2] < 50))
        if dark > len(row) * 0.3:
            plot_top = y
            break
    if plot_top is None:
        plot_top = 200
        if verbose:
            print(f"  [!] No top frame line found, using y={plot_top}")

    # --- Detect x-axis tick marks (below the x-axis line) ---
    tick_scan_right = plot_right if plot_right else W - 50
    # Scan from just left of the y-axis, so a 0 m tick that sits on the
    # y-axis line (x-axis starting exactly at 0) is found too.
    tick_xs = []
    for x in range(max(0, yaxis_x - 5), min(W, tick_scan_right + 50)):
        col_below = arr[xaxis_y + 1 : xaxis_y + 20, x]
        dark = np.sum((col_below[:, 0] < 50) & (col_below[:, 1] < 50) & (col_below[:, 2] < 50))
        if dark > 5:
            tick_xs.append(x)

    tick_centers = []
    if tick_xs:
        cluster = [tick_xs[0]]
        for x in tick_xs[1:]:
            if x - cluster[-1] <= 5:
                cluster.append(x)
            else:
                tick_centers.append(int(np.mean(cluster)))
                cluster = [x]
        tick_centers.append(int(np.mean(cluster)))

    # End marks are kept only if spaced like the ticks between them. This
    # rejects the y-axis line running past the x-axis on the left, and a
    # frame, border or edit artefact on the right.
    if len(tick_centers) >= 3 and abs(tick_centers[0] - yaxis_x) <= 20:
        med_gap = float(np.median(np.diff(tick_centers[1:])))
        if abs((tick_centers[1] - tick_centers[0]) - med_gap) > 0.1 * med_gap:
            dropped = tick_centers.pop(0)
            if verbose:
                print(f"  Ignored mark at x={dropped}: y-axis line, not a tick")
    while len(tick_centers) >= 3:
        med_gap = float(np.median(np.diff(tick_centers[:-1])))
        if abs((tick_centers[-1] - tick_centers[-2]) - med_gap) <= 0.1 * med_gap:
            break
        dropped = tick_centers.pop()
        if verbose:
            print(f"  Ignored mark at x={dropped}: off the tick spacing, not a tick")

    if verbose:
        print(f"  Detected {len(tick_centers)} x-axis tick marks at x: {tick_centers}")

    # Set plot_right from x-axis ticks if frame line was not found
    if plot_right is None:
        if len(tick_centers) >= 2:
            tick_spacing_px = (tick_centers[-1] - tick_centers[0]) / (len(tick_centers) - 1)
            plot_right = int(tick_centers[-1] + tick_spacing_px * 0.6)
            if verbose:
                print(f"  Right edge inferred from x-ticks: x={plot_right}")
        else:
            plot_right = W - 200
            if verbose:
                print(f"  [!] No right frame line or ticks, using fallback x={plot_right}")

    if verbose:
        print(f"  Plot frame: left={yaxis_x}, right={plot_right}, top={plot_top}, bottom={xaxis_y}")
        print(f"  Plot size: {plot_right - yaxis_x} x {xaxis_y - plot_top} px")

    # --- Detect y-axis tick marks (to the left of the y-axis line) ---
    ytick_ys = []
    for y in range(plot_top - 10, xaxis_y + 10):
        strip = arr[y, max(0, yaxis_x - 25) : yaxis_x]
        dark = np.sum((strip[:, 0] < 80) & (strip[:, 1] < 80) & (strip[:, 2] < 80))
        if dark > 3:
            ytick_ys.append(y)

    ytick_centers = []
    if ytick_ys:
        cluster = [ytick_ys[0]]
        for y in ytick_ys[1:]:
            if y - cluster[-1] <= 5:
                cluster.append(y)
            else:
                ytick_centers.append((int(np.mean(cluster)), len(cluster)))
                cluster = [y]
        ytick_centers.append((int(np.mean(cluster)), len(cluster)))

    # Filter: remove the top frame line (typically much wider than real ticks)
    # and any cluster very close to the x-axis (bottom frame)
    if ytick_centers:
        median_width = np.median([w for _, w in ytick_centers])
        ytick_centers = [(y, w) for y, w in ytick_centers
                         if w < median_width * 5 and abs(y - xaxis_y) > 10]

    ytick_y_values = [y for y, _ in ytick_centers]

    if verbose:
        print(f"  Detected {len(ytick_y_values)} y-axis tick marks at y: {ytick_y_values}")

    # --- Calibrate ---
    cal = {
        "yaxis_x": yaxis_x,
        "xaxis_y": xaxis_y,
        "plot_right": plot_right,
        "plot_top": plot_top,
        "ytick_centers": ytick_y_values,
        "tick_centers": tick_centers,
    }

    # X-axis calibration
    if len(tick_centers) >= 2:
        n_ticks = len(tick_centers)

        # Determine tick spacing from user input or default
        if x_tick_spacing is not None and x_tick_spacing > 0:
            tick_spacing_m = float(x_tick_spacing)
        else:
            tick_spacing_m = 20.0
            if verbose:
                print("    WARNING: No x-tick spacing set, using default 20 m. "
                      "Set X_TICK in catena_carbon.py or use --x-tick.")

        x_values_m = [i * tick_spacing_m for i in range(n_ticks)]
        coeffs_x = np.polyfit(x_values_m, tick_centers, 1)
        px_per_m_x = coeffs_x[0]
        x_origin_px = tick_centers[0]
        x_max_m = x_values_m[-1]

        # Fit quality
        pred = np.polyval(coeffs_x, x_values_m)
        residuals = np.array(tick_centers) - pred
        ss_res = np.sum(residuals ** 2)
        ss_tot = np.sum((np.array(tick_centers) - np.mean(tick_centers)) ** 2)
        r_sq_x = 1 - ss_res / ss_tot if ss_tot > 0 else 1.0

        cal["px_per_m_x"] = float(px_per_m_x)
        cal["x_origin_px"] = int(x_origin_px)
        cal["x_max_m"] = float(x_max_m)
        cal["x_tick_spacing_m"] = float(tick_spacing_m)
        cal["r_sq_x"] = float(r_sq_x)
        cal["x_max_residual_px"] = float(np.max(np.abs(residuals)))

        if verbose:
            print(f"\n  X-axis calibration:")
            print(f"    {n_ticks} ticks, spacing = {tick_spacing_m} m")
            print(f"    px/m = {px_per_m_x:.2f}")
            print(f"    R² = {r_sq_x:.6f}, max residual = {np.max(np.abs(residuals)):.1f} px")
            print(f"    Distance range: 0 - {x_max_m:.0f} m")
    else:
        print("  [!] Not enough x-axis tick marks for calibration")
        cal["px_per_m_x"] = (plot_right - yaxis_x) / 100.0
        cal["x_origin_px"] = yaxis_x
        cal["x_max_m"] = 100.0
        cal["x_tick_spacing_m"] = 20.0
        cal["r_sq_x"] = 0.0

    # Y-axis calibration from y-axis tick marks
    if len(ytick_y_values) >= 2:
        n_yt = len(ytick_y_values)
        # Determine y-tick spacing: CLI override > default 0.5 m
        if y_tick_spacing is not None and y_tick_spacing > 0:
            yt_spacing_m = float(y_tick_spacing)
        else:
            yt_spacing_m = 0.5
        total_range_m = (n_yt - 1) * yt_spacing_m
        total_range_px = ytick_y_values[-1] - ytick_y_values[0]
        px_per_m_y = total_range_px / total_range_m

        # Fit quality
        elevs = [total_range_m - i * yt_spacing_m for i in range(n_yt)]
        coeffs_y = np.polyfit(elevs, ytick_y_values, 1)
        pred_y = np.polyval(coeffs_y, elevs)
        res_y = np.array(ytick_y_values) - pred_y
        ss_res_y = np.sum(res_y ** 2)
        ss_tot_y = np.sum((np.array(ytick_y_values) - np.mean(ytick_y_values)) ** 2)
        r_sq_y = 1 - ss_res_y / ss_tot_y if ss_tot_y > 0 else 1.0

        cal["px_per_m_y"] = float(px_per_m_y)
        cal["y_tick_spacing_m"] = float(yt_spacing_m)
        cal["r_sq_y"] = float(r_sq_y)
        cal["y_max_residual_px"] = float(np.max(np.abs(res_y)))
        cal["y_max_residual_m"] = float(np.max(np.abs(res_y)) / px_per_m_y)
        cal["y_range_m"] = float(total_range_m)
        cal["y_coeffs"] = coeffs_y.tolist()

        if verbose:
            print(f"\n  Y-axis calibration:")
            print(f"    {n_yt} tick marks, spacing = {yt_spacing_m} m")
            print(f"    px/m = {px_per_m_y:.1f}")
            print(f"    R² = {r_sq_y:.6f}, max residual = {np.max(np.abs(res_y)):.1f} px ({np.max(np.abs(res_y))/px_per_m_y:.4f} m)")
            print(f"    Elevation range: {total_range_m:.1f} m")
    else:
        print("  [!] Not enough y-axis tick marks for calibration")
        cal["px_per_m_y"] = (xaxis_y - plot_top) / 3.0
        cal["y_range_m"] = 3.0
        cal["r_sq_y"] = 0.0

    return cal


def confirm_calibration(cal):
    """Interactive prompt for axis calibration confirmation."""
    print("\n" + "=" * 50)
    print("AXIS CALIBRATION REVIEW")
    print("=" * 50)
    print(f"  X-axis: {cal.get('px_per_m_x', 0):.2f} px/m, range 0-{cal.get('x_max_m', 0):.0f} m "
          f"(R²={cal.get('r_sq_x', 0):.6f})")
    print(f"  Y-axis: {cal.get('px_per_m_y', 0):.1f} px/m, range {cal.get('y_range_m', 0):.1f} m "
          f"(R²={cal.get('r_sq_y', 0):.6f})")
    print()

    resp = input("Accept calibration? [Y/n] or enter x_max,y_spacing (e.g. 120,0.5): ").strip()
    if resp.lower() in ("", "y", "yes"):
        return cal

    if "," in resp:
        parts = resp.split(",")
        try:
            new_x_max = float(parts[0].strip())
            n_ticks = len(cal["tick_centers"])
            tick_spacing_m = new_x_max / (n_ticks - 1)
            x_values_m = [i * tick_spacing_m for i in range(n_ticks)]
            coeffs_x = np.polyfit(x_values_m, cal["tick_centers"], 1)
            cal["px_per_m_x"] = float(coeffs_x[0])
            cal["x_max_m"] = new_x_max
            cal["x_tick_spacing_m"] = tick_spacing_m
            print(f"  X-axis recalibrated: {cal['px_per_m_x']:.2f} px/m, range 0-{new_x_max:.0f} m")
        except ValueError:
            print("  Could not parse x_max, keeping original")

        if len(parts) > 1:
            try:
                new_y_spacing = float(parts[1].strip())
                n_yt = len(cal["ytick_centers"])
                total_range_m = (n_yt - 1) * new_y_spacing
                total_range_px = cal["ytick_centers"][-1] - cal["ytick_centers"][0]
                cal["px_per_m_y"] = total_range_px / total_range_m
                cal["y_tick_spacing_m"] = new_y_spacing
                cal["y_range_m"] = total_range_m
                print(f"  Y-axis recalibrated: {cal['px_per_m_y']:.1f} px/m, range {total_range_m:.1f} m")
            except ValueError:
                print("  Could not parse y_spacing, keeping original")

    return cal


# ════════════════════════════════════════════════════════════════════════
# CLASSIFICATION
# ════════════════════════════════════════════════════════════════════════
def classify_rgb_vectorised(arr, cal, detect_facies=None):
    """Classify plot-area pixels using RGB box thresholds. Vectorised.

    Parameters
    ----------
    detect_facies : list of str, optional
        Only look for these facies. If None, all known facies are tried.
    """
    plot_top = cal["plot_top"]
    xaxis_y = cal["xaxis_y"]
    yaxis_x = cal["yaxis_x"]
    plot_right = cal["plot_right"]

    # Start 2px inside the y-axis line to exclude the axis itself
    plot_left = yaxis_x + 2
    plot_area = arr[plot_top:xaxis_y, plot_left:plot_right].astype(np.int16)
    pa_h, pa_w, _ = plot_area.shape
    r, g, b = plot_area[:, :, 0], plot_area[:, :, 1], plot_area[:, :, 2]

    # Classification map: 0=background, 1=lines, 2+=facies, 99=unclassified
    classmap = np.full((pa_h, pa_w), 99, dtype=np.uint8)
    # Store the effective left edge so other functions can use it
    cal["plot_left"] = plot_left
    facies_detected = []

    # All facies if not specified
    if detect_facies is None:
        detect_facies = ["overbank", "channel_sed", "colluvial", "braided",
                         "organic_rich", "peat", "gyttja"]

    # Background (white)
    bg_mask = (r > 235) & (g > 235) & (b > 235)
    classmap[bg_mask] = 0

    # Lines (black)
    lines_mask = (r < 45) & (g < 45) & (b < 45)
    classmap[lines_mask] = 1

    # Facies -- only those in detect_facies
    code = 2
    facies_code_map = {}
    rg_diff = np.abs(r - g)
    gb_diff = np.abs(g - b)

    # Each rule is tried only if the facies is in detect_facies
    rgb_rules = [
        ("overbank",    lambda: (g > 100) & (r < 80) & (b < 100) & (g > r) & (g > b) & (classmap == 99)),
        ("channel_sed", lambda: (r > 180) & (g > 170) & (b < 120) & (r > b + 80) & (classmap == 99)),
        ("colluvial",   lambda: (r > 170) & (g < 120) & (b < 120) & (r > g + 50) & (r > b + 50) & (classmap == 99)),
        ("braided",     lambda: (
            ((r > 140) & (g > 140) & (b > 140) & (rg_diff < 30) & (gb_diff < 30)) |
            ((r > 80) & (r < 170) & (g > 80) & (g < 170) & (b > 80) & (b < 170) & (rg_diff < 25) & (gb_diff < 25))
        ) & (classmap == 99)),
        ("organic_rich", lambda: (r > 130) & (r < 200) & (g > 95) & (g < 145) & (b > 50) & (b < 95) & (r > g) & (g > b) & (classmap == 99)),
        ("peat",        lambda: (r >= 85) & (r < 135) & (g >= 55) & (g <= 110) & (b <= 75) & (r > g) & (r > b + 10) & (classmap == 99)),
        ("gyttja",      lambda: (b > 150) & (b > r + 50) & (b > g + 30) & (r < 130) & (classmap == 99)),
    ]

    for facies_name, rule_fn in rgb_rules:
        if facies_name not in detect_facies:
            continue
        m = rule_fn()
        if np.any(m):
            classmap[m] = code
            facies_code_map[code] = facies_name
            facies_detected.append(facies_name)
            code += 1

    return classmap, facies_code_map, facies_detected


def classify_lab_vectorised(arr, cal, detect_facies=None):
    """Classify plot-area pixels using CIELAB distance. Vectorised.

    Parameters
    ----------
    detect_facies : list of str, optional
        Only look for these facies. If None, all facies in LAB_REFS_DEFAULT.
    """
    plot_top = cal["plot_top"]
    xaxis_y = cal["xaxis_y"]
    yaxis_x = cal["yaxis_x"]
    plot_right = cal["plot_right"]

    print("  Converting to CIELAB colour space...")
    plot_left = yaxis_x + 2
    cal["plot_left"] = plot_left
    plot_area = arr[plot_top:xaxis_y, plot_left:plot_right]
    pa_h, pa_w, _ = plot_area.shape
    arr_lab = rgb_to_lab(plot_area)

    # Sample reference colours from the image itself
    print("  Sampling reference colours from image...")

    def sample_lab_patch(cy, cx, size=5):
        half = size // 2
        cy_local = cy - plot_top
        cx_local = cx - yaxis_x
        if cy_local < half or cy_local >= pa_h - half or cx_local < half or cx_local >= pa_w - half:
            return None
        patch = arr_lab[cy_local - half : cy_local + half + 1,
                        cx_local - half : cx_local + half + 1]
        return patch.mean(axis=(0, 1))

    # Background and lines references
    ref_bg = np.array([100.0, 0.0, 0.0])  # white in LAB
    bg_sample = sample_lab_patch(plot_top + 20, yaxis_x + (plot_right - yaxis_x) // 2)
    if bg_sample is not None and bg_sample[0] > 90:
        ref_bg = bg_sample

    ref_lines = np.array([0.0, 0.0, 0.0])  # black in LAB
    lines_sample = sample_lab_patch(xaxis_y, yaxis_x + (plot_right - yaxis_x) // 2)
    if lines_sample is not None and lines_sample[0] < 20:
        ref_lines = lines_sample

    # Auto-detect facies from the image by sampling at regular grid points
    # within the sediment area and clustering
    print("  Auto-detecting facies reference colours...")

    # Collect non-background, non-line pixel LAB values in a sparse grid
    step = 20  # sample every 20 px
    samples = []
    sample_coords = []
    for y in range(0, pa_h, step):
        for x in range(0, pa_w, step):
            lab = arr_lab[y, x]
            d_bg = np.sqrt(np.sum((lab - ref_bg) ** 2))
            d_lines = np.sqrt(np.sum((lab - ref_lines) ** 2))
            if d_bg > LAB_BG_DIST and d_lines > LAB_LINES_DIST:
                samples.append(lab)
                sample_coords.append((y + plot_top, x + yaxis_x))

    # Filter LAB references to only the facies we want to detect
    active_refs = {k: v for k, v in LAB_REFS_DEFAULT.items()
                   if detect_facies is None or k in detect_facies}

    if not samples:
        print("  [!] No sediment pixels found for LAB reference sampling, using defaults")
        lab_refs = {k: np.array(v) for k, v in active_refs.items()}
    else:
        samples = np.array(samples)
        # Simple k-means style clustering with the known facies as seeds
        # Use the defaults as initial centroids
        lab_refs = {}
        for name, default_lab in active_refs.items():
            lab_refs[name] = np.array(default_lab)

        # Refine: assign each sample to nearest centroid, recompute centroids
        for _iteration in range(5):
            assignments = {name: [] for name in lab_refs}
            for s in samples:
                best_name = None
                best_dist = LAB_MAX_DIST * 2
                for name, ref in lab_refs.items():
                    d = np.sqrt(np.sum((s - ref) ** 2))
                    if d < best_dist:
                        best_dist = d
                        best_name = name
                if best_name and best_dist < LAB_MAX_DIST * 1.5:
                    assignments[best_name].append(s)

            for name in list(lab_refs.keys()):
                if assignments[name]:
                    lab_refs[name] = np.mean(assignments[name], axis=0)

    # Report references
    for name, ref in lab_refs.items():
        print(f"    {name:15s}: L={ref[0]:.1f}  a={ref[1]:.1f}  b={ref[2]:.1f}")

    # Vectorised distance computation
    print("  Computing distances...")
    d_bg = np.sqrt(np.sum((arr_lab - ref_bg[np.newaxis, np.newaxis, :]) ** 2, axis=2))
    d_lines = np.sqrt(np.sum((arr_lab - ref_lines[np.newaxis, np.newaxis, :]) ** 2, axis=2))

    facies_names = list(lab_refs.keys())
    facies_dists = np.stack([
        np.sqrt(np.sum((arr_lab - lab_refs[f][np.newaxis, np.newaxis, :]) ** 2, axis=2))
        for f in facies_names
    ], axis=2)

    # Build classmap
    classmap = np.full((pa_h, pa_w), 99, dtype=np.uint8)

    # Background
    classmap[d_bg < LAB_BG_DIST] = 0

    # Lines
    mask_lines = (d_lines < LAB_LINES_DIST) & (classmap == 99)
    classmap[mask_lines] = 1

    # Facies
    remaining = classmap == 99
    nearest_idx = np.argmin(facies_dists, axis=2)
    nearest_dist = np.min(facies_dists, axis=2)

    facies_code_map = {}
    facies_detected = []
    for i, name in enumerate(facies_names):
        code = i + 2
        mask = remaining & (nearest_idx == i) & (nearest_dist < LAB_MAX_DIST)
        if np.any(mask):
            classmap[mask] = code
            facies_code_map[code] = name
            facies_detected.append(name)

    return classmap, facies_code_map, facies_detected


# ════════════════════════════════════════════════════════════════════════
# ANALYSIS
# ════════════════════════════════════════════════════════════════════════
def analyse_pixel_count(classmap, facies_code_map, cal, params):
    """Carbon stock from total pixel counts per facies."""
    px_per_m_x = cal["px_per_m_x"]
    px_per_m_y = cal["px_per_m_y"]

    # Count pixels per facies
    counts = {}
    for code, name in facies_code_map.items():
        counts[name] = int(np.sum(classmap == code))

    total_sed = sum(counts.values())
    unc = int(np.sum(classmap == 99))
    unc_pct = 100.0 * unc / (total_sed + unc) if (total_sed + unc) > 0 else 0

    # Compute floodplain bounds from sediment extent
    # Restrict to columns within the calibrated x-axis range [0, x_max]
    plot_left = cal.get("plot_left", cal["yaxis_x"] + 2)
    x_origin_px = cal.get("x_origin_px", plot_left)
    x_max_m = cal.get("x_max_m", 100)

    # Column index in classmap corresponding to 0 m and beyond x_max
    # Allow sediment up to 1 tick spacing beyond the last tick mark
    x_tick_spacing = cal.get("x_tick_spacing_m", 20.0)
    x_search_max = x_max_m + x_tick_spacing
    col_0m = max(0, int(x_origin_px - plot_left))
    col_max = min(classmap.shape[1] - 1, int(x_origin_px - plot_left + x_search_max * px_per_m_x))

    sed_mask = np.zeros(classmap.shape[1], dtype=bool)
    for code in facies_code_map:
        col_has = np.any(classmap == code, axis=0)
        sed_mask |= col_has

    # Restrict to calibrated range
    restricted_mask = np.zeros_like(sed_mask)
    restricted_mask[col_0m:col_max + 1] = sed_mask[col_0m:col_max + 1]

    cols_with_sed = np.where(restricted_mask)[0]
    if len(cols_with_sed) == 0:
        print("  [!] No sediment detected within calibrated range!")
        return None

    fp_left_px = cols_with_sed[0]
    fp_right_px = cols_with_sed[-1]
    fp_left_m = (fp_left_px + plot_left - x_origin_px) / px_per_m_x
    fp_right_m = (fp_right_px + plot_left - x_origin_px) / px_per_m_x
    fp_width_m = fp_right_m - fp_left_m

    # Restrict counts to the calibrated x-range
    classmap_restricted = classmap[:, col_0m:col_max + 1]
    counts = {}
    for code, name in facies_code_map.items():
        counts[name] = int(np.sum(classmap_restricted == code))

    total_sed = sum(counts.values())
    unc = int(np.sum(classmap_restricted == 99))
    unc_pct = 100.0 * unc / (total_sed + unc) if (total_sed + unc) > 0 else 0

    results = {"facies": {}, "fp_width_m": fp_width_m, "unclassified_pct": unc_pct, "method": "pixel",
               "fp_left_m": fp_left_m, "fp_right_m": fp_right_m}

    total_c = 0
    for name in sorted(counts.keys()):
        px = counts[name]
        cover = 100.0 * px / total_sed if total_sed > 0 else 0
        area_m2 = px / (px_per_m_x * px_per_m_y)
        mean_depth = area_m2 / fp_width_m if fp_width_m > 0 else 0
        p = params.get(name, {"%C": 0, "bd": 1.0})
        c_stock = (p["%C"] / 100) * p["bd"] * mean_depth * 1000
        # c_stock already uses mean_depth = area/fp_width, which accounts
        # for spatial extent; no further weighting by cover needed.
        total_c += c_stock

        results["facies"][name] = {
            "pixels": px, "cover_pct": cover, "total_area_m2": area_m2,
            "mean_depth_m": mean_depth, "%C": p["%C"], "bd": p["bd"],
            "c_stock": c_stock,
        }

    results["total_c"] = total_c
    return results


def analyse_thickness(classmap, facies_code_map, cal, params):
    """Carbon stock from mean thickness (trapezoidal integration)."""
    px_per_m_x = cal["px_per_m_x"]
    px_per_m_y = cal["px_per_m_y"]
    plot_left = cal.get("plot_left", cal["yaxis_x"] + 2)
    x_origin_px = cal.get("x_origin_px", plot_left)
    x_max_m = cal.get("x_max_m", 100)
    x_tick_spacing = cal.get("x_tick_spacing_m", 20.0)
    x_search_max = x_max_m + x_tick_spacing

    pa_h, pa_w = classmap.shape
    facies_names = list(facies_code_map.values())

    # Scan at 1 m intervals, extending 1 tick spacing beyond last tick
    distances = []
    thickness = {f: [] for f in facies_names}

    for d_m in np.arange(0, x_search_max + 1.5, 1.0):
        x_px = int(x_origin_px - plot_left + d_m * px_per_m_x)
        if x_px < 0 or x_px >= pa_w:
            continue
        col = classmap[:, x_px]
        distances.append(d_m)
        for f in facies_names:
            code = [c for c, n in facies_code_map.items() if n == f][0]
            thickness[f].append(np.sum(col == code) / px_per_m_y)

    distances = np.array(distances)
    for f in facies_names:
        thickness[f] = np.array(thickness[f])

    # Median-filter each profile (window=5 → removes spikes ≤2 m wide,
    # e.g. core-marker lines misclassified as facies)
    for f in facies_names:
        if len(thickness[f]) >= 5:
            thickness[f] = median_filter(thickness[f], size=5)

    # Floodplain bounds
    total_thick = sum(thickness[f] for f in facies_names)
    sed_mask = total_thick > 0.01
    if not np.any(sed_mask):
        print("  [!] No sediment detected in thickness scan!")
        return None

    fp_left = distances[sed_mask][0]
    fp_right = distances[sed_mask][-1]
    fp_width_m = fp_right - fp_left

    # Mean depths by trapezoidal integration
    fp_mask = (distances >= fp_left) & (distances <= fp_right)
    fp_distances = distances[fp_mask]

    total_sed_px = sum(int(np.sum(classmap == code)) for code in facies_code_map)
    unc = int(np.sum(classmap == 99))
    unc_pct = 100.0 * unc / (total_sed_px + unc) if (total_sed_px + unc) > 0 else 0

    results = {"facies": {}, "fp_width_m": fp_width_m, "unclassified_pct": unc_pct,
               "method": "thickness", "thickness_profiles": {}, "distances": distances.tolist()}

    total_c = 0
    for f in facies_names:
        fp_thick = thickness[f][fp_mask]
        integral = np.trapezoid(fp_thick, fp_distances) if len(fp_distances) > 1 else 0
        mean_depth = integral / fp_width_m if fp_width_m > 0 else 0

        px = int(np.sum(classmap == [c for c, n in facies_code_map.items() if n == f][0]))
        cover = 100.0 * px / total_sed_px if total_sed_px > 0 else 0

        p = params.get(f, {"%C": 0, "bd": 1.0})
        c_stock = (p["%C"] / 100) * p["bd"] * mean_depth * 1000
        total_c += c_stock

        results["facies"][f] = {
            "pixels": px, "cover_pct": cover, "integral": float(integral),
            "mean_depth_m": mean_depth, "%C": p["%C"], "bd": p["bd"],
            "c_stock": c_stock,
        }
        results["thickness_profiles"][f] = thickness[f].tolist()

    results["total_c"] = total_c
    return results


# ════════════════════════════════════════════════════════════════════════
# OUTPUTS
# ════════════════════════════════════════════════════════════════════════
def print_results(results, name, cal=None, run_info=None):
    """Print detailed summary to terminal.

    Parameters
    ----------
    results : dict
        Analysis results from analyse_pixel_count or analyse_thickness.
    name : str
        Site name.
    cal : dict, optional
        Calibration dict from detect_axes (adds calibration details).
    run_info : dict, optional
        Run options dict with keys like 'classifier', 'pixel', 'include_brd',
        'fp_width_override', 'x_tick', 'y_tick', 'cn_file', 'bd_file',
        'image' (adds run configuration details).
    """
    print()
    print("=" * 75)
    print(f"{name.upper()} CATENA -- CARBON STOCK SUMMARY")
    print("=" * 75)

    # Run configuration
    if run_info:
        print("\nRun configuration:")
        print(f"  Image:       {run_info.get('image', '?')}")
        print(f"  Classifier:  {run_info.get('classifier', '?')}")
        print(f"  Method:      {run_info.get('method', results.get('method', '?'))}")
        print(f"  Include BRD: {'Yes' if run_info.get('include_brd', False) else 'No'}")
        detect_f = run_info.get('detect_facies', [])
        if detect_f:
            print(f"  Detect:      {', '.join(detect_f)}")
        if run_info.get('cn_file'):
            print(f"  CN file:     {run_info['cn_file']}")
            print(f"  BD file:     {run_info.get('bd_file') or 'not supplied (BD from defaults)'}")
        else:
            print(f"  CN/BD files: Not supplied (using defaults)")
        if run_info.get('fp_width_override') is not None:
            src = {"xlsx": "from stream power workbook", "manual": "manual"}.get(
                run_info.get('fp_width_source'), "override")
            print(f"  FP width:    {run_info['fp_width_override']} m ({src})")
        print(f"  X tick:      {run_info.get('x_tick', '?')} m")
        print(f"  Y tick:      {run_info.get('y_tick', 0.5)} m")

    # Calibration
    if cal:
        print(f"\nCalibration:")
        print(f"  X: {cal.get('px_per_m_x', 0):.2f} px/m, "
              f"range 0-{cal.get('x_max_m', 0):.0f} m, "
              f"R2={cal.get('r_sq_x', 0):.6f}")
        print(f"  Y: {cal.get('px_per_m_y', 0):.1f} px/m, "
              f"range {cal.get('y_range_m', 0):.1f} m, "
              f"R2={cal.get('r_sq_y', 0):.6f}")

    print(f"\nFloodplain width: ~{results['fp_width_m']:.0f} m")
    print(f"Unclassified: {results['unclassified_pct']:.1f}%")
    print(f"Formula: C_stock = (%C / 100) x BD (g/cm3) x mean_depth (m) x 1000")
    print()
    psrc = results.get("param_sources", {})
    has_file_vals = any(
        s.get("pctC") == "file" or s.get("bd") == "file"
        for s in psrc.values()
    )
    # Column widths (characters) for centre-aligned table
    W_FAC, W_COV, W_DEP, W_PC, W_BD, W_CS = 20, 12, 12, 12, 12, 14
    cols = [W_FAC, W_COV, W_DEP, W_PC, W_BD, W_CS]
    total_w = sum(cols)

    hdr_labels = ["Facies", "Cover", "Depth", "%C", "BD", "C stock"]
    hdr = "".join(lbl.center(w) for lbl, w in zip(hdr_labels, cols))
    print(hdr)
    print("-" * total_w)

    for f in sorted(results["facies"].keys()):
        d = results["facies"][f]
        excl = " *" if (f == "braided" and not results.get("include_brd", False)) else ""
        src = psrc.get(f, {})
        c_mark = "+" if src.get("pctC") == "file" else ""
        b_mark = "+" if src.get("bd") == "file" else ""
        row = (
            f"{f}{excl}".ljust(W_FAC)
            + f"{d['cover_pct']:.1f} %".center(W_COV)
            + f"{d['mean_depth_m']:.3f}".center(W_DEP)
            + f"{d['%C']:.1f}{c_mark}".center(W_PC)
            + f"{d['bd']:.2f}{b_mark}".center(W_BD)
            + f"{d['c_stock']:.2f}".center(W_CS)
        )
        print(row)

    print("-" * total_w)
    total_row = (
        "TOTAL".ljust(W_FAC)
        + "".center(W_COV)
        + "".center(W_DEP)
        + "".center(W_PC)
        + "".center(W_BD)
        + f"{results['total_c']:.2f}".center(W_CS)
    )
    print(total_row)
    print()
    if has_file_vals:
        print("+ value from CN/BD file")
    if results.get("include_brd", False):
        print("Braided river deposits INCLUDED in C total")
    else:
        print("* Braided river deposits excluded from C total")
    print(f"Equivalent: {results['total_c'] * 10:.1f} t C/ha")
    print()


def save_summary_txt(results, name, cal, outdir):
    """Save summary to text file."""
    path = os.path.join(outdir, f"{name}_summary.txt")
    import io
    buf = io.StringIO()
    old_stdout = sys.stdout
    sys.stdout = buf
    print_results(results, name)
    print(f"Calibration: px/m_x={cal.get('px_per_m_x', 0):.2f}, px/m_y={cal.get('px_per_m_y', 0):.1f}")
    print(f"X-axis R²={cal.get('r_sq_x', 0):.6f}, Y-axis R²={cal.get('r_sq_y', 0):.6f}")
    sys.stdout = old_stdout
    text = buf.getvalue()
    with open(path, "w") as f:
        f.write(text)
    print(f"  Saved: {path}")
    return path


def generate_overlay(arr, classmap, cal, facies_code_map, outdir, name):
    """Generate classification overlay image at native resolution."""
    H, W, _ = arr.shape
    plot_top = cal["plot_top"]
    xaxis_y = cal["xaxis_y"]
    yaxis_x = cal["yaxis_x"]
    plot_right = cal["plot_right"]

    # Build tint layer
    overlay_rgba = np.zeros((H, W, 4), dtype=np.uint8)
    pa_h, pa_w = classmap.shape
    plot_left = cal.get("plot_left", yaxis_x + 2)

    for code, facies_name in facies_code_map.items():
        tint = OVERLAY_TINTS.get(facies_name, (255, 0, 0, 180))
        mask_full = np.zeros((H, W), dtype=bool)
        mask_full[plot_top:plot_top + pa_h, plot_left:plot_left + pa_w] = (classmap == code)
        overlay_rgba[mask_full] = tint

    # Unclassified
    unc_tint = OVERLAY_TINTS["unclassified"]
    mask_unc = np.zeros((H, W), dtype=bool)
    mask_unc[plot_top:plot_top + pa_h, plot_left:plot_left + pa_w] = (classmap == 99)
    overlay_rgba[mask_unc] = unc_tint

    # Alpha blend
    alpha = overlay_rgba[:, :, 3:4].astype(np.float32) / 255.0
    blended = (overlay_rgba[:, :, :3].astype(np.float32) * alpha +
               arr.astype(np.float32) * (1.0 - alpha))
    result = blended.clip(0, 255).astype(np.uint8)

    path = os.path.join(outdir, f"{name}_overlay.png")
    Image.fromarray(result).save(path, optimize=True)
    print(f"  Saved: {path}")
    return path


def generate_reconstruction(classmap, facies_code_map, cal, outdir, name):
    """Generate cross-section reconstruction at native resolution."""
    pa_h, pa_w = classmap.shape
    recon = np.full((pa_h, pa_w, 3), 255, dtype=np.uint8)

    # Map each facies to its chart colour
    for code, facies_name in facies_code_map.items():
        hex_col = CHART_COLORS.get(facies_name, "#FF0000")
        r = int(hex_col[1:3], 16)
        g = int(hex_col[3:5], 16)
        b = int(hex_col[5:7], 16)
        mask = classmap == code
        recon[mask] = [r, g, b]

    # Lines stay black
    recon[classmap == 1] = [0, 0, 0]

    # Unclassified in red (same as overlay)
    recon[classmap == 99] = [255, 0, 0]

    path = os.path.join(outdir, f"{name}_reconstruction.png")
    Image.fromarray(recon).save(path, optimize=True)
    print(f"  Saved: {path}")
    return path


def show_input_image(arr, name):
    """Display the input catena image in the plots pane."""
    import warnings
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(14, 5))
    ax.imshow(arr)
    ax.set_title(f"{name} -- Input catena image", fontsize=12)
    ax.axis("off")
    fig.tight_layout()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        plt.show()
    plt.close(fig)


def generate_charts(results, cal, classmap, facies_code_map, outdir, name, dpi,
                     run_info=None, input_image=None):
    """Generate composite chart with optional input transect, thickness profile,
    two pie charts, and run-stats panel.

    When *input_image* (numpy array, H x W x 3) is provided the original
    catena cross-section is shown above the thickness plot.  Exports only
    the composite PNG.  The pie charts respect the include_brd toggle.
    """
    import warnings
    import matplotlib.pyplot as plt

    include_brd = results.get("include_brd", False)

    facies_names = list(results["facies"].keys())

    # For pie charts, optionally exclude braided
    pie_facies = [f for f in facies_names
                  if not (f == "braided" and not include_brd)]
    pie_colours = [CHART_COLORS.get(f, "#999999") for f in pie_facies]
    pie_labels = [FACIES_LABELS.get(f, f) for f in pie_facies]

    covers = [results["facies"][f]["cover_pct"] for f in pie_facies]
    c_stocks_pie = [results["facies"][f]["c_stock"] for f in pie_facies]

    # All facies for thickness profile (braided included in stratigraphy)
    all_colours = [CHART_COLORS.get(f, "#999999") for f in facies_names]

    # --- Compute per-column thickness data ---
    px_per_m_x = cal["px_per_m_x"]
    px_per_m_y = cal["px_per_m_y"]
    plot_left = cal.get("plot_left", cal["yaxis_x"] + 2)
    x_origin = cal.get("x_origin_px", plot_left) - plot_left
    pa_h, pa_w = classmap.shape

    step_px = max(1, int(px_per_m_x))  # ~1 m steps
    x_positions_px = range(0, pa_w, step_px)
    x_positions_m = [(xp - x_origin) / px_per_m_x for xp in x_positions_px]

    thick_data = {f: [] for f in facies_names}
    for xp in x_positions_px:
        col = classmap[:, min(xp, pa_w - 1)]
        for f in facies_names:
            code = [c for c, n in facies_code_map.items() if n == f]
            if code:
                thick_data[f].append(np.sum(col == code[0]) / px_per_m_y)
            else:
                thick_data[f].append(0)

    # --- Composite figure ---
    # Use a clean serif font throughout
    import matplotlib
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Georgia", "DejaVu Serif", "Times New Roman"],
        "font.size": 10,
    })

    has_input = input_image is not None

    # Layout constants (figure-fraction coordinates)
    left_margin   = 0.06
    plot_width    = 0.90          # shared by input image and thickness plot
    gap           = 0.02         # gap between rows

    if has_input:
        img_h_px, img_w_px = input_image.shape[:2]

        # The visible x range of the input image will be cropped to match
        # the thickness plot (min/max of x_positions_m).  That corresponds
        # to approximately the classmap width in pixels.
        plot_left_cal  = cal.get("plot_left", cal["yaxis_x"] + 2)
        plot_right_cal = cal["plot_right"]
        x_origin_px    = cal.get("x_origin_px", plot_left_cal)
        visible_w_px   = plot_right_cal - plot_left_cal   # plot-area width

        # Aspect ratio of the visible portion (full height, cropped width)
        vis_aspect = img_h_px / visible_w_px

        # Physical sizes (inches).  The three content rows have fixed
        # physical heights; gaps and margins are specified as fractions of
        # the content height so the figure scales correctly.
        phys_w       = 16.0 * plot_width              # axes width = 14.4 in
        input_phys_h = phys_w * vis_aspect             # undistorted height
        thick_phys   = 4.0
        pie_phys     = 4.0
        content_h    = input_phys_h + thick_phys + pie_phys

        # Gaps / margins as a fraction of CONTENT height
        top_frac  = 0.03   # margin above input image
        gap_top   = 0.01   # transect -> thickness
        gap_bot   = 0.05   # thickness -> pies
        bot_frac  = 0.02   # margin below pies
        total_gap_frac = top_frac + gap_top + gap_bot + bot_frac

        # Total figure height = content / (1 - total_gap_frac)
        fig_h = content_h / (1.0 - total_gap_frac)

        # Convert to figure fractions
        input_h_frac = input_phys_h / fig_h
        thick_h_frac = thick_phys   / fig_h
        pie_h_frac   = pie_phys     / fig_h

        # Stack from top
        input_bot = 1.0 - input_h_frac - top_frac
        thick_bot = input_bot - thick_h_frac - gap_top
        pie_bot   = thick_bot - pie_h_frac - gap_bot

        fig = plt.figure(figsize=(16, fig_h))

        # Map input image x-coordinates to metres so the plot area lines
        # up with the thickness plot below.
        # Full-image pixel x -> m: (x - x_origin_px) / px_per_m_x
        img_left_m  = -x_origin_px / px_per_m_x
        img_right_m = (img_w_px - x_origin_px) / px_per_m_x
        extent = [img_left_m, img_right_m, img_h_px, 0]

        # Widen the input image axes to include the original y-axis labels
        # from the baked image.  The y-axis text sits to the left of the
        # plot area.  In metre coordinates that region is at negative x.
        # Extend xlim leftward so those labels are visible; adjust the axes
        # box to be wider on the left so the plot-data region still aligns
        # with the thickness plot beneath.
        yaxis_x_px   = cal["yaxis_x"]
        label_pad_px = yaxis_x_px          # pixels to the left of plot area
        label_pad_m  = label_pad_px / px_per_m_x
        input_xlim_left = min(x_positions_m) - label_pad_m

        # Figure-fraction width the label strip occupies
        data_range_m  = max(x_positions_m) - min(x_positions_m)
        total_range_m = max(x_positions_m) - input_xlim_left
        extra_frac    = plot_width * (label_pad_m / data_range_m)
        input_left    = left_margin - extra_frac
        input_width   = plot_width + extra_frac

        ax_input = fig.add_axes([max(0.0, input_left), input_bot,
                                  input_width, input_h_frac])
        ax_input.imshow(input_image, aspect="auto", extent=extent)
        ax_input.set_xlim(input_xlim_left, max(x_positions_m))
        ax_input.set_title(f"{name}: input cross-section", fontsize=13,
                           y=1.0, pad=-70)
        ax_input.axis("off")

        ax_thick = fig.add_axes([left_margin, thick_bot, plot_width, thick_h_frac])
    else:
        fig_h = 10
        pie_h_frac = 0.42
        pie_bot    = 0.02
        fig = plt.figure(figsize=(16, fig_h))
        ax_thick = fig.add_axes([left_margin, 0.52, plot_width, 0.42])

    # Bottom row: two pies (shrunk) + run stats panel on the right
    ax_pie1 = fig.add_axes([0.02, pie_bot, 0.30, pie_h_frac])
    ax_pie2 = fig.add_axes([0.34, pie_bot, 0.30, pie_h_frac])
    # Run stats panel occupies the right third of the bottom row
    ax_info = fig.add_axes([0.66, pie_bot, 0.32, pie_h_frac])
    ax_info.axis("off")

    # Thickness profile -- solid colours, no edge shading
    bottom = np.zeros(len(x_positions_m))
    for f in facies_names:
        vals = np.array(thick_data[f])
        ax_thick.fill_between(x_positions_m, bottom, bottom + vals,
                              facecolor=CHART_COLORS.get(f, "#999"),
                              edgecolor=CHART_COLORS.get(f, "#999"),
                              linewidth=0,
                              label=FACIES_LABELS.get(f, f))
        bottom += vals
    ax_thick.set_xlabel("Distance (m)")
    ax_thick.set_ylabel("Thickness (m)")
    ax_thick.set_title(f"{name}: sediment thickness along transect", fontsize=13)
    ax_thick.legend(loc="upper right", fontsize=8, framealpha=0.9)
    ax_thick.grid(axis="y", alpha=0.3)
    ax_thick.set_xlim(min(x_positions_m), max(x_positions_m))

    # --- Helper: nudge labels for small pie segments ---
    def _nudge_small_labels(ax, wedges, texts, autotexts,
                            threshold_pct=8, dy_pt=14):
        """Offset labels for slices below threshold_pct so they don't overlap.

        Small slices get alternating -/+ vertical offsets that grow with
        each consecutive small slice, preventing stacking."""
        small_idx = 0
        for i, w in enumerate(wedges):
            pct = (w.theta2 - w.theta1) / 360.0 * 100.0
            if pct >= threshold_pct:
                continue
            direction = -1 if (small_idx % 2 == 0) else 1
            magnitude = (small_idx // 2 + 1) * dy_pt
            offset_y = direction * magnitude
            for txt in (texts[i], autotexts[i]):
                x, y = txt.get_position()
                disp = ax.transData.transform((x, y))
                disp[1] += offset_y
                nx, ny = ax.transData.inverted().transform(disp)
                txt.set_position((nx, ny))
            small_idx += 1

    # Cover pie (excluding braided if toggled off)
    w1, t1, at1 = ax_pie1.pie(
        covers, labels=pie_labels, colors=pie_colours, autopct="%1.1f%%",
        startangle=90, pctdistance=0.75, textprops={"fontsize": 8})
    ax_pie1.set_title("Facies cover proportions", fontsize=10, pad=8)
    _nudge_small_labels(ax_pie1, w1, t1, at1)

    # C stock contribution pie (exclude zero and braided if toggled off)
    c_vals = [v for f, v in zip(pie_facies, c_stocks_pie) if v > 0.001]
    c_names = [FACIES_LABELS.get(f, f) for f, v in zip(pie_facies, c_stocks_pie) if v > 0.001]
    c_cols = [CHART_COLORS.get(f, "#999") for f, v in zip(pie_facies, c_stocks_pie) if v > 0.001]
    if c_vals:
        w2, t2, at2 = ax_pie2.pie(
            c_vals, labels=c_names, colors=c_cols, autopct="%1.1f%%",
            startangle=90, pctdistance=0.75, textprops={"fontsize": 8})
        ax_pie2.set_title("Carbon stock contribution", fontsize=10, pad=8)
        _nudge_small_labels(ax_pie2, w2, t2, at2)
    else:
        ax_pie2.text(0.5, 0.5, "No C stock", ha="center", va="center",
                     transform=ax_pie2.transAxes)

    # Run stats panel (right side of bottom row)
    # All console info except file paths
    info_lines = []
    info_lines.append("Run Configuration")
    info_lines.append("")

    if run_info:
        info_lines.append(f"Classifier:     {run_info.get('classifier', '?')}")
        info_lines.append(f"Method:         {run_info.get('method', results.get('method', '?'))}")
        info_lines.append(f"Include BRD:    {'Yes' if run_info.get('include_brd', False) else 'No'}")
        detect_f = run_info.get('detect_facies', [])
        if detect_f:
            info_lines.append(f"Detect facies:  {', '.join(detect_f)}")
        if run_info.get('fp_width_override') is not None:
            src = {"xlsx": "workbook", "manual": "manual"}.get(
                run_info.get('fp_width_source'), "override")
            info_lines.append(f"FP width:       {run_info['fp_width_override']:g} m ({src})")
        else:
            info_lines.append(f"FP width:       {results['fp_width_m']:.0f} m (detected)")
        info_lines.append(f"X tick:         {run_info.get('x_tick', '?')} m")
        info_lines.append(f"Y tick:         {run_info.get('y_tick', 0.5)} m")
        cn = run_info.get('cn_file')
        if cn and run_info.get('bd_file'):
            info_lines.append(f"CN/BD files:    supplied")
        elif cn:
            info_lines.append(f"CN/BD files:    CN only")
        else:
            info_lines.append(f"CN/BD files:    defaults")

    if cal:
        info_lines.append("")
        info_lines.append("Calibration:")
        info_lines.append(f"  X: {cal.get('px_per_m_x', 0):.2f} px/m, "
                          f"range 0–{cal.get('x_max_m', 0):.0f} m, "
                          f"R²={cal.get('r_sq_x', 0):.4f}")
        info_lines.append(f"  Y: {cal.get('px_per_m_y', 0):.1f} px/m, "
                          f"range {cal.get('y_range_m', 0):.1f} m, "
                          f"R²={cal.get('r_sq_y', 0):.4f}")

    info_lines.append("")
    info_lines.append(f"Unclassified:   {results['unclassified_pct']:.1f}%")
    info_lines.append("")

    # Per-facies table  (wide columns for legibility)
    # Mark file-sourced %C and BD with +
    psrc = results.get("param_sources", {})
    has_file_vals = any(
        s.get("pctC") == "file" or s.get("bd") == "file"
        for s in psrc.values()
    )

    # Fixed-width columns using str formatting only (no special characters)
    W = {"f": 16, "c": 10, "d": 10, "pc": 10, "bd": 10, "cs": 12}
    hdr = (f"{'Facies':<{W['f']}s}"
           f"{'Cover':>{W['c']}s}"
           f"{'Depth':>{W['d']}s}"
           f"{'%C':>{W['pc']}s}"
           f"{'BD':>{W['bd']}s}"
           f"{'C stock':>{W['cs']}s}")
    rule = "-" * len(hdr)
    info_lines.append(hdr)
    info_lines.append(rule)
    for f in sorted(results["facies"].keys()):
        d = results["facies"][f]
        excl = " *" if (f == "braided" and not include_brd) else ""
        src = psrc.get(f, {})
        c_mark = "+" if src.get("pctC") == "file" else " "
        b_mark = "+" if src.get("bd") == "file" else " "
        # Build each cell as a fixed-width string, right-aligned
        col_f = f"{f}{excl}".ljust(W["f"])
        col_c = f"{d['cover_pct']:.1f} %".rjust(W["c"])
        col_d = f"{d['mean_depth_m']:.3f}".rjust(W["d"])
        col_pc = f"{d['%C']:.1f}{c_mark}".rjust(W["pc"])
        col_bd = f"{d['bd']:.2f}{b_mark}".rjust(W["bd"])
        col_cs = f"{d['c_stock']:.2f}".rjust(W["cs"])
        info_lines.append(f"{col_f}{col_c}{col_d}{col_pc}{col_bd}{col_cs}")
    info_lines.append(rule)
    info_lines.append(f"{'TOTAL':<{W['f']}s}"
                      f"{'':>{W['c']}s}"
                      f"{'':>{W['d']}s}"
                      f"{'':>{W['pc']}s}"
                      f"{'':>{W['bd']}s}"
                      f"{results['total_c']:.2f}".rjust(W["cs"]))
    if not include_brd:
        info_lines.append("  * BRD excluded from total")
    if has_file_vals:
        info_lines.append("  + value from CN/BD file")
    info_lines.append(f"\nEquivalent: {results['total_c'] * 10:.1f} t C/ha")

    info_text = "\n".join(info_lines)
    ax_info.text(0.02, 0.97, info_text, transform=ax_info.transAxes,
                 fontsize=8.5, fontfamily="monospace", va="top", ha="left",
                 linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.4", facecolor="#f8f8f8",
                           edgecolor="#bbbbbb", alpha=0.95))

    path_comp = os.path.join(outdir, f"{name}_composite.png")
    fig.savefig(path_comp, dpi=dpi, bbox_inches="tight")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        plt.show()
    plt.close(fig)
    print(f"  Saved: {path_comp}")


SITE_ORDER = [
    "Emmels", "Montenau", "Ondenval", "Ligneuville",
    "Sclage", "Doode Bemde", "Zeverenbeek",
    "Kerkhoven", "Winkelom", "Meldert", "Koersel",
]


def _reorder_sheets(wb):
    """Sort workbook sheets into the fixed SITE_ORDER sequence.

    Sheets whose names appear in SITE_ORDER are placed first, in that
    order; any other sheets are appended after them in their current
    order.
    """
    order_map = {n: i for i, n in enumerate(SITE_ORDER)}
    names = list(wb.sheetnames)
    ordered = sorted(
        [n for n in names if n in order_map],
        key=lambda n: order_map[n],
    )
    rest = [n for n in names if n not in order_map]
    desired = ordered + rest
    for target_idx, sheet_name in enumerate(desired):
        current_idx = wb.sheetnames.index(sheet_name)
        if current_idx != target_idx:
            wb.move_sheet(sheet_name, offset=target_idx - current_idx)


def save_to_xlsx(results, name, cal, xlsx_path):
    """Save results as a new sheet in an xlsx workbook.

    If the file exists, adds/overwrites a sheet named after the site.
    If not, creates the workbook. Requires openpyxl.
    """
    try:
        from openpyxl import Workbook, load_workbook
        from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
    except ImportError:
        print("  [!] openpyxl not installed, skipping xlsx export. "
              "Install with: pip install openpyxl")
        return None

    # Load existing or create new
    if os.path.exists(xlsx_path) and os.path.getsize(xlsx_path) > 0:
        try:
            wb = load_workbook(xlsx_path)
        except Exception as exc:
            print(f"  [!] Could not read existing {xlsx_path}: {exc}")
            print(f"      Creating a fresh workbook instead.")
            wb = Workbook()
            if "Sheet" in wb.sheetnames:
                del wb["Sheet"]
        else:
            if name in wb.sheetnames:
                del wb[name]
    else:
        wb = Workbook()
        # Remove default empty sheet
        if "Sheet" in wb.sheetnames:
            del wb["Sheet"]

    ws = wb.create_sheet(title=name)

    # Styles
    header_font = Font(name="Arial", bold=True, size=11)
    header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    bold_font = Font(name="Arial", bold=True, size=11)
    normal_font = Font(name="Arial", size=11)
    thin_border = Border(
        bottom=Side(style="thin"),
        top=Side(style="thin"),
        left=Side(style="thin"),
        right=Side(style="thin"),
    )
    num_1dp = "0.0"
    num_2dp = "0.00"
    num_3dp = "0.000"
    pct_fmt = "0.0%"

    include_brd = results.get("include_brd", False)

    # Title row
    ws.merge_cells("A1:G1")
    ws["A1"] = f"{name} - Carbon Stock Summary"
    ws["A1"].font = Font(name="Arial", bold=True, size=14)

    # Metadata
    meta = [
        ("Method:", results["method"]),
        ("Floodplain width (m):", results["fp_width_m"]),
        ("Unclassified (%):", results["unclassified_pct"]),
        ("BRD in total:", "Yes" if include_brd else "No"),
        ("X calibration (px/m):", round(cal.get("px_per_m_x", 0), 2)),
        ("Y calibration (px/m):", round(cal.get("px_per_m_y", 0), 1)),
        ("X-axis R²:", round(cal.get("r_sq_x", 0), 6)),
        ("Y-axis R²:", round(cal.get("r_sq_y", 0), 6)),
    ]
    for i, (label, val) in enumerate(meta, 3):
        ws.cell(row=i, column=1, value=label).font = bold_font
        c = ws.cell(row=i, column=2, value=val)
        c.font = normal_font
        if isinstance(val, float):
            c.number_format = num_2dp

    # Table header
    table_start = 12
    headers = ["Facies", "Cover (%)", "Mean depth (m)", "%C", "BD (g/cm³)",
               "C stock (kg C/m²)"]
    for col, h in enumerate(headers, 1):
        cell = ws.cell(row=table_start, column=col, value=h)
        cell.font = header_font
        cell.fill = header_fill
        cell.border = thin_border
        cell.alignment = Alignment(horizontal="center")

    # Data rows
    row = table_start + 1
    facies_sorted = sorted(results["facies"].keys())
    for f in facies_sorted:
        d = results["facies"][f]
        excluded = (f == "braided" and not include_brd)
        label = FACIES_LABELS.get(f, f)
        if excluded:
            label += " *"

        ws.cell(row=row, column=1, value=label).font = normal_font
        ws.cell(row=row, column=2, value=d["cover_pct"] / 100).font = normal_font
        ws.cell(row=row, column=2).number_format = pct_fmt
        ws.cell(row=row, column=3, value=d["mean_depth_m"]).font = normal_font
        ws.cell(row=row, column=3).number_format = num_3dp
        ws.cell(row=row, column=4, value=d["%C"]).font = normal_font
        ws.cell(row=row, column=4).number_format = num_1dp
        ws.cell(row=row, column=5, value=d["bd"]).font = normal_font
        ws.cell(row=row, column=5).number_format = num_2dp
        ws.cell(row=row, column=6, value=d["c_stock"]).font = normal_font
        ws.cell(row=row, column=6).number_format = num_2dp

        for col in range(1, 7):
            ws.cell(row=row, column=col).border = thin_border

        row += 1

    # Total row
    total_fill = PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid")
    ws.cell(row=row, column=1, value="TOTAL").font = bold_font
    ws.cell(row=row, column=6, value=results["total_c"]).font = bold_font
    ws.cell(row=row, column=6).number_format = num_2dp
    for col in range(1, 7):
        ws.cell(row=row, column=col).fill = total_fill
        ws.cell(row=row, column=col).border = thin_border

    row += 1
    ws.cell(row=row, column=1, value="Equivalent (t C/ha)").font = bold_font
    ws.cell(row=row, column=6, value=results["total_c"] * 10).font = bold_font
    ws.cell(row=row, column=6).number_format = num_1dp
    for col in range(1, 7):
        ws.cell(row=row, column=col).fill = total_fill
        ws.cell(row=row, column=col).border = thin_border

    # Footnote
    row += 2
    if not include_brd:
        ws.cell(row=row, column=1,
                value="* Braided river deposits excluded from C total").font = Font(
                    name="Arial", italic=True, size=10)

    # Column widths
    widths = [22, 10, 14, 8, 12, 16, 18]
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[chr(64 + i)].width = w

    _reorder_sheets(wb)
    wb.save(xlsx_path)
    print(f"  Saved sheet '{name}' to: {xlsx_path}")
    return xlsx_path


def generate_html_calculator(results, name, outdir, cal=None,
                              classmap=None, facies_code_map=None):
    """Generate self-contained HTML calculator matching Montenau dark style.

    When *cal*, *classmap* and *facies_code_map* are supplied, the page
    includes an interactive stacked-area thickness profile chart drawn on
    ``<canvas>``.  Without them the chart section is omitted.
    """
    facies_data = results["facies"]
    facies_list = sorted(facies_data.keys())
    fp_width = results["fp_width_m"]
    include_brd = results.get("include_brd", False)

    # --- Build per-facies JS data ---
    psrc = results.get("param_sources", {})
    rows_js = []
    for f in facies_list:
        d = facies_data[f]
        total_area = d.get("total_area_m2", d.get("integral", d["mean_depth_m"] * fp_width))
        src = psrc.get(f, {})
        pctc_file = "true" if src.get("pctC") == "file" else "false"
        bd_file = "true" if src.get("bd") == "file" else "false"
        rows_js.append(
            f'{{name:"{f}",label:"{FACIES_LABELS.get(f, f)}",'
            f'color:"{CHART_COLORS.get(f, "#999")}",'
            f'cover:{d["cover_pct"]:.2f},totalArea:{total_area:.6f},'
            f'pctC:{d["%C"]:.6f},bd:{d["bd"]:.6f},'
            f'pctCFromFile:{pctc_file},bdFromFile:{bd_file}}}'
        )
    rows_str = ",\n    ".join(rows_js)

    # --- Build thickness-profile JSON (sampled every ~2 m) ---
    profile_js = "[]"
    if cal is not None and classmap is not None and facies_code_map is not None:
        px_per_m_x = cal["px_per_m_x"]
        px_per_m_y = cal["px_per_m_y"]
        plot_left = cal.get("plot_left", cal["yaxis_x"] + 2)
        x_origin = cal.get("x_origin_px", plot_left) - plot_left
        pa_w = classmap.shape[1]
        step_px = max(1, int(px_per_m_x * 2))
        profile_rows = []
        for xp in range(0, pa_w, step_px):
            d_m = (xp - x_origin) / px_per_m_x
            col = classmap[:, min(xp, pa_w - 1)]
            entry = {f"d": round(d_m, 1)}
            for f in facies_list:
                codes = [c for c, n in facies_code_map.items() if n == f]
                thickness = float(np.sum(col == codes[0]) / px_per_m_y) if codes else 0.0
                entry[f] = round(thickness, 3)
            profile_rows.append(entry)
        import json
        profile_js = json.dumps(profile_rows, separators=(",", ":"))

    # --- Calibration info for methodology section ---
    cal_info = ""
    if cal is not None:
        px_x = cal.get("px_per_m_x", 0)
        px_y = cal.get("px_per_m_y", 0)
        area_per_px = 1.0 / (px_x * px_y) if px_x > 0 and px_y > 0 else 0
        cal_info = (f"Scale: {px_x:.2f} px/m (x), {px_y:.2f} px/m (y) "
                    f"&rarr; {area_per_px:.6f} m&sup2;/pixel.")

    total_area_m2 = sum(d.get("total_area_m2", d.get("integral", 0))
                        for d in facies_data.values())

    html = textwrap.dedent(f"""\
    <!DOCTYPE html>
    <html lang="en">
    <head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>{name} Carbon Calculator</title>
    <style>
    @import url('https://fonts.googleapis.com/css2?family=DM+Sans:ital,wght@0,400;0,500;0,700&family=JetBrains+Mono:wght@400;500&display=swap');
    :root {{
      --bg:#0d0d0d;--surface:#161616;--border:#2a2a2a;
      --fg:#e0e0e0;--fg-dim:#888;--fg-muted:#666;
      --accent:#4ecdc4;--accent-warm:#ffe66d;
      --font-body:'DM Sans',system-ui,sans-serif;
      --font-mono:'JetBrains Mono',ui-monospace,monospace;
      color-scheme:dark;
    }}
    *{{box-sizing:border-box;margin:0;padding:0}}
    body{{background:var(--bg);color:var(--fg);font-family:var(--font-body);
         padding:24px 20px;line-height:1.5;margin:0}}
    .wrap{{max-width:1100px;margin:0 auto}}
    h1{{font-size:22px;font-weight:700;color:#f0f0f0;margin:0}}
    .subtitle{{font-size:13px;color:var(--fg-dim);margin:4px 0 0}}
    .tiles{{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin:24px 0}}
    .tile{{background:var(--surface);border:1px solid var(--border);border-radius:8px;
          padding:16px 18px;border-left:3px solid var(--accent)}}
    .tile-label{{font-size:11px;color:var(--fg-muted);text-transform:uppercase;letter-spacing:.5px;margin-bottom:6px}}
    .tile-value{{font-size:18px;font-weight:700;color:var(--accent)}}
    .card{{background:var(--surface);border:1px solid var(--border);border-radius:8px;
          padding:20px 16px;margin-bottom:16px}}
    .card h2{{font-size:14px;font-weight:600;color:#bbb;margin:0 0 16px 4px}}
    .chart-container{{width:100%;overflow-x:auto}}
    .param-table{{width:100%;border-collapse:collapse;font-size:12px;font-variant-numeric:tabular-nums}}
    .param-table th{{padding:8px 6px;text-align:right;color:var(--fg-dim);font-weight:500;
                    white-space:nowrap;border-bottom:1px solid #333}}
    .param-table th:first-child{{text-align:left}}
    .param-table td{{padding:8px 6px;text-align:right;border-bottom:1px solid #222}}
    .param-table td:first-child{{text-align:left}}
    .facies-name{{display:flex;align-items:center;gap:8px;font-weight:500}}
    .facies-dot{{width:10px;height:10px;border-radius:2px;flex-shrink:0}}
    .param-input{{width:56px;background:#222;border:1px solid #444;border-radius:4px;
                 padding:4px 6px;text-align:right;font-size:12px;
                 font-family:var(--font-mono);outline:none;color:var(--fg)}}
    .param-input.pctc{{color:var(--accent)}}
    .param-input.bd{{color:var(--accent-warm)}}
    .fp-input{{width:60px;background:#222;border:1px solid #444;border-radius:4px;
              padding:4px 6px;text-align:right;font-size:13px;
              font-family:var(--font-mono);color:var(--accent);outline:none}}
    .total-row td{{padding:10px 6px;font-weight:700;font-size:13px;
                  border-top:2px solid #444;border-bottom:none}}
    .excl-row{{opacity:.5}}
    .bottom-grid{{display:grid;grid-template-columns:1fr 280px;gap:16px;margin-bottom:16px}}
    @media(max-width:700px){{.bottom-grid{{grid-template-columns:1fr}}}}
    .pie-legend{{font-size:11px;color:var(--fg-dim);line-height:1.6;margin-top:8px}}
    .pie-legend-item{{display:flex;align-items:center;gap:6px}}
    .pie-legend-dot{{width:8px;height:8px;border-radius:2px;flex-shrink:0}}
    .methodology{{font-size:12px;color:#999;line-height:1.7}}
    .methodology strong{{color:#ccc}}
    .methodology code{{background:#222;padding:2px 6px;border-radius:3px;
                      color:var(--accent);font-family:var(--font-mono);font-size:11px}}
    .cstock-high{{font-weight:700;color:var(--accent)}}
    .cstock-low{{font-weight:700;color:var(--fg-dim)}}
    .tooltip{{position:absolute;pointer-events:none;background:#1a1a1a;border:1px solid #333;
             border-radius:6px;padding:10px 14px;font-size:12px;display:none;z-index:10}}
    </style>
    </head>
    <body>
    <div class="wrap">
      <div>
        <h1>{name} Catena</h1>
        <p class="subtitle">
          Area-based carbon stock calculator &middot;
          Floodplain width:
          <input class="fp-input" type="number" step="1" min="1" id="fpWidth"
                 value="{fp_width:.0f}"> m &middot;
          Method: {results['method']} &middot;
          Unclassified: {results['unclassified_pct']:.1f}%
        </p>
      </div>

      <div class="tiles" id="tiles"></div>

      <div class="card">
        <h2>Facies Thickness Along Transect</h2>
        <div class="chart-container" id="chart-container" style="position:relative">
          <canvas id="areaChart" height="300"></canvas>
          <div class="tooltip" id="chartTooltip"></div>
        </div>
      </div>

      <div class="bottom-grid">
        <div class="card" style="margin-bottom:0">
          <h2>Per-Facies Parameters &amp; Results</h2>
          <div style="overflow-x:auto">
            <table class="param-table">
              <thead><tr>
                <th>Facies</th><th>Cover %*</th><th>Area (m&sup2;)*</th>
                <th>Depth (m)*</th><th>%C</th><th>BD (g/cm&sup3;)</th>
                <th>C stock (kg/m&sup2;)</th>
              </tr></thead>
              <tbody id="tableBody"></tbody>
            </table>
          </div>
          <p style="font-size:10px;color:var(--fg-muted);margin:10px 0 0">
            * Read-only &mdash; derived from pixel analysis.
            <span style="color:#6dbf8b">&dagger;</span> value from CN/BD file.
            {'Braided river deposits INCLUDED in C total.' if include_brd else 'Braided river deposits excluded from C total.'}
          </p>
        </div>
        <div class="card" style="margin-bottom:0;display:flex;flex-direction:column;align-items:center">
          <h2 style="align-self:flex-start">C Contribution</h2>
          <canvas id="pieChart" width="220" height="220"></canvas>
          <div class="pie-legend" id="pieLegend"></div>
        </div>
      </div>

      <div class="card">
        <h2>Methodology</h2>
        <div class="methodology">
          <p style="margin:0 0 8px"><strong>Scale:</strong> {cal_info}
             Total sediment area: {total_area_m2:.1f} m&sup2;.</p>
          <p style="margin:0 0 8px"><strong>Formula:</strong>
             <code>C_stock = (%C/100) &times; BD &times; (area/width) &times; 1000</code>
             &rarr; C_total = &Sigma; C_stock_i. &times;10 for t&nbsp;C/ha.</p>
        </div>
      </div>
    </div>

    <script>
    (function(){{
    var FACIES=[
        {rows_str}
    ];
    var PROFILE={profile_js};
    var INCLUDE_BRD={'true' if include_brd else 'false'};
    var FACIES_ORDER=FACIES.map(function(f){{return f.name}});

    function calc(){{
      var fpW=parseFloat(document.getElementById('fpWidth').value)||1;
      var totalC=0;
      FACIES.forEach(function(f){{
        var depth=fpW>0?f.totalArea/fpW:0;
        var cStock=(f.pctC/100)*f.bd*depth*1000;
        f._depth=depth;f._cStock=cStock;
        if(INCLUDE_BRD||f.name!=='braided')totalC+=cStock;
      }});
      return totalC;
    }}

    function renderTiles(totalC){{
      var best=FACIES.filter(function(f){{return f.name!=='braided'}})
                     .sort(function(a,b){{return b._cStock-a._cStock}})[0];
      var bestPct=totalC>0?(best._cStock/totalC*100).toFixed(0):'0';
      var data=[
        {{label:'Total C stock',value:totalC.toFixed(2)+' kg/m\\u00b2',accent:'#4ecdc4'}},
        {{label:'Equivalent',value:(totalC*10).toFixed(1)+' t C/ha',accent:'#ffe66d'}},
        {{label:'Dominant contributor',
         value:best.label.split(' ')[0]+' ('+bestPct+'%)',accent:best.color}},
        {{label:'Total sediment area',value:'{total_area_m2:.1f} m\\u00b2',accent:'#a0a0a0'}}
      ];
      document.getElementById('tiles').innerHTML=data.map(function(d){{
        return '<div class="tile" style="border-left-color:'+d.accent+'">'
          +'<div class="tile-label">'+d.label+'</div>'
          +'<div class="tile-value" style="color:'+d.accent+'">'+d.value+'</div></div>';
      }}).join('');
    }}

    /* Build the table once (inputs stay in the DOM). */
    var FILE_MARK=' <span style="color:#6dbf8b;font-size:10px" title="from CN/BD file">&dagger;</span>';
    function buildTable(){{
      var tbody=document.getElementById('tableBody');
      var html='';
      FACIES.forEach(function(f){{
        var rowCls=(!INCLUDE_BRD&&f.name==='braided')?'excl-row':'';
        var cMark=f.pctCFromFile?FILE_MARK:'';
        var bMark=f.bdFromFile?FILE_MARK:'';
        html+='<tr class="'+rowCls+'" id="row-'+f.name+'">'
          +'<td><div class="facies-name"><span class="facies-dot" style="background:'+f.color+'"></span>'+f.label+'</div></td>'
          +'<td style="color:#999">'+f.cover.toFixed(1)+'</td>'
          +'<td style="color:#999">'+f.totalArea.toFixed(1)+'</td>'
          +'<td style="color:#999" id="depth-'+f.name+'"></td>'
          +'<td><input class="param-input pctc" type="text" inputmode="decimal"'
          +' value="'+f.pctC.toFixed(1)+'" data-key="'+f.name+'" data-field="pctC">'+cMark+'</td>'
          +'<td><input class="param-input bd" type="text" inputmode="decimal"'
          +' value="'+f.bd.toFixed(2)+'" data-key="'+f.name+'" data-field="bd">'+bMark+'</td>'
          +'<td id="cstock-'+f.name+'"></td></tr>';
      }});
      html+='<tr class="total-row"><td colspan="6" style="text-align:right">'
        +'Total C stock (&Sigma;):</td>'
        +'<td id="cstock-total" style="text-align:right;font-size:15px;color:#4ecdc4"></td></tr>';
      tbody.innerHTML=html;
      /* Wire up input listeners once. */
      tbody.querySelectorAll('.param-input').forEach(function(inp){{
        inp.addEventListener('input',function(){{
          var raw=this.value.replace(/[^0-9.]/g,'');
          if(raw!==this.value)this.value=raw;
          var num=parseFloat(raw);
          if(isNaN(num)||num<0)return;
          var key=this.dataset.key,field=this.dataset.field;
          FACIES.forEach(function(f){{if(f.name===key)f[field]=num;}});
          refreshCalc();
        }});
      }});
    }}

    /* Refresh only the computed cells (depth, C stock, total). */
    function refreshTable(totalC){{
      FACIES.forEach(function(f){{
        var el=document.getElementById('depth-'+f.name);
        if(el)el.textContent=f._depth.toFixed(3);
        var cs=document.getElementById('cstock-'+f.name);
        if(cs){{
          cs.textContent=f._cStock.toFixed(2)+((!INCLUDE_BRD&&f.name==='braided')?' *':'');
          cs.className=f._cStock>1?'cstock-high':'cstock-low';
        }}
      }});
      var tot=document.getElementById('cstock-total');
      if(tot)tot.textContent=totalC.toFixed(2);
    }}

    function drawAreaChart(){{
      if(!PROFILE.length)return;
      var canvas=document.getElementById('areaChart');
      var container=document.getElementById('chart-container');
      var dpr=window.devicePixelRatio||1;
      var w=container.clientWidth,h=300;
      canvas.width=w*dpr;canvas.height=h*dpr;
      canvas.style.width=w+'px';canvas.style.height=h+'px';
      var ctx=canvas.getContext('2d');ctx.scale(dpr,dpr);
      var ml=55,mr=20,mt=10,mb=35;
      var pw=w-ml-mr,ph=h-mt-mb;
      var maxD=0;PROFILE.forEach(function(p){{if(p.d>maxD)maxD=p.d}});
      var maxY=0;
      PROFILE.forEach(function(p){{var s=0;FACIES_ORDER.forEach(function(k){{s+=p[k]||0}});if(s>maxY)maxY=s}});
      maxY=Math.ceil(maxY*4)/4;if(maxY<0.5)maxY=0.5;
      function xScale(d){{return ml+(d/maxD)*pw}}
      function yScale(v){{return mt+ph-(v/maxY)*ph}}
      ctx.strokeStyle='#2a2a2a';ctx.lineWidth=0.5;ctx.setLineDash([3,3]);
      for(var i=0;i<=4;i++){{var yv=(maxY/4)*i;var y=yScale(yv);ctx.beginPath();ctx.moveTo(ml,y);ctx.lineTo(ml+pw,y);ctx.stroke()}}
      var xStep=maxD<=100?10:maxD<=200?20:maxD<=500?50:100;
      for(var d=0;d<=maxD;d+=xStep){{var x=xScale(d);ctx.beginPath();ctx.moveTo(x,mt);ctx.lineTo(x,mt+ph);ctx.stroke()}}
      ctx.setLineDash([]);
      var stacks=PROFILE.map(function(pt){{var vals={{}},cum=0;
        FACIES_ORDER.forEach(function(k){{cum+=(pt[k]||0);vals[k]=cum}});vals._d=pt.d;return vals}});
      for(var fi=FACIES_ORDER.length-1;fi>=0;fi--){{
        var key=FACIES_ORDER[fi];var prevKey=fi>0?FACIES_ORDER[fi-1]:null;
        var f=FACIES.find(function(ff){{return ff.name===key}});
        ctx.fillStyle=f.color;ctx.globalAlpha=0.85;ctx.beginPath();
        for(var i=0;i<stacks.length;i++){{var x=xScale(stacks[i]._d);var y=yScale(stacks[i][key]);if(i===0)ctx.moveTo(x,y);else ctx.lineTo(x,y)}}
        for(var i=stacks.length-1;i>=0;i--){{var x=xScale(stacks[i]._d);var y=prevKey?yScale(stacks[i][prevKey]):yScale(0);ctx.lineTo(x,y)}}
        ctx.closePath();ctx.fill();ctx.globalAlpha=1;
      }}
      ctx.fillStyle='#888';ctx.font='11px "DM Sans",sans-serif';ctx.textAlign='center';
      for(var d=0;d<=maxD;d+=xStep)ctx.fillText(d,xScale(d),mt+ph+16);
      ctx.fillText('Distance (m)',ml+pw/2,h-4);
      ctx.textAlign='right';
      for(var i=0;i<=4;i++){{var yv=(maxY/4)*i;ctx.fillText(yv.toFixed(1),ml-6,yScale(yv)+4)}}
      ctx.save();ctx.translate(14,mt+ph/2);ctx.rotate(-Math.PI/2);ctx.textAlign='center';
      ctx.fillText('Thickness (m)',0,0);ctx.restore();
      var tooltip=document.getElementById('chartTooltip');
      canvas.onmousemove=function(e){{
        var rect=canvas.getBoundingClientRect();var mx=e.clientX-rect.left;var my=e.clientY-rect.top;
        if(mx<ml||mx>ml+pw||my<mt||my>mt+ph){{tooltip.style.display='none';return}}
        var dist=((mx-ml)/pw)*maxD;var nearest=PROFILE[0];
        for(var i=0;i<PROFILE.length;i++)if(Math.abs(PROFILE[i].d-dist)<Math.abs(nearest.d-dist))nearest=PROFILE[i];
        var ht='<div style="color:#ccc;font-weight:600;margin-bottom:6px">'+nearest.d.toFixed(0)+' m</div>';
        for(var i=FACIES_ORDER.length-1;i>=0;i--){{var k=FACIES_ORDER[i];
          if((nearest[k]||0)>0){{var ff=FACIES.find(function(x){{return x.name===k}});
            ht+='<div style="color:'+ff.color+';margin:2px 0">'+ff.label+': '+(nearest[k]).toFixed(2)+' m</div>'}}}}
        tooltip.innerHTML=ht;tooltip.style.display='block';
        tooltip.style.left=(mx+12)+'px';tooltip.style.top=(my-10)+'px';
        var tb=tooltip.getBoundingClientRect();var cb=container.getBoundingClientRect();
        if(tb.right>cb.right-4)tooltip.style.left=(mx-tb.width-12)+'px';
      }};
      canvas.onmouseleave=function(){{tooltip.style.display='none'}};
    }}

    function drawPieChart(totalC){{
      var canvas=document.getElementById('pieChart');var dpr=window.devicePixelRatio||1;
      canvas.width=220*dpr;canvas.height=220*dpr;canvas.style.width='220px';canvas.style.height='220px';
      var ctx=canvas.getContext('2d');ctx.scale(dpr,dpr);
      var cx=110,cy=110,outer=75,inner=40;
      var data=FACIES.filter(function(f){{return f._cStock>0.001&&(INCLUDE_BRD||f.name!=='braided')}})
                     .map(function(f){{return{{name:f.name,value:f._cStock,color:f.color,label:f.label}}}});
      var total=data.reduce(function(s,d){{return s+d.value}},0);
      if(total<=0)return;
      var angle=-Math.PI/2;var gap=0.03;var minSweep=Math.PI*2*0.01;
      data.forEach(function(d){{
        var sweep=Math.max((d.value/total)*Math.PI*2-gap,minSweep);
        ctx.beginPath();ctx.arc(cx,cy,outer,angle,angle+sweep);
        ctx.arc(cx,cy,inner,angle+sweep,angle,true);ctx.closePath();
        ctx.fillStyle=d.color;ctx.fill();
        ctx.strokeStyle='#161616';ctx.lineWidth=2;ctx.stroke();
        angle+=sweep+gap;
      }});
      document.getElementById('pieLegend').innerHTML=data.map(function(d){{
        return '<div class="pie-legend-item"><span class="pie-legend-dot" style="background:'
          +d.color+'"></span>'+d.label+'</div>'}}).join('');
    }}

    /* Called on every param edit – updates computed cells only. */
    function refreshCalc(){{
      var totalC=calc();
      renderTiles(totalC);
      refreshTable(totalC);
      drawPieChart(totalC);
    }}

    /* Full rebuild (init + fp-width change). */
    function fullRebuild(){{
      buildTable();
      refreshCalc();
    }}

    document.getElementById('fpWidth').addEventListener('input',fullRebuild);
    fullRebuild();
    drawAreaChart();
    window.addEventListener('resize',drawAreaChart);
    }})();
    </script>
    </body>
    </html>
    """)

    path = os.path.join(outdir, f"{name}_calculator.html")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"  Saved: {path}")
    return path
