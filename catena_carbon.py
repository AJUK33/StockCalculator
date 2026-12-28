#!/usr/bin/env python3
"""
Catena Carbon Stock Extractor
=============================
Standalone CLI for extracting facies proportions, sediment thicknesses,
and carbon stocks from catena cross-section images.
"""
import argparse
import os
import re
import sys
import unicodedata
import webbrowser
import numpy as np
from PIL import Image

# Internal colour rules, labels, and mappings live in catena_defaults.py;
# all processing functions live in catena_functions.py.
# Ensure the script's own directory is on the import path.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from catena_defaults import FILE_FACIES_CODE_MAP
from catena_functions import (
    load_image,
    read_cn_file, read_bd_file, assign_facies_to_bd,
    compute_params_from_files, prompt_missing_params,
    detect_axes, confirm_calibration,
    classify_rgb_vectorised, classify_lab_vectorised,
    analyse_pixel_count, analyse_thickness,
    print_results, save_summary_txt,
    show_input_image, generate_overlay, generate_reconstruction,
    generate_charts, save_to_xlsx, generate_html_calculator,
)

# ════════════════════════════════════════════════════════════════════════
#  USER CONTROLS
#  Edit the settings below before running. CLI arguments override these.
# ════════════════════════════════════════════════════════════════════════

LOCATION = "home"   # "home" or "work"
ROOTS = {
    "home": r"C:\Users\Alexander\OneDrive - KU Leuven",
    "work": r"C:\Users\u0161510\OneDrive - KU Leuven",
}
ROOT = ROOTS[LOCATION]
if not os.path.isdir(ROOT):
    raise FileNotFoundError(f"OneDrive folder not found for LOCATION = '{LOCATION}': {ROOT}\n"
                            "Switch LOCATION to the other machine or correct ROOTS.")
FIGS = os.path.join(ROOT, "Publication_01", "Figures")

IMAGE       = os.path.join(ROOT, "Publication_01", "Figures","Spearman", "OtherSites", "Dee_Craig An Lochain_StockTake.png")
NAME        = r"Dee - Craig An Lochain"
# Set either to None (or "none") to skip it. Without both files, %C and BD
# come from FACIES_PROPERTIES below (and any --params overrides).
CN_FILE     = None #os.path.join(FIGS, "Input", "CN_Kerkhoven.xlsx")
BD_FILE     = None #os.path.join(FIGS, "Input", "BD_Kerkhoven.xlsx")

# ── Output ───────────────────────────────────────────────────────────
OUTDIR      = os.path.join(FIGS, "StockCalc")
XLSX        = os.path.join(FIGS, "StockCalc", "ReCarbonStockCalc.xlsx")

# ── Axis calibration ────────────────────────────────────────────────
#  Read the tick spacing from the axis labels on your catena image.
#  The input image is displayed in the plots pane at startup so you
#  can verify these values before the run proceeds.
X_TICK      = 50          # X-axis tick spacing in metres (e.g. 50 for 0,50,100,150)
Y_TICK      = 2         # Y-axis tick spacing in metres (usually 0.5)

# ── Analysis toggles ────────────────────────────────────────────────
LAB_CLASS   = True          # True = CIELAB distance classifier (slower, more robust)
PIXEL       = True          # True = pixel-count method, False = average-thickness method
RECONSTRUCT = False         # True = generate cross-section reconstruction image
INCLUDE_BRD = False         # True = include braided river deposits in C total
AXIS_CALIB  = True          # True = pause for interactive axis calibration review
NO_BROWSER  = False         # True = don't auto-open calculator in browser
DPI         = 200           # DPI for matplotlib chart exports

# ── Floodplain width ────────────────────────────────────────────────
#  Priority: FP_WIDTH (or --fp-width) > FP_XLSX lookup > detection from image.
#  FP_WIDTH = None looks the site up in FP_XLSX by NAME; a number forces it.
FP_WIDTH    = None
FP_XLSX     = os.path.join(FIGS, "StreamPower", "stream_power_calculator.xlsx")

# ── Facies to detect ────────────────────────────────────────────────
#  Only these facies will be looked for by the classifier.
#  Remove any that are not present at your site to avoid phantom detections.
DETECT_FACIES = ["peat", "braided","overbank","organic_rich","channel_sed"]

# ── Facies properties ────────────────────────────────────────────────
#  %C  = organic carbon content (weight %)
#  BD  = dry bulk density (g/cm3)
#
#  These are the fallback values used when no CN/BD files are supplied
#  and no --params override is given for a facies.

# #Dee
FACIES_PROPERTIES = {
    "peat":        {"%C": 32.943, "bd": 0.214},
    "overbank":    {"%C":  4.042, "bd": 0.813},
    "organic_rich": {"%C": 11.553, "bd": 0.560},
    "channel_sed": {"%C":  4.322, "bd": 0.836},
    "colluvial":   {"%C":  1.374, "bd": 1.106114395},
    "braided":     {"%C":  0.0, "bd": 1.60},
}

# #Dijle
# FACIES_PROPERTIES = {
#     "peat":        {"%C": 27.526, "bd": 0.319852712},
#     "overbank":    {"%C":  1.374, "bd": 1.106},
#     "organic_rich": {"%C": 19.322, "bd": 0.573926468},
#     "channel_sed": {"%C":  2.501, "bd": 1.288},
#     "colluvial":   {"%C":  1.374, "bd": 1.106114395},
#     "braided":     {"%C":  0.0, "bd": 1.60},
# }

#Mombeek
# FACIES_PROPERTIES = {
#     "peat":        {"%C": 27.526, "bd": 0.319852712},
#     "overbank":    {"%C":  1.374, "bd": 1.106114395},
#     "organic_rich": {"%C": 19.322, "bd": 0.573926468},
#     "channel_sed": {"%C":  2.501, "bd": 1.287919361},
#     "colluvial":   {"%C":  1.106114395, "bd": 1.001},
#     "braided":     {"%C":  0.0, "bd": 1.60},
# }

#Nete & Zwarte Beek 
# "channel_sed": {"%C":  10.875, "bd": 0.970},
#      "overbank":    {"%C":  3.146, "bd": 0.945},
#      "colluvial":   {"%C":  3.146, "bd": 0.945},

#Ambleve-Upper 
#"channel_sed": {"%C":  8.68, "bd": 1.0905},
#"overbank":    {"%C":  1.374, "bd": 1.106},

# ════════════════════════════════════════════════════════════════════════
# FLOODPLAIN WIDTH LOOKUP
# ════════════════════════════════════════════════════════════════════════
def _tokens(s):
    """Lowercase, strip accents (Amblève -> ambleve), split on non-alphanumerics."""
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode().lower()
    return [t for t in re.split(r"[^a-z0-9]+", s) if t]


def _norm_header(c):
    return " ".join(str(c).split()).lower() if c is not None else ""


def lookup_fp_width(xlsx_path, site_name):
    """Find the floodplain width for site_name in the stream power workbook.

    The header row is located by its 'Section' cell, so title rows above it
    do not matter. The width column is the one headed 'Floodplain width',
    falling back to column L. A row matches when its Section name appears in
    site_name as whole words, in any order and with any separator, so
    'Grote Nete - Kerkhoven', 'Kerkhoven_GroteNete' and 'kerkhoven' all find
    Kerkhoven. A Catchment match breaks ties. Returns (width, description)
    or (None, reason).
    """
    if not xlsx_path or not os.path.isfile(xlsx_path):
        return None, f"workbook not found: {xlsx_path}"
    try:
        from openpyxl import load_workbook
        wb = load_workbook(xlsx_path, read_only=True, data_only=True)
    except Exception as e:
        return None, f"could not open {xlsx_path} ({e})"

    name_tok = set(_tokens(site_name))
    name_join = "".join(_tokens(site_name))
    candidates = []

    for ws in wb.worksheets:
        i_sec = i_cat = i_fp = None
        for row in ws.iter_rows(values_only=True):
            cells = [_norm_header(c) for c in row]
            if i_sec is None:
                if "section" in cells:
                    i_sec = cells.index("section")
                    i_cat = cells.index("catchment") if "catchment" in cells else None
                    i_fp = next((i for i, c in enumerate(cells)
                                 if c.startswith("floodplain width")), 11)  # col L
                continue
            if len(row) <= max(i_sec, i_fp) or row[i_sec] is None:
                continue
            try:
                fp = float(row[i_fp])
            except (TypeError, ValueError):
                continue
            sec_tok = _tokens(row[i_sec])
            if not sec_tok:
                continue
            sec_join = "".join(sec_tok)
            word_match = set(sec_tok) <= name_tok
            # Joined-string fallback catches 'DoodeBemde'; short names
            # such as 'Thy' must match as whole words.
            join_match = len(sec_join) >= 5 and sec_join in name_join
            if not (word_match or join_match):
                continue
            cat = row[i_cat] if i_cat is not None and len(row) > i_cat else None
            cat_tok = _tokens(cat) if cat else []
            cat_match = bool(cat_tok) and (set(cat_tok) <= name_tok
                                           or "".join(cat_tok) in name_join)
            score = (cat_match, word_match, len(sec_join))
            candidates.append((score, fp, f"{row[i_sec]} ({cat}), sheet '{ws.title}'"))
    wb.close()

    if not candidates:
        return None, f"no Section name in {os.path.basename(xlsx_path)} matches '{site_name}'"
    candidates.sort(key=lambda c: c[0], reverse=True)
    best = candidates[0]
    rivals = [c for c in candidates[1:] if c[0] == best[0] and c[1] != best[1]]
    if rivals:
        listed = "; ".join(f"{c[2]} = {c[1]:g} m" for c in [best] + rivals)
        return None, f"ambiguous match for '{site_name}': {listed}"
    return best[1], best[2]


# ════════════════════════════════════════════════════════════════════════
# MAIN
# ════════════════════════════════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(
        description="Catena Carbon Stock Extractor",
    )
    parser.add_argument("image", nargs="?", default=IMAGE or None,
                        help="Path to catena cross-section image")
    parser.add_argument("--name", default=NAME or None,
                        help="Site name (used for output folder and filenames)")
    parser.add_argument("--outdir", default=OUTDIR,
                        help="Parent output directory (default: current directory)")
    parser.add_argument("--lab-class", action="store_true", default=LAB_CLASS,
                        help="Use CIELAB distance classifier (slower, more robust)")
    parser.add_argument("--pixel", action="store_true", default=PIXEL,
                        help="Use pixel-count method (default); --no-pixel for average-thickness")
    parser.add_argument("--no-pixel", dest="pixel", action="store_false",
                        help="Use average-thickness method instead of pixel-count")
    parser.add_argument("--reconstruct", action="store_true", default=RECONSTRUCT,
                        help="Generate cross-section reconstruction image")
    parser.add_argument("--include-brd", action="store_true", default=INCLUDE_BRD,
                        help="Include braided river deposits in C total (excluded by default)")
    parser.add_argument("--axis-calib", action="store_true", default=AXIS_CALIB,
                        help="Pause for interactive axis calibration confirmation")
    parser.add_argument("--no-browser", action="store_true", default=NO_BROWSER,
                        help="Don't auto-open calculator in browser")
    parser.add_argument("--dpi", type=int, default=DPI,
                        help="DPI for matplotlib charts (default: 150)")
    parser.add_argument("--fp-width", type=float, default=FP_WIDTH,
                        help="Force floodplain width (m); skips the xlsx lookup")
    parser.add_argument("--fp-xlsx", type=str, default=FP_XLSX or None,
                        help="Stream power workbook to look up floodplain width by site name")
    parser.add_argument("--x-tick", type=float, default=X_TICK,
                        help="X-axis tick spacing (m), read from image labels (e.g. 50 for 0,50,100,150)")
    parser.add_argument("--y-tick", type=float, default=Y_TICK,
                        help="Y-axis tick spacing (m), default 0.5")
    parser.add_argument("--cn-file", type=str, default=CN_FILE or None,
                        help="CN file (xls/xlsx) with Depth, %%C, Facies columns")
    parser.add_argument("--bd-file", type=str, default=BD_FILE or None,
                        help="BD file (xls/xlsx) with depth and bulk density columns")
    parser.add_argument("--params", type=str, default=None,
                        help="Override facies params: facies:pctC:BD,... (e.g. overbank:3.5:1.25)")
    parser.add_argument("--detect-facies", type=str, default=",".join(DETECT_FACIES),
                        help="Comma-separated facies to detect (default: %(default)s)")
    parser.add_argument("--xlsx", type=str, default=XLSX or None,
                        help="Path to xlsx file for results export (each run adds a sheet)")

    args = parser.parse_args()

    # Validate required inputs
    if not args.image:
        parser.error("No image specified. Set IMAGE at the top of this file or pass it as an argument.")
    if not args.name:
        parser.error("No site name specified. Set NAME at the top of this file or use --name.")

    # Strip whitespace from name (trailing spaces break Windows paths)
    args.name = args.name.strip()

    # Floodplain width: manual value > workbook lookup > image detection
    fp_source = "image"
    if args.fp_width is not None:
        fp_source = "manual"
        print(f"\nFloodplain width set manually: {args.fp_width:g} m")
    elif args.fp_xlsx:
        width, info = lookup_fp_width(args.fp_xlsx, args.name)
        if width is not None:
            args.fp_width = width
            fp_source = "xlsx"
            print(f"\nFloodplain width from workbook: {width:g} m  [{info}]")
        else:
            print("\n" + "!" * 72)
            print(f"  WARNING: floodplain width lookup failed: {info}")
            print("  Falling back to the width detected from the image.")
            print("!" * 72)

    # Parse param overrides (applied later, after file-based params if any)
    cli_overrides = {}
    if args.params:
        for entry in args.params.split(","):
            parts = entry.strip().split(":")
            if len(parts) == 3:
                f_name, pc, bd = parts[0], float(parts[1]), float(parts[2])
                cli_overrides[f_name] = {"%C": pc, "bd": bd}
                print(f"  CLI override: {f_name} -> %C={pc}, BD={bd}")

    # Normalise CN/BD file arguments: None, "", "none" or "null" all mean no file
    def _file_or_none(p, label):
        if p is None or str(p).strip().lower() in ("", "none", "null"):
            return None
        if not os.path.isfile(p):
            print(f"ERROR: {label} file not found: {p}")
            sys.exit(1)
        return p
    args.cn_file = _file_or_none(args.cn_file, "CN")
    args.bd_file = _file_or_none(args.bd_file, "BD")

    # BD measurements get their facies from the CN depth boundaries, so a BD
    # file cannot be used alone. A CN file alone gives measured %C with
    # default BD.
    if args.bd_file and not args.cn_file:
        print("  WARNING: BD file given without a CN file. BD facies come from the CN "
              "depth boundaries, so the BD file is ignored.")
        args.bd_file = None
    if args.cn_file and not args.bd_file:
        print("  CN file only: %C from file, BD from FACIES_PROPERTIES.")
    if not args.cn_file:
        print("  No CN/BD files: using FACIES_PROPERTIES defaults (plus any --params).")

    # Load image
    print(f"\nLoading image: {args.image}")
    arr = load_image(args.image)
    H, W, _ = arr.shape
    print(f"  Image size: {W} x {H} px")

    # Show input image in plots pane
    show_input_image(arr, args.name)
    print(f"  >> Check the image in the plots pane to verify X_TICK={args.x_tick} m "
          f"and Y_TICK={args.y_tick} m match the axis labels.")

    # Create output directory
    outdir = os.path.join(args.outdir, args.name)
    os.makedirs(outdir, exist_ok=True)
    print(f"  Output directory: {outdir}")

    # Axis detection
    print("\nDetecting axes...")
    cal = detect_axes(arr, verbose=True,
                      x_tick_spacing=args.x_tick,
                      y_tick_spacing=args.y_tick)

    if args.axis_calib:
        cal = confirm_calibration(cal)

    # Parse facies to detect
    detect_facies = [f.strip() for f in args.detect_facies.split(",") if f.strip()]
    print(f"\nFacies to detect: {', '.join(detect_facies)}")

    # Classification
    mode_label = "CIELAB distance" if args.lab_class else "RGB box-threshold"
    print(f"Classifying pixels ({mode_label})...")

    if args.lab_class:
        classmap, facies_code_map, facies_detected = classify_lab_vectorised(
            arr, cal, detect_facies=detect_facies)
    else:
        classmap, facies_code_map, facies_detected = classify_rgb_vectorised(
            arr, cal, detect_facies=detect_facies)

    print(f"  Facies detected (raw): {', '.join(facies_detected)}")

    # Count pixels per facies and filter out noise (absolute min only)
    total_sed = sum(int(np.sum(classmap == code)) for code in facies_code_map)
    min_pixels = 100  # only remove truly spurious detections

    codes_to_remove = []
    for code, f in list(facies_code_map.items()):
        c = int(np.sum(classmap == code))
        if c < min_pixels:
            codes_to_remove.append((code, f, c))

    for code, f, c in codes_to_remove:
        classmap[classmap == code] = 99  # reclassify as unclassified
        del facies_code_map[code]
        facies_detected.remove(f)
        print(f"  Filtered out {f}: only {c} pixels ({100*c/total_sed:.2f}%), below {min_pixels} px threshold")

    # Recount after filtering
    total_sed = sum(int(np.sum(classmap == code)) for code in facies_code_map)
    unc = int(np.sum(classmap == 99))
    print(f"  Facies retained: {', '.join(facies_detected)}")
    print(f"  Sediment pixels: {total_sed:,}")
    print(f"  Unclassified: {unc:,} ({100*unc/(total_sed+unc):.1f}%)")
    for code, f in sorted(facies_code_map.items()):
        c = int(np.sum(classmap == code))
        print(f"    {f:18s}: {c:10,} ({100*c/total_sed:.1f}%)")

    # Build params: file-based, then CLI overrides, then defaults
    # Track source of each value: "file", "cli", or "default"
    params = dict(FACIES_PROPERTIES)
    param_sources = {f: {"pctC": "default", "bd": "default"}
                     for f in FACIES_PROPERTIES}

    if args.cn_file:
        print(f"\nReading CN/BD files...")
        print(f"  CN: {args.cn_file}")
        print(f"  BD: {args.bd_file or 'not supplied'}")
        cn_records = read_cn_file(args.cn_file)
        bd_records = read_bd_file(args.bd_file) if args.bd_file else []
        print(f"  CN records: {len(cn_records)}, BD records: {len(bd_records)}")

        # Assign facies to BD measurements using CN depth-facies boundaries
        bd_records = assign_facies_to_bd(bd_records, cn_records)

        # Compute mean %C and BD per facies
        print(f"\n  Per-facies values from files:")
        file_params, missing = compute_params_from_files(
            cn_records, bd_records, facies_detected, FILE_FACIES_CODE_MAP
        )
        params.update(file_params)
        for f in file_params:
            param_sources[f] = {"pctC": "file", "bd": "file"}

        # Prompt for missing facies (not covered by files and not in CLI overrides)
        missing_not_overridden = [(f, w, p) for f, w, p in missing
                                  if f not in cli_overrides]
        if missing_not_overridden:
            print(f"\n  {len(missing_not_overridden)} facies not fully covered by CN/BD files.")
            filled = prompt_missing_params(missing_not_overridden, FACIES_PROPERTIES)
            params.update(filled)
            # The half that did come from a file keeps its "file" label
            for f, what, _ in missing_not_overridden:
                if what == "bd":
                    param_sources[f] = {"pctC": "file", "bd": "default"}
                elif what == "%C":
                    param_sources[f] = {"pctC": "default", "bd": "file"}

    # Apply CLI --params overrides last (highest priority)
    params.update(cli_overrides)
    if cli_overrides:
        for f_name, vals in cli_overrides.items():
            param_sources.setdefault(f_name, {"pctC": "default", "bd": "default"})
            param_sources[f_name] = {"pctC": "cli", "bd": "cli"}
            print(f"  Applied CLI override: {f_name} -> %C={vals['%C']}, BD={vals['bd']}")

    # Analysis
    method_label = "pixel" if args.pixel else "thickness"
    print(f"\nCalculating carbon stock ({method_label} method)...")
    if args.pixel:
        results = analyse_pixel_count(classmap, facies_code_map, cal, params)
    else:
        results = analyse_thickness(classmap, facies_code_map, cal, params)

    if results is None:
        print("ERROR: Analysis failed, no sediment detected.")
        sys.exit(1)

    # Override floodplain width if requested
    if args.fp_width is not None:
        detected = results["fp_width_m"]
        results["fp_width_m"] = args.fp_width
        # Recalculate mean depths using new width
        total_c = 0
        for f, fdata in results["facies"].items():
            if "total_area_m2" in fdata:
                fdata["mean_depth_m"] = fdata["total_area_m2"] / args.fp_width if args.fp_width > 0 else 0
            elif "integral" in fdata:
                fdata["mean_depth_m"] = fdata["integral"] / args.fp_width if args.fp_width > 0 else 0
            fdata["c_stock"] = (fdata["%C"] / 100) * fdata["bd"] * fdata["mean_depth_m"] * 1000
            total_c += fdata["c_stock"]
        results["total_c"] = total_c
        print(f"  Floodplain width overridden: {detected:.0f} m -> {args.fp_width:.0f} m")

    # Store parameter sources for output labelling
    results["param_sources"] = param_sources

    # Exclude braided from C total unless --include-brd
    results["include_brd"] = args.include_brd
    if not args.include_brd and "braided" in results["facies"]:
        brd = results["facies"]["braided"]
        results["total_c"] -= brd["c_stock"]
        if brd["c_stock"] > 0.001:
            print(f"  Braided excluded from C total ({brd['c_stock']:.2f} kg/m2)")

    # Print results
    run_info = {
        "image": args.image,
        "classifier": "CIELAB distance" if args.lab_class else "RGB box-threshold",
        "method": "pixel" if args.pixel else "thickness",
        "include_brd": args.include_brd,
        "fp_width_override": args.fp_width,
        "fp_width_source": fp_source,
        "x_tick": args.x_tick,
        "y_tick": args.y_tick,
        "cn_file": args.cn_file,
        "bd_file": args.bd_file,
        "detect_facies": detect_facies,
    }
    print_results(results, args.name, cal=cal, run_info=run_info)

    # Generate outputs
    print("Generating outputs...")

    # Overlay -- disabled (included in composite instead)
    # generate_overlay(arr, classmap, cal, facies_code_map, outdir, args.name)

    # Reconstruction
    if args.reconstruct:
        generate_reconstruction(classmap, facies_code_map, cal, outdir, args.name)

    # Charts (pass input image for composite)
    generate_charts(results, cal, classmap, facies_code_map, outdir, args.name, args.dpi,
                     run_info=run_info, input_image=arr)

    # XLSX export
    if args.xlsx:
        save_to_xlsx(results, args.name, cal, args.xlsx)

    # HTML calculator
    html_path = generate_html_calculator(results, args.name, outdir,
                                          cal=cal, classmap=classmap,
                                          facies_code_map=facies_code_map)

    # Open in browser
    if not args.no_browser:
        abs_path = os.path.abspath(html_path)
        print(f"\n  Opening calculator in browser: file://{abs_path}")
        webbrowser.open(f"file://{abs_path}")

    print(f"\nDone. All outputs in: {outdir}/")


if __name__ == "__main__":
    main()
