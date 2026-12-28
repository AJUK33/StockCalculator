"""
Internal defaults for catena_carbon.py
=======================================
Colour classifiers, overlay tints, chart colours, LAB references,
facies labels, and file facies-code mappings.

You should not normally need to edit this file. To change %C and BD
values, edit FACIES_PROPERTIES at the top of catena_carbon.py, or use
the --params / --cn-file / --bd-file CLI flags.
"""

# ── RGB box-threshold classifier ──────────────────────────────────────
RGB_RULES = {
    "overbank":    lambda r, g, b: g > 100 and r < 80 and b < 100 and g > r and g > b,
    "channel_sed": lambda r, g, b: r > 180 and g > 170 and b < 120 and r > b + 80,
    "colluvial":   lambda r, g, b: r > 170 and g < 120 and b < 120 and r > g + 50 and r > b + 50,
    "braided":     lambda r, g, b: (
        (r > 140 and g > 140 and b > 140 and abs(r - g) < 30 and abs(g - b) < 30) or
        (80 < r < 170 and 80 < g < 170 and 80 < b < 170 and abs(r - g) < 25 and abs(g - b) < 25)
    ),
    "organic_rich": lambda r, g, b: r > 130 and r < 200 and g > 95 and g < 145 and b > 50 and b < 95 and r > g and g > b,
    "peat":        lambda r, g, b: r >= 85 and r < 135 and g >= 55 and g <= 110 and b <= 75 and r > g and r > b + 10,
    "gyttja":      lambda r, g, b: b > 150 and b > r + 50 and b > g + 30 and r < 130,
}

# ── CIELAB reference colours (defaults; overridden by auto-sampling) ──
# Derived from legend RGB values via skimage.color.rgb2lab
LAB_REFS_DEFAULT = {
    "peat":        [37.5,   4.4,  17.7],
    "overbank":    [49.1, -48.3,  31.4],
    "organic_rich": [53.3,  9.6,  33.3],
    "channel_sed": [90.9, -17.0,  79.0],
    "colluvial":   [52.9,  53.7,  22.9],
    "braided":     [77.5,   2.7,  -1.9],
    "gyttja":      [46.7,  19.9, -55.7],
}

LAB_MAX_DIST = 35.0
LAB_BG_DIST = 15.0
LAB_LINES_DIST = 15.0

# ── Overlay tint colours (RGBA) ──────────────────────────────────────
OVERLAY_TINTS = {
    "background":  (255, 255, 255, 0),
    "lines":       (0, 0, 0, 0),
    "overbank":    (0, 180, 0, 120),
    "channel_sed": (255, 255, 0, 160),
    "braided":     (180, 180, 180, 120),
    "peat":        (139, 69, 19, 140),
    "organic_rich": (160, 122, 75, 130),
    "gyttja":      (70, 109, 206, 130),
    "colluvial":   (208, 92, 94, 130),
    "unclassified": (255, 0, 0, 180),
}

# ── Matplotlib chart colours ─────────────────────────────────────────
CHART_COLORS = {
    "peat":        "#69553C",
    "overbank":    "#078B40",
    "organic_rich": "#A07A46",
    "channel_sed": "#F4ED3D",
    "colluvial":   "#D05C5E",
    "braided":     "#C4BFC5",
    "gyttja":      "#466DCE",
}

# ── Human-readable facies labels ─────────────────────────────────────
FACIES_LABELS = {
    "peat":        "Peat",
    "overbank":    "Overbank deposits",
    "organic_rich": "Organic-rich / peaty mineral",
    "channel_sed": "River bed sediments",
    "colluvial":   "Colluvial deposits",
    "braided":     "Braided river deposits",
    "gyttja":      "Gyttja",
}

# ── CN file carbon column ────────────────────────────────────────────
# The first of these found in a CN file is used. Matching ignores capitals
# and spaces. Organic carbon comes first, so it is used wherever a file has
# it (Zeverenbeek); other files fall back to total %C.
C_COLUMN_CANDIDATES = ["%C organic", "%Corg", "%OC", "OC", "%C", "C%", "c_pct", "carbon"]

# ── CN/BD file facies-code mapping ───────────────────────────────────
# Maps uppercased codes from CN/BD xlsx files to internal facies names.
# Add new codes here if your files use different abbreviations.
FILE_FACIES_CODE_MAP = {
    "P":    "peat",
    "OV":   "overbank",
    "BRD":  "braided",
    "CS":   "channel_sed",
    "CO":   "colluvial",
    "GY":   "gyttja",
    "OR":   "organic_rich",
}
