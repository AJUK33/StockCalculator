# StockCalculator
A standalone for extracting facies proportions, sediment thicknesses, and carbon stocks from catena cross-section images.

## Prepare the input image

The classifier identifies facies by pixel colour, not by texture or pattern. Its colour definitions are in `catena_defaults.py`: `LAB_REFS_DEFAULT` contains the CIELAB reference colours and `RGB_RULES` contains the RGB thresholds. CIELAB classification is enabled by default (`LAB_CLASS = True` in `catena_carbon.py`); set it to `False` there to use the RGB rules. Use simple, solid, clearly distinct colours for each facies. Textures, hatching, and mottled fills are not reliable because they create many different pixel colours.

Simplify the catena image before running the script: remove the title and, especially, the legend. Keep the cross-section, plot axes, tick marks, and numeric tick labels. The script detects axes and tick marks but does not read the numeric label text, so set `X_TICK` and `Y_TICK` in `catena_carbon.py` or pass `--x-tick` and `--y-tick` with the spacing shown on the image. Review the calibration when prompted.

## Choose which facies to detect

Edit `DETECT_FACIES` near the top of `catena_carbon.py` so it lists only facies that actually appear in the image. This avoids searching for absent facies and reporting phantom detections. Use the classifier's internal names: `peat`, `overbank`, `organic_rich`, `channel_sed`, `colluvial`, `braided`, and `gyttja`. The same setting can be overridden on the command line with a comma-separated `--detect-facies` list, for example `--detect-facies peat,overbank,channel_sed`.

## Set carbon and bulk-density values

The fallback values are in `FACIES_PROPERTIES` in `catena_carbon.py`, with `%C` for organic carbon content and `bd` for dry bulk density in g/cm³. You can use these values, edit them for the site, or supply Excel input files. Set `CN_FILE` and `BD_FILE` in the script or pass `--cn-file` and `--bd-file`; command-line options override the settings in the script.

- **CN workbook:** The first worksheet should have depth, carbon, and facies columns. Depth headers such as `Depth`, `Depth (cm)`, and `depth_cm` are recognized (otherwise the first column is used). Carbon headers include `%C organic`, `%Corg`, `%OC`, `OC`, `%C`, `C%`, `c_pct`, and `carbon`; organic-carbon columns are preferred when more than one is present. Facies headers include `Facies`, `facies_code`, and `lithology`.
- **BD workbook:** The first worksheet uses its first column for depth and second column for bulk density; the first row is skipped as a header. Bulk-density measurements are assigned to facies using the CN workbook's depth/facies data, so a BD workbook cannot be used alone; `--bd-file` is ignored unless a CN file is also supplied.

Values start from `FACIES_PROPERTIES`, then values available in the input files replace the corresponding defaults. If file data is missing for a detected facies, the script offers the configured defaults or manual entry for the missing values. Finally, `--params` can override values from both files and defaults, using `facies:pctC:BD` entries separated by commas, for example `--params "peat:32.9:0.21,overbank:4.0:0.81"`.

## Run

Pass the input image as the positional argument. For example:

```bash
python catena_carbon.py path/to/catena.png --name "Site name" --detect-facies peat,overbank --x-tick 50 --y-tick 2
```

Add `--cn-file path/to/carbon.xlsx --bd-file path/to/density.xlsx` when using measurements. Results are written to a site-named subfolder under the current directory by default; use `--outdir` to change the parent directory. The results workbook defaults to `ReCarbonStockCalc.xlsx`; use `--xlsx` to choose another path. Run `python catena_carbon.py --help` to see all options.
