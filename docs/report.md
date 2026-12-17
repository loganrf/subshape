# PDF report (UW-89)

The plugin entry **Sub report** (`sub-report`) makes one PDF of all the results, as the Shipshape
booklet. It writes `<name>.pdf` to the folder that you approved for the plugin at install.

## What is in the report

1. **Cover and summary.** The water, mass, displaced volume, net buoyancy, BG, the stability
   under water, the drag at the top speed, the best range, the housings verdict, and for each
   loading condition the net buoyancy with the drop weight released and the criteria verdict.
   The cover also has the list of sheets and the list of the analyses that are not in the report,
   with the reason.
2. **Submerged state** and **Buoyancy against depth** (S1).
3. **Drag** and **Speed and endurance** (S2).
4. **Thruster layout** (S4), when the design has thrusters with a thrust axis.
5. **Equilibrium polygon** and **Diving** for each loading condition (S5, at most 3 conditions).

An analysis that cannot run is left out. Examples: no thrusters, no battery, no loading data,
no main ballast tanks. The cover sheet gives the reason. The report does not stop.

## Fields

| Field | Meaning |
| --- | --- |
| `name` | The file name of the PDF, with no extension. Letters, digits, `-` and `_` only. |
| `water`, `depth` | The water and the depth, as in **Sub hydrostatics**. |
| `speeds` | The speeds of the drag and performance sheets, `from:to:step` in m/s. |
| `criteria` | `none`, `abs-submersible` or `abs-auv`: the criteria set of the cover verdicts. |
| `write_files` | `false` makes the report and gives its data, but writes no file. |
| `note` | Shows a note with the result in the model. |

## How it runs

The report is one run, so it is one undo step. Some analyses cut the model to find a
waterline. Each analysis runs between a checkpoint and a restore, so one analysis cannot change
the model that the next analysis measures. The report makes all the analyses first, then all
the sheets.

A diving step that has no waterline (the craft is almost awash, for example at 90 % main tank
fill) is a warning on that step. The model goes back to its state before the cut search, and
the other steps continue.

## Limits

- The diving sheets are for the first 3 loading conditions.
- The PDF has the drawings only. The full numbers are in the result of each entry.
- No class society has approved this report. Do the checks again before you use the results.
