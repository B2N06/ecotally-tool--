# EcoTally desktop design QA

- Source visual truth path: `design-reference-desktop.png`
- Implementation screenshot: Computer Use window capture `screenshot-0`
  (1772 × 1218, EcoTally 0.27.5)
- Viewport: default 1180 × 780 logical-pixel Windows desktop window
- State: built-in example analyzed, metric guide and results visible
- Full-view evidence: the implementation retains the reference hierarchy of
  sidebar, three-step progress, import area, selected-file row, preview table,
  and primary continuation action.
- Focused-region evidence: the selected-file row and preview table were
  inspected at full capture resolution; no additional crop was needed because
  their text, borders, and alternating rows were clearly legible.

## Findings

- No actionable P0, P1, or P2 findings remain for the reported contrast issue.
- The primary action remains fully visible below the expanding preview at the
  default size; an additional geometry check at the 980 × 680 minimum size
  placed the 45-pixel-high button at y=607 inside the 680-pixel window.
- The result export action passed the same 980 × 680 geometry check at y=607
  with a 45-pixel height.
- Typography: selected filename is now bold dark green and remains readable.
- Spacing and layout: the selected state keeps the existing vertical rhythm
  without shifting surrounding controls.
- Colors and tokens: the page uses a gray-green background, white surfaces,
  and a distinct pale-green selected state with a strong green border.
- Image quality: no raster product imagery is used in this workflow; the
  native controls render sharply at the tested Windows scale.
- Copy: filename, size, and selected status remain visible in one line.
- Scientific copy: equal richness is stated as equal across sites instead of
  assigning an arbitrary single “highest” site.
- Metric copy: the guide matches the implemented Simpson convention and gives
  students the correct direction for interpreting Simpson and evenness.

## Patches made

- Darkened and separated the page and sidebar background tokens.
- Added `surface_selected` and `line_strong` semantic tokens.
- Added a two-pixel green selected-file border and bold selected text.
- Added a preview-table boundary and alternating row backgrounds.
- Added a regression test ensuring state colors remain distinct.
- Reserved the bottom import action bar before the preview table expands.
- Added an analysis-running button state and duplicate-click guard.
- Reserved the bottom results action bar before the results table expands.
- Added bordered, alternating rows to the results table.
- Added explicit wording for equal values and tied leaders.
- Added a compact metric guide to the result and help screens.

## Follow-up polish

- P3: add a native application icon in a later release.

final result: passed

## EcoTally 0.28.0 follow-up

- The results view was extended with a concise PCoA interpretation block while
  retaining the bottom-reserved export controls.
- The exported 900 × 640 ordination SVG was rendered at 144 dpi and inspected
  from `build/validation-v0.28.0/ordination-preview-4.png`.
- Equal coordinate scaling is preserved; title, diagnostic warning, axes,
  direct site labels, group legend, and provenance footer are visible without
  clipping.
- Group identity uses color plus shape, with unique combinations for up to
  25 groups rather than relying on color alone.
- The example's substantial negative eigenvalue is surfaced above the plotting
  area instead of being hidden in a table.

final result for 0.28.0: passed

## EcoTally 0.35.0 follow-up

- Live visual QA inspected all six desktop screens (Step 1 Import, Step 2
  Analysis, Step 3 Overview, PCoA Canvas with `envfit` vector and tooltip,
  Inference table, and Methods tab) at 1240 × 820 under Windows DPI awareness,
  plus automated geometry assertions at the 980 × 680 minimum viewport.
- Caught and resolved seven visual defects during live screenshot inspection:
  replaced tall stacked option rows with a 2×2 white-card grid (`Card.TCheckbutton`)
  so metadata, metric, and PERMDISP-center controls fit without scrolling;
  moved long inference prose from the Overview tab to the Inference tab so the
  sortable site table stays fully visible; fixed PCoA Canvas bottom clipping
  and left-axis (`PCoA 2`) label overlap (`left = 124`); removed narrow fixed
  button widths that clipped Chinese labels; wrapped sidebar status text; and
  repositioned PCoA hover tooltips away from canvas edges.

final result for 0.35.0: passed

## EcoTally 0.40.0 follow-up

- Extended live screenshot QA to cover the 6-tab research workspace: Step 2
  negative-eigenvalue correction combobox (`不校正` / `Lingoes` / `Cailliez`),
  Tab 4 (`指示物种与覆盖率` combining IndVal and equal-coverage Hill tables),
  and Tab 6 (`论文 Methods` with right-pinned `复制 BibTeX` and
  `复制 Methods 文本` controls).
- Resolved narrow combobox clipping and toolbar button squeeze by packing
  right-side actions first and tightening combobox labels; verified spotless
  alignment at 1240 × 820 and automated 980 × 680 minimum-height geometry checks.

final result for 0.40.0: passed
