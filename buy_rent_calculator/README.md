# Buy vs. Rent Calculator

Interactive, zero-dependency web version of `Copy of Buy_Rent calculator.xlsx` implementing all four workbook tabs, formulas, assumptions, and sensitivity grids, with live SVG charts, a target monthly rent comparator, and a toggle between the **Fixed Model** (default) and **Strict Excel Parity**.

## Run Locally

No server is required. Double-click `index.html` in Finder (or run `open index.html`) to use the calculator directly in your browser over `file://`.

Optional local HTTP server alternatives:

```bash
node server.mjs
```

By default, `server.mjs` binds to `http://127.0.0.1:8765` (and automatically picks the next free port if `8765` is in use). You can override the starting port with `PORT=9000 node server.mjs`.

```bash
python3 -m http.server 8765 --bind 127.0.0.1
```

## Run Tests

```bash
node --test tests/model.test.mjs
```

The test suite checks Strict Excel Parity against **all 8,153 cached numeric cells** in `~/Downloads/Copy of Buy_Rent calculator.xlsx` (`961` Own + `4,929` Rent + `2,263` Comparison) within `< $0.01`, plus Fixed Model behavior, 15-year mortgage payoff, out-of-bounds break-even scenarios, linked/unlinked formulas, zero-APR / 100%-down edge cases, and target rent break-even self-consistency.

## Features

- **Editable Inputs Sidebar**: All workbook inputs grouped into 7 sections, plus linked-formula toggles (`linkRentAppr`, `linkStateCapGains`, `linkPropTaxCap`) and an optional **Target Monthly Rent** comparator that highlights the verdict, chart reference line, and comparison table.
- **Overview & Charts**: KPI summary cards (never-sell and best sell-horizon break-even P/R and monthly rent), plus 3 interactive hoverable SVG charts (break-even curve, savings over time, and net worth comparison).
- **Comparison (`Comparison (output)`)**: Full `0.5`-step Price-to-Rent sensitivity heatmap for both Sell and Never-Sell scenarios, mirroring the workbook grid.
- **Yearly Calculation Tabs**: Full Year 0–30 schedules for `Own yearly Calc` and `Rent yearly calc`.
- **Inputs & Notes**: Side-by-side parameter reference, workbook notes, and calculation assumptions.
- **Strict Excel Parity Toggle**: OFF by default (uses the bug-fixed model); turn ON to reproduce the original Excel workbook cached values exactly.

## Default Bug Fixes (Fixed Model vs. Strict Excel Parity)

1. **State Non-SALT Itemizations (`Own!B32`)**: Fixed model wires State itemizations to `Inputs!B22` (default `$0`) instead of the workbook's `=B30` (`$15,000` Federal non-SALT itemizations).
2. **Mortgage Term & Payoff (`Inputs!B6`)**: Fixed model stops mortgage payments after the configured mortgage length and clamps remaining principal at `>= 0` (also guards `0%` APR and `$0` initial loan), preventing negative balances on shorter terms like 15 years.
3. **Never-Sell Security Deposit (`Rent!B91`)**: Fixed model subtracts the security deposit in the Never-Sell calculation (`-B91`, matching the Sell model) instead of adding it (`+B91`).

## Preserved Workbook Conventions & Limitations

- **Raw Inflation Rate (`Inputs!B13`)**: Stored as `0.025` (`2.50%`), even though Excel's `0%` display format renders `3%`. This app uses `2.50%` for parity.
- **Annual Compounding & Cash-Flow Timing**: Mortgage payments use annual compounding (`r / (1 - (1 + r)^-n)`). Year `0` starts the timeline and Year `y-1` cash flows compound into Year `y` cumulative totals (`C53 = (1+r)*B53 + B50`, `C91 = (1+r)*B91 + B4 + B86`).
- **Today's-Dollar Discounting**: Matches the workbook formula `(1 - inflation)^y` rather than `1 / (1 + inflation)^y`.
- **Capital Gains Exclusion (`Own yearly Calc!B59`)**: `$500,000` uninflated by default, exposed as an editable input.
- **Linked Inputs**: By default, `B11 = B10` (rent appreciation = house appreciation), `B27 = B21` (state capital gains = state income tax), and `B31 = MAX(0%, MIN(B13, 2%))` (Prop 13-style property tax cap).
- **Grid Bounds & Unclamped Break-Even**: The workbook sensitivity grid uses `0.5` P/R steps (`10.5–44.0` Sell / `10.5–49.5` Never Sell). When a break-even falls outside those bounds, the app keeps the workbook grid interpolation **and** computes and displays the exact closed-form unclamped break-even P/R and monthly rent with an explicit out-of-bounds badge.
- **Tax Model Simplifications**: Marginal tax rates are modeled as flat brackets (no dynamic bracket phase-ins), and California itemized deduction phaseouts are not dynamically recalculated.
- **Omitted Scratch Cells**: Unreferenced scratch areas (`Inputs!A61:A62` and `Comparison!Y140:AD171`, which contain `#DIV/0!`) are excluded.
