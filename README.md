# Membrane Sweep

**How much methane stays in the product as you remove more CO₂?** Compare up to five permeate pressures on the same crossflow gas membrane. Find sampled areas that satisfy both a composition limit and a recovery floor.

[Open the interactive case](https://4onv.github.io/membrane-sweep/) · [Download standalone HTML](https://github.com/4onv/membrane-sweep/releases/latest/download/index.html) · [CLI and examples](https://github.com/4onv/membrane-sweep/releases/latest)

![Illustrative CO2 removal and methane recovery limits for three permeate pressures](preview.png)

## Try the pressure comparison

1. Open the [reference case](reference.json). At 1,000 m², increasing permeate pressure from 1.5 to 5 bar absolute raises the CO₂ concentration in the retentate from 5.89% to 7.32%. Select a pressure to see every outlet component.
2. Choose the single qualifying **1,350 m²** sample at 1.5 bar. Switch the plot to **Recovery** and move the slider one step to the right to see why the next point fails.
3. Change the limits and apply them. **Edit case** accepts a JSON file or pasted text. Try **Synthetic equal permeance** to see a membrane that passes gas without enriching either component.

The initial targets of at most 5 mol% CO₂ and at least 95% methane recovery are invented for the demo. Green intervals join adjacent qualifying **samples**. A single point does not establish a continuous operating window. A narrow range can fall between samples. Select **1,001** area samples and apply the limits to refine the full range. The reference grid changes from 50 to 5 m² spacing. The slider keeps the nearest sampled area. The interval buttons and exports use the new samples.

## Offline and CLI

The release HTML runs by itself. For a checkout, keep `sweep.js` beside `index.html`. Calculations stay in your browser. Save the input for replay, full JSON for every result or CSV for one component per pressure and area. Downloads contain all cases regardless of the selected slider position.

Use Node.js 22 or 24 with no packages. Download the script and examples or clone the repo.

```sh
node sweep.js reference.json > results.json
node sweep.js synthetic.json --csv > profiles.csv
node --test  # from a checkout
```

Exit 0 means the calculation completed, even if no sample meets the targets. Exit 2 means invalid input or a numerical failure. The CSV repeats pressure-level metrics for each component. Sum component flows only within one pressure and area. Browser JSON adds a source label.

## Case format

Use the keys in [reference.json](reference.json). Optionally add `"intervals": 500` or `"intervals": 1000` for 501 or 1,001 points. Omitting the field uses 100 intervals (101 points). Numeric inputs are JSON numbers. Keep files at or below 64 kB in UTF-8. Duplicate keys, missing fields and extra fields are rejected.

| Field | Meaning |
|---|---|
| `feedKmolH`, `areaM2` | Feed in kmol/h and maximum area in m², each 0.001 to 10,000,000 |
| `feedBarA` | 0.001–1,000 bar absolute |
| `permeateBarA` | 1–5 distinct absolute pressures, nonnegative and below feed by at least one part per million. Zero is an ideal vacuum limit. |
| `components` | 2–12 components with distinct names. Each molPct must be at least 0.000001. Total must equal 100 within 1e−8 percentage points. |
| `permeanceSI` | 1e−15 to 1e−4 mol/(m² s Pa). Use permeance, already accounting for thickness. Do not enter permeability or a numeric GPU value directly. |
| `limitComponent`, `maxMolPct` | Component name and maximum retentate mole percent |
| `retainComponent`, `minRecoveryPct` | A different component and its minimum percent retained from the feed |

Names are case-sensitive, up to 30 characters, starting with an ASCII letter or digit. Other allowed characters are spaces, dots, hyphens, underscores and parentheses. Targets are inclusive from 0 to 100, with a 1e−10 percentage point comparison allowance. Displayed values are rounded. Use the flags in the export for borderline samples.

## Model and checks

This is an ideal crossflow calculation with constant permeances. Convert absolute bar to Pa by multiplying by 100,000 and kmol/h to mol/s by dividing by 3.6. For each component i with local feed mole fraction xᵢ, permeance Qᵢ and local permeate mole fraction yᵢ, at feed and permeate pressures H and L,

```text
Jᵢ = Qᵢ (H xᵢ − L yᵢ)         yᵢ = Jᵢ / J
sumᵢ [ Qᵢ H xᵢ / (J + Qᵢ L) ] = 1
dnᵢ / dA = −Jᵢ
```

Solve the decreasing scalar equation for total flux J by bisection. Integrate remaining molar flows with fourth-order Runge–Kutta. Local permeate is withdrawn immediately. Reported permeate composition is the cumulative mixed outlet, undefined at zero area. Stage cut is total permeate divided by total feed. Component recovery is retentate component flow divided by its feed flow.

Each pressure uses two and four integration steps per area interval. Compare both calculations at all common sample points. Report the finer result and the maximum absolute difference in stage cut, recoveries or outlet compositions in percentage points. Stop if that difference exceeds 0.001, the flux solve fails or an integration stage depletes a component. Refinement is a diagnostic, not an error bound.

### Limitations

For exploratory comparisons only. No measured plant validation, equipment sizing or operational recommendations. Assumes a single ideal gas phase, constant temperature, fixed pressures, no sweep gas and no pressure losses. Excludes nonideal fugacity, concentration polarization, mixed-gas effects on permeance, compression energy and economics. Pressure changes alone cannot determine the best design.

[Reference calculations and research](docs/research-2026-12-25.md) · [MIT license](LICENSE)
