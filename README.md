# Road map updates and shortest-path dependence

## Statistical replication


This archive is self-contained for the statistical checks below once Python and the two listed packages are installed. It contains derived data and analysis scripts. Neither script reads a manuscript, requests network access or calls a remote service. Tested with Python 3.12, NumPy 2.3.5 and pandas 2.2.3.

From the extracted directory, use a fresh environment. If required, install the dependencies with `python -m pip install -r requirements.txt`. Then run the following.

    python example.py
    python reproduce.py results

The second command checks file digests, prints diagnostics and writes twelve CSV files to a new directory. Supply another new directory name for a later run. A failed assertion or a checksum mismatch stops the analysis. The first script illustrates the deletion test on synthetic undirected graphs with ties. It does not generate study results.

## Reading the outputs

| Paper | File or check | What to look for |
|---|---|---|
| Table 3 and main text | transition.csv | Rows are original-graph states, columns are edited-graph states. The diagonal counts unchanged states. Cells from neither to both and back sum to 692. |
| Tables 1, 4 and 5 | budget_threshold.csv | Filter threshold to 8 for the budget series and budget to 0.2 for the threshold series. Joint means exposure changed in the same direction for C and G. |
| Tables S1 and S2, Figure 5 | contrasts.csv | Fixed, recomputed, paired change and share reclassified. All 32 nominal percentile intervals are recalculated. |
| Tables 2 and S5 | inventories.csv | The missed fraction uses updated exposure as its denominator. The excess fraction uses fixed exposure. Here joint is the intersection of inventories within one strategy. |
| Influence analysis | leave_one_out.csv | Each row removes one tile from the pooled net counts. Removing either Las Vegas 458 or 677 eliminates the ranking reversal. |
| Table 6 | demand.csv | Differences recalculated from archived sample totals. The sample draws are held fixed. |
| Table 7 and S4 text | main_error.csv and console | Group means and contributions in percentage points over 177,793 directed pairs with reference lengths. |
| Tables S3 and S7, Figure 6 | regions.csv and fig6_counts.csv | Divide joint, new and resolved by the regional N and multiply by 100 for panel (a). Their sum gives the marked percentage. Panel (b) shows C_only and G_only as counts. |
| Table S4 | data/coverage.csv | Archived counts for regions contributing pairs. The script checks the pooled totals. Khartoum contributes zero. |
| Table S6 | directions.csv | Opposite directions counted separately and then merged. |
| Table S8 and Figure 7 | conditional.csv and console | One row per restriction. Positive gaps indicate larger absolute relative error on the unexposed side. Samples overlap. |
| Figure 7b | fig7_quantiles.csv | Boxes use the 25th, 50th and 75th percentiles. Whiskers use the 10th and 90th percentiles. The mean includes every pair in the indicated subset. |

## What the inputs represent

All data files are UTF-8 CSV. The region and tile identifiers describe study geography. No endpoint coordinates, routes, imagery, raw reference networks or user accounts are required.

- **states.csv** and **unordered.csv** contain frequency tables for the 20% budget and 8-pixel threshold. Each row groups `n` pairs sharing a tile and the same indicators. `baseline` uses all initially flagged links. For probability ranking P, constrained additive selection C and greedy selection G, f and r denote exposure on the initial and edited graphs given the same remaining suspect links for that strategy. The link indicators record changes in the set of dependent suspect links. Each dependence was evaluated by deleting one remaining link at a time from the specified graph. A distance increase above 1e-9 pixels or disconnection implies dependence. The unordered data count an endpoint combination once per tile.
- **tiles.csv** contains one row per tile and setting. N counts sampled pairs, B counts initial exposure, bad counts suspect links, f and d are fixed and recomputed counts by strategy. switch counts discordant pairs after repair. appeared, disappeared and flipped count new discordance, resolved discordance and direct switches. anychange counts each reclassified pair once. **edits.csv** records counts of edited and remaining suspect links for C and G.
- **errors.csv** groups original reference-supported pairs by tile and edited exposure indicators. original, C, G and P are sums of absolute relative errors in percent. gap sums G minus C differences. worse and better count positive and negative differences with a numerical tolerance of 1e-10 percentage points. n is the group count.
- **lengths.csv** contains one row per eligible unordered pair outside the selection set. Neither orientation was used to select links. Endpoint identifiers are omitted. These 2,073 pairs already satisfy discordance and reference eligibility. Exactly one strategy is exposed, so exposed_C determines the direction of subtraction. Lengths are measured in tile pixels. earlier_screen marks the alternative boundary rule. samples identifies demand memberships.
- **demand.csv** contains archived counts by sample, restriction and omitted tile. Unseen excludes both orientations of selection pairs. Only net counts are recalculated. **coverage.csv** records the numbers of observations, ordered keys, unordered keys and tiles after exclusion.

## Scope

The resampling unit is the tile. The script draws 10,000 paired samples within the four regions in the order Khartoum, Paris, Shanghai and Las Vegas, using lexicographic tile order, PCG64 and seed 2026110701. Tiles contributing no eligible observations remain in the sampling frame. Bounds are percentile intervals with no adjustment for multiple comparisons. Tile-weighted percentages are descriptive and use only contributing tiles.

These inputs support statistical verification. The package cannot independently verify raw map geometry, exclusions before aggregation or node reuse. It does not train the extraction model, repeat selection, reconstruct all graphs, reproduce the optimization controls in S7 or provide the original paths. Figures 1–4 illustrate the selection rule and individual cases and cannot be redrawn from these summaries. Data provenance and reconstruction details are in Sections S4–S8 of the supplement.
