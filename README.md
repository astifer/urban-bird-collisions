# Interpreting the cloud ceiling axis in a Chicago bird collision study

**Artem Pereverzev** · Independent technical note · Draft, not peer reviewed

[Read the note (PDF)](paper/Chicago-ceiling-note.pdf) · [LaTeX source](paper/article.tex) · [Reproduction guide](paper/README.md) · [Results](paper/results/) · [Citation](CITATION.cff)

During the middle third of the night of 27–28 April 2018, Chicago Midway reported two measured ceilings, both at 1,067 metres. Why was the value in the collision model [11,533.5](paper/results/reconciliation.csv)? Two other reports recorded an unlimited ceiling, which the weather archive encodes as `22000`. The analysis averaged all four valid codes.

This note examines the horizontal axis of Figure S3I in [Van Doren et al. (2021)](https://doi.org/10.1073/pnas.2101666118). It reconstructs the predictor for 3,193 nights and examines what changes when measured heights and the proportion of unlimited reports enter the model separately.

## Findings

- **Reading the axis.** Of 602 spring nights with a mean above 10,000, [601 included an unlimited report](paper/results/audit.csv). The upper end of the axis cannot be read as a continuous range of measured heights.
- **Collisions and lighting.** At full lighting, the spring model with separate terms estimated [21% fewer fatalities at 4 km than at 1 km](paper/results/contrasts.csv) when every report gave a measured ceiling. The estimate depended on the height scale. Evidence that lighting modified this association was inconclusive.
- **Prediction.** Separating the terms gave [little change in predictive performance](paper/results/leave_year_out.csv) when each year was held out in turn. These comparisons used observed weather.

The [seven-station comparison](paper/results/stations.csv) examines the weather codes in Chicago, Toronto and New York. Only the Chicago analysis models bird fatalities, at one building. The estimates describe associations and cannot establish how many collisions an intervention would prevent.

## Reproduce the analysis

Run the commands from the repository root. The analysis uses Python 3.10 and the [included data](paper/data/). It runs offline after installation.

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
make check
```

| Command | What it does | Requires XeLaTeX |
| --- | --- | --- |
| `make check` | Checks the saved results, reconstructs the nightly means and independently verifies the main spring estimates. | No |
| `make analysis` | Refits the models, runs 500 simulations, replaces the CSV files in `paper/results/` and checks the results. | No |
| `make paper` | Builds the PDF and a standalone reproduction ZIP from the saved tables. | Yes |
| `make reproduce` | Runs the full analysis and then builds both files. | Yes |

For the PDF, use a full TeX Live installation with XeLaTeX, Tempora and STIX Two Text. The build writes `paper/Chicago-ceiling-note.pdf` and `paper/Chicago-ceiling-reproduction.zip`. The ZIP includes the analysis, data, results, manuscript source and SHA-256 checksums.

Without Make, run `python paper/verify.py`, `python paper/run.py` or `python paper/build.py` for the first three tasks, respectively. The [reproduction guide](paper/README.md) also explains how to reconstruct the inputs from the original archives.

## Sources and attribution

- [Van Doren et al. (2021), Mendeley Data, version 1](https://doi.org/10.17632/mjvt3yxdkv.1) provides the Chicago data and archived posterior draws under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [methods](paper/README.md#rebuild-the-three-chicago-inputs-from-the-published-archive) describe how the records were selected, transformed and aggregated.
- [NOAA Integrated Surface Data](https://www.ncei.noaa.gov/pub/data/noaa/ISH-DVD2012/ish-format-document.pdf#page=8) defines the ceiling codes. The [station file manifest](paper/data/station_sources.csv) lists the source URLs and checksums.
- The Toronto dates come from [Dakin (2023), version 1](https://doi.org/10.6084/m9.figshare.14226167.v1), using records from FLAP Canada. See the [station selection rules](paper/README.md#seven-station-comparison-table-3).

OpenAI Codex assisted with data processing, statistical checks, figures and drafting.
