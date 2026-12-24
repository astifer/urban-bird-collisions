# Interpreting the cloud ceiling axis in a Chicago bird collision study
Reproduction materials for the technical note by Artem Pereverzev.

## Reproduce from the included data

Run in the extracted directory with Python 3.10. The estimates do not require a web connection after dependency installation.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py
```

The pinned versions describe the tested environment. The analysis itself uses numpy, pandas, scipy, statsmodels and threadpoolctl. The optional Chicago archive conversion uses rdata. The optional station file conversion uses Astral. The run replaces the numerical outputs under results. The 500 paired refits take longer than the rest of the analysis. Systems without an IANA time zone database may need tzdata for the raw archive conversion.

**analyze.py** reconstructs the two weather components, checks the reported scale, summarizes posterior draws and fits separate seasonal regressions. **calibration.py** performs the conditional parametric simulation. **verify.py** recalculates the base counts from the individual records with Python's standard library, checks the published summaries, and refits the main spring model by independently programming the NB2 log likelihood and gradient. It uses a finite-difference Hessian and yearly scores to verify six point estimates and intervals. The second implementation shares the input data, scientific assumptions and optimizer family with the first.

## Rebuild the three Chicago inputs from the published archive

The data source is Van Doren, Willard, Hennen, Horton, Stuber, Sheldon, Sivakumar, Wang, Farnsworth and Winger (2021), [Mendeley Data v1](https://doi.org/10.17632/mjvt3yxdkv.1), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The files here are derived selections. Changes include recovering the scale, choosing report windows, aggregating window sections, selecting posterior samples, transforming variables and calculating new estimates. The paper and the original figures are not redistributed.

After downloading the original data.tar.gz (about 7 GB), allow at least 3 GB of additional temporary space. These commands check the file digest, extract the required members into a temporary directory, replace the supplied data files, and rerun the calculations.

```sh
python refresh.py /path/to/data.tar.gz
python run.py
```

If extracted files already exist, use `python reconstruct.py /path/to/data/final_analysis` followed by `python run.py`. The conversion reads only the original RDS layouts in version 1. It uses R attributes through rdata for the data frames and a layout-specific reader for two large serialized MCMC arrays. The script skips the large replicated outcome and intensity arrays, verifies iteration and modal-scale counts and retains four paired coefficients. Package versions, compression headers and numerical libraries can affect checksums. The checks in verify.py should be used for cross-platform comparison.

| Original download | SHA-256 |
|---|---|
| data.tar.gz | e92510f0bcbc7ffe140eadbc2561531d1efcd285b89987ac923582c2b5b163d8 |
| code.tar.gz | 6e47011dc56fa6f4fa87fdc20deb0a5dadef39989d742dc49135689592351913 |

### Direct verification in R

Run from data/final_analysis in the original archive. This check does not require our Python reader.

```r
d <- readRDS("cached_analyses/data.df.sp_11Apr2021.rds")
back <- function(z) as.numeric(z) * attr(z, "scaled:scale") + attr(z, "scaled:center")
idx <- d$window_number == 1
a <- back(d$count_cloud_linear)[idx]
year <- round(back(d$count_year_linear)[idx])
day <- round(back(d$count_date_linear)[idx])
stopifnot(length(a) == 1405, sum(a > 10000) == 602,
          sum(abs(a - 22000) < 1e-6) == 411,
          abs(a[year == 2018 & day == 118] - 11533.5) < 1e-6)
w <- readLines("weather/isd/direct/725340-14819-2018")
time <- substr(w, 16, 27)
v <- as.numeric(substr(w[time >= "201804280406" & time < "201804280725"], 71, 75))
print(v)
mean(v[v != 99999])
```

For a high-memory R check of the spring coefficient in Table S1, load the full posterior in the same directory.

```r
fit <- readRDS("cached_analyses/BLISS_spr_9Apr2021.rds")
p <- fit$selected_model_results
keep <- as.vector(p$scale.local) == fit$selected_scales_local &
        as.vector(p$scale.timing.migration) == fit$selected_scales_timing_migration &
        as.vector(p$scale.timing.weather) == fit$selected_scales_timing_weather
stopifnot(sum(keep) == 22222)
quantile(exp(as.vector(p$alpha.cloud.light)[keep]), c(.025,.5,.975))
```

The R snippets are optional reading aids. The verified rerun used Python. No new JAGS chains were run.

## Seven-station comparison (Table 3)

Run `python stations.py` to regenerate [results/stations.csv](results/stations.csv) from the supplied inputs. No download is needed. For each station the analysis gives one equal weight to each eligible spring night. Within a night it weights the selected reports equally. The code mean is the sum of valid codes divided by their count, and U is the fraction coded 22000. The table shows 100 times the squared Pearson correlation of those two variables. Scaling the mean by 1,000 leaves the correlation unchanged. The last column counts nights containing 22000 among nights with a mean strictly greater than 10,000. The cutoff is applied before rounding. The verification script checks the same statistic by fitting a regression with an intercept and comparing residual and total sums of squares.

The samples retain their original date and weather filters. The shared reporting convention, overlapping dates and nearby locations preclude treating the rows as independent replications. This comparison does not fit a model of collisions.

| Stations | Selection and provenance |
|---|---|
| Midway (MDW) | The 1,405 Chicago spring dates and the adjusted report windows in the main analysis. The script reads the individual valid codes in the included Midway file. |
| O’Hare (ORD) | Same morning dates as Midway. Regular FM-15 reports, excluding code 99999. The comparison uses sunset and sunrise at Midway (41.786, −87.752) as in the original station substitution. |
| Pearson (CYYZ) and Billy Bishop (CYTZ) | March–June dates with positive FLAP Canada counts and available night wind speed and direction in [Dakin (2023), version 1](https://doi.org/10.6084/m9.figshare.14226167.v1), file 39380543. Toronto solar coordinates (43.74, −79.37). Hourly FM-15, AUTO or SY-MT records containing METAR text, first record per timestamp. Require two or more valid ceiling reports and at least one valid visibility observation. Quality flags 1 and 5 are accepted. |
| LaGuardia (LGA), John F. Kennedy (JFK) and Newark Liberty (EWR) | All 91 mornings from 2 March through 31 May in each of 2022–2024, regardless of collision reports. Routine and special reports (FM-15 and FM-16) with quality flags 1 or 5. Solar coordinates are the median reported coordinates of each station. |

For the six additional stations the window spans 0.33 (inclusive) to 0.66 (exclusive) of elapsed time from sunset to sunrise, computed with Astral 3.2 and the local time zone. Midway uses the archive reconstruction described above. Code 99999 is missing everywhere. [data/station_nights.csv](data/station_nights.csv) contains only the morning date, station, report count, sum of codes and count of unlimited reports. The raw weather data come from [NOAA Global Hourly](https://registry.opendata.aws/noaa-isd/) and [NOAA annual station files](https://www.ncei.noaa.gov/pub/data/noaa/).

For an optional raw rebuild, place the 51 files listed in [data/station_sources.csv](data/station_sources.csv) in one directory under the names in the file column, or use the indicated subfolders. The manifest records URLs and SHA-256 digests for all 50 station-year files and the Toronto date source. The conversion checks every digest before replacing the six-station input. The original Chicago inputs are handled separately above.

```sh
python station_inputs.py /path/to/station_files
python stations.py
python verify.py
```

## Input and output guide

* **data/nights.csv** contains one morning per row. All 20 window records were required to agree on the night-level covariates. The count y is the sum across sections. The response is the number of fatalities found. The year and ordinal day refer to the morning. The light and cloud columns are the archived standardized predictors. lit_fraction and archive_m invert their original R attributes. For spring, centre = 10341.297087 and scale = 8712.922879 for the ceiling variable. The variables year_z, day_z, moon, u, v, mig and local are the archived standardized predictors. The last four are zonal wind, meridional wind, regional migration and local migration. vis is the archived three-level visibility category.
* **data/reports.csv.gz** contains a buffered extract of nonmissing Midway records from the 2000–2020 station files. The buffer includes reports with either phase between 0.24 and 0.75. It is wider than the analysis interval. UTC is YYYYMMDDhhmm. Codes and quality flags are in columns code and qc. The few_sct flag identifies FEW or SCT followed by three digits before RMK. It is descriptive and is not used for the regressions. The raw observation on 28 April 2018 at 05:53 UTC contains SCT080.
* **data/draws.csv.gz** contains iteration-linked coefficients on the standardized scale for selected draws. The modal index triplets (local, migration time, weather time) are (3, 2, 2) for spring and (2, 2, 2) for autumn. The published code conditions its displayed results on these scales.
* **results/reconciliation.csv**, **clock_discrepancies.csv** and **audit.csv** document the raw means, counts and alternative report sets. The difference check uses a 0.000001 m numerical tolerance. The daylight-saving sensitivity uses the change in local UTC offset from midnight to 16:00 on each endpoint date. phase uses unshifted solar times and phase_adj includes that offset change. An exact match of means does not prove unique report membership.
* **results/original.csv** includes posterior medians and central credible intervals. In **contrasts.csv**, posterior denotes inference from the paired archived draws. The remaining rows use negative binomial maximum likelihood with 95% confidence intervals. L05 and L95 are the seasonal light quantiles. For 4v1, the differences in F and U are 3 and 0. For Uv1 they are −1 and 1. interaction divides the ratio at L95 by the ratio at L05. The coded fit uses the archived standardized code. The split fit gives each component an independent coefficient. The finite subset has measured ceilings throughout. For the log model, sum log2(height in km) over measured ceilings and divide by all reports. The data contain no zero measured heights.
* Additional analyses include regular reports (FM-15), quality codes 1 and 5, dropping individual years, and exploratory fractions in bands up to 500 m, above 500 to 1,500 m (reference), above 1,500 to 3,000 m, above 3,000 m and unlimited. The apparent concentration around the reference band is sensitive to restricting the sample to at least 90% light or to high visibility. These were post hoc comparisons. No threshold is claimed.
* **results/restrictions.csv** gives clustered Wald F tests. The light row tests bU = 22 bF for the light product terms. The joint row tests the same relationship for the main term and the products with light, migration and moon. The reference distribution has 20 denominator degrees of freedom for 21 years. The standard errors use a cluster-size correction G/(G−1) times (N−1)/(N−K), including the dispersion parameter in K. The model uses linear year, day and squared day, both migration variables, light, wind components, moon, visibility indicators, ceiling terms and the published interactions. See design() for the exact matrix.
* **results/leave_year_out.csv** reports yearly mean negative log probabilities and absolute error. Scores are averaged equally over years. Scaling is retained from the archive. Linear reparameterization leaves the fitted predictor unchanged with the full lower-order terms. Weather and migration windows were fixed from the published study, so these are conditional comparisons.
* **results/calibration.csv** contains the four two-sided p-values in each replication (row 0 is observed). The generating distribution has variance equal to mean plus alpha times mean squared. The seed is 417003. In the tested environment 362/500 runs met the three significance criteria. The Monte Carlo standard error is about 0.020 for the estimated fraction. A few classifications can change with numerical tolerances.

## Trace to the published material

[Original paper and SI](https://doi.org/10.1073/pnas.2101666118), Tables S1 and S2 and Fig. S3I. For [NOAA ISD](https://www.ncei.noaa.gov/pub/data/noaa/ISH-DVD2012/ish-format-document.pdf#page=8), see p. 8. In the archive, weather/isd/isd_fwf_columns.csv identifies 99999 as missing. The analysis R Markdown reads the weather records and aggregates them around lines 507–615, with the mean at 598. See lines 1329–1355 for the scale filter. The plotting R Markdown builds the grid around lines 231–294 and uses the ceiling variable around lines 922 and 992–997. The supplement calls that plot at line 405. The archived filenames are collisions_analysis_archive.Rmd, collisions_paper_archive.Rmd and collisions_paper_supplement_archive.Rmd. The solar implementation follows the astronomical equations used in [maptools 1.1-1](https://cran.r-project.org/src/contrib/Archive/maptools/maptools_1.1-1.tar.gz), using zenith 90.833 degrees, two evaluations of the solar position and the supplied station coordinates. This is a reconstruction of the analysis, not a statement about the authors' exact package version.

## Rebuild the PDF

Edit [article.tex](article.tex). The accompanying [paper.sty](paper.sty) comes from the format-research-paper template. Use a full TeX Live distribution with XeLaTeX, Tempora and STIX Two Text. The tested version is TeX Live 2025. The build uses only the Python standard library, XeLaTeX and the local files.

```sh
python3 build.py
```

The build derives the five tables and two vector plots from the CSV files through `exhibits.py`, runs XeLaTeX twice with shell escapes disabled, checks the log and writes `Chicago-ceiling-note.pdf` and `Chicago-ceiling-reproduction.zip` here. The ZIP contains the editable manuscript, style, code, derived data, numerical results and SHA-256 checksums. To check a fresh extraction on macOS, run `shasum -a 256 -c SHA256SUMS` before rebuilding. A numerical rerun can change file hashes across platforms.

For a manual build, run `latexmk article.tex` using the supplied `latexmkrc`. Alternatively, from the included `numbers.tex`, run the following command twice.

```sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error article.tex
```

The manual output is `article.pdf`. Regenerate `numbers.tex` after changing any analysis output. Review the discussion and all numbers in the prose separately. The Python analysis and the manuscript build run independently.

OpenAI Codex assisted with processing, statistical checks, figures and drafting. This is an independent technical note and has not been peer reviewed.
