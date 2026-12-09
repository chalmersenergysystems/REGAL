# REGAL

A model of the Swedish (residential) low-voltage power grid estimated using public datasets. The model first dimensions
the grid based on historical demand and randomly sampled 15-minute full-year electricity demand profiles for houses and
apartments, then adds demand profiles for electric vehicle charging from a user-selected charging scenario, common-area loads in
apartment buildings and rooftop solar PV production, and finally calculates resulting thermal, current and voltage violations for cables and transformers.

## Initial setup

To minimize run times, the model requires precalculated aggregations of random combinations of household, EV charging and PV production profiles. Choose one of the following two options, depending on whether you intend to run the full set of EV charging scenarios (Logged, Toymodel) or just the Logged scenario. Input data files are read from the `data` folder in the repository root. PV production profiles are read per region from `pv_profiles_<region>.csv`.

```julia
setup("full")    # To create data for the full set of scenarios
setup("minimal") # Only creates data for the Logged scenario
```

Also, to speed up repeated runs, the setup function will also combine open GIS data from multiple sources and save a single dataframe of geodata (`geodata_DESO.csv`).
The model reads cell geodata from `geodata_DESO_roofs_new_cars.csv`, which extends this file with the columns `apt_buildings` (number of apartment buildings) and `avg_roof_area` (average apartment-building roof area, m²) per cell.

The normalized common-area load profile (lighting, ventilation and elevators in apartment buildings) is generated with

```julia
REGALpublic.export_common_area_shape("data/common_area_profile_normalized.csv")
```

## Running: arguments and defaults

Here is the full set of arguments, along with their default values (if omitted).

```julia
df, dfs, dfgeo, dd, hh = runmodel(selectcells="city", profilename="Logged", shareEV=1, sharePV_HH=1, sharePV_AP=1; runs=1, iterations_per_cell=100, save=true, seed=0, batchname="", cellids=Int[])
```

The outputs: `df` is a DataFrame with one row per 1x1 km cell and one column for each variable. Run `names(df)`
to see a list of column names. The next DataFrame `dfs` will contain a summary of all runs, with one run per row.
The third DataFrame `dfgeo` contains cell-level geodata and transformed DeSO-level statistics.
The outputs `dd` and `hh` are daily and hourly matrices of violations, with
days of the year or hours of the day in rows and different types of violations in columns, in this order:
`[voltage_low, voltage_high, transformer, cable, any]`. More specifically, the matrices contain total violations per type
(in a 15-minute period) over a full year over all 1 km cells, averaged over the random profile combinations evaluated in each cell.
In other words, the sum of violations in all time steps divided by `iterations_per_cell`.
Besides grid dimensions and violations, `df` also contains the maximum voltage, annual residential, common-area and PV energy,
and the number of PV installations, PV sites and EVs per cell.

With `vv = df[:, [:viol_voltagelow, :viol_voltagehigh, :viol_transformer, :viol_cable, :viol_any]] |> Matrix`,
`sum(vv, dims=1) == sum(dd, dims=1) == sum(hh, dims=1)`. To get the probability of a violation in a 15-minute period, divide
`sum(vv, dims=1)` by the number of 15-minute periods in a year (35040).

| Argument | Valid values | Comment |
| --- | --- | --- |
| selectcells | "all", "rural", "urban", "city", "cells" | population density ranges (respectively) 0-Inf, 0-200, 200-1000, 1000-Inf; "cells" runs only the cells listed in `cellids` |
| profilename | "Logged", "Toymodel" | EV charging scenario; "Toymodel" uses separate EV charging profiles for each price area (SE1-SE4) |
| shareEV | 0.0 - 1.0 | EV market share of all cars |
| sharePV_HH | 0.0 - 1.0, or a Dict | share of houses with rooftop PV; a Dict maps municipality names to shares (municipalities not in the Dict get 0.14) |
| sharePV_AP | 0.0 - 1.0, or a Dict | share of usable apartment-building roof area with PV; a Dict maps municipality names to shares (municipalities not in the Dict get 0.02) |
| runs= | 1 - ?? | number of runs in batch |
| iterations_per_cell= | integer | number of random profile combinations evaluated per cell |
| seed= | integer | random seed (0 picks a random seed, which is printed so the run can be reproduced) |
| cellids= | vector of cell IDs | used with `selectcells="cells"` |
| save= | true, false | whether to save each run to disk: a CSV table of cell results and a `.mat` file with the daily and hourly violation matrices |
| batchname= | any quoted string | placed in the filename to identify separate batch runs so they can be reloaded |

## Examples

Keyword arguments (`save`, `runs` and `batchname`) must be named explicitly but can appear in any order, or not at all.
Other (ordinary) arguments also have default values so they are also optional, but can only omitted in sequence from right to left.

```julia
df, dfs, dfgeo, dd, hh = runmodel("city", "Logged", 1.0, 0.0, 0.0, save=false); # single run with EVs and no PV
df, dfs, dfgeo, dd, hh = runmodel("urban", "Toymodel", 1.0, 0.5, 0.2, save=true, seed=1234); # reproducible single run with EVs and PV
df, dfs, dfgeo, dd, hh = runmodel("all", "Logged", 1.0, Dict("<municipality name>" => 0.2), Dict("<municipality name>" => 0.05), runs=10, batchname="test1"); # batch of 10 runs, PV shares per municipality
```

## Reloading saved runs

Runs are saved to the Julia work folder (run `pwd()` to print the current working directory) with file names
`Gridmodelrun <batchname> <selectcells>_<profilename> <seed> table.csv` and `... timeviolations.mat`.
Batch runs also save `Gridmodelsummary ...` and `Gridmodelmeancells ...` tables. The helper functions `readrun` and
`readbatch` have not yet been updated to this naming, so load the files directly:

```julia
using CSV, MAT
df = CSV.read("Gridmodelrun city_Logged 1234 table.csv", DataFrame)
vars = matread("Gridmodelrun city_Logged 1234 timeviolations.mat")
dd, hh = vars["dayviolations"], vars["hourviolations"]
```

To get the input DataFrame `dfgeo`, run `readgeodata(selectcells)` with `selectcells` one of "city", "urban", "rural" or "all" as above.

```julia
dfgeo = readgeodata("city")
```

## Plotting

Some examples below. Copy to a file and save as "gridcharts.jl", then run `include("gridcharts.jl")`.

```julia
using REGALpublic, Plots, Dates

plotly()

function plotdays(dayviolations; attr...)
    violmat = daymatrix(dayviolations[:,5])
    heatmap(violmat; yflip=true, yticks=1:31, xticks=1:12, color=:viridis, attr...)
end

function plothours(hourviolations; attr...)
    bar(hourviolations[:,5]; attr...)
end

function plotcellviolations(df; attr...)
    viols = df[:, [:viol_voltagelow, :viol_voltagehigh, :viol_transformer, :viol_cable, :viol_any]] |> Matrix
    plot(sort(viols, dims=1); legend=:outertopright, size=(1200,600), tickfont=16, legendfont=16, linewidth=3,
            labels=["voltagelow" "voltagehigh" "transformer" "cable" "all"], attr...)
end

function histvoltage(df; attr...)
    histogram(df[:, :minVoltage]; attr...)
end
```
