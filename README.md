# REGAL

A model of the Swedish (residential) low-voltage power grid estimated using public datasets. The model first dimensions
the grid based on historical demand and randomly sampled 15-minute full-year electricity demand profiles for houses and
apartments, then adds demand profiles for electric vehicle charging from a user-selected charging scenario,
and finally calculates resulting thermal, current and voltage violations for cables and transformers.

## Initial setup

To minimize run times, the model requires precalculated coincidence matrices based on random combinations of EV charging and household demand profiles. Choose one of the following two options, depending on whether you intend to run the full set of EV charging scenarios (Logged, Toymodel) or just the Logged scenario. Input data files are read from the `data` folder in the repository root.

```julia
setup("full")    # To create data for the full set of scenarios
setup("minimal") # Only creates data for the Logged scenario
```

Also, to speed up repeated runs, the setup function will also combine open GIS data from multiple sources and save a single dataframe of geodata used in the model.

## Running: arguments and defaults

Here is the full set of arguments, along with their default values (if omitted).

```julia
df, dfs, dfgeo, dd, hh = runmodel(selectcells="city", coincidence="", shareEV=1; runs=1, iterations_per_cell=100, save=true, seed=0, batchname="", cellids=Int[])
```

The outputs: `df` is a DataFrame with one row per 1x1 km cell and one column for each variable. Run `names(df)`
to see a list of column names. The next DataFrame `dfs` will contain a summary of all runs, with one run per row.
The third DataFrame `dfgeo` contains cell-level geodata and transformed DeSO-level statistics.
The outputs `dd` and `hh` are daily and hourly matrices of violations, with
days of the year or hours of the day in rows and different types of violations in columns, in this order:
`[voltage_low, voltage_high, transformer, cable, any]`. More specifically, the matrices contain total violations per type
(in a 15-minute period) over a full year over all 1 km cells, averaged over the random profile combinations evaluated in each cell.
In other words, the sum of violations in all time steps divided by `iterations_per_cell`.

| Argument | Valid values | Comment |
| --- | --- | --- |
| selectcells | "all", "rural", "urban", "city", "cells" | population density ranges (respectively) 0-Inf, 0-200, 200-1000, 1000-Inf; "cells" runs only the cells listed in `cellids` |
| coincidence | "Logged", "Toymodel" | EV charging scenario; "Toymodel" runs each price area (SE1-SE4) separately. Always specify a scenario: the default `""` expects a file that `setup()` does not create |
| shareEV | 0.0 - 1.0 | EV market share of all cars |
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
df, dfs, dfgeo, dd, hh = runmodel("city", "Logged", 1.0, save=false); # single run (runs=1 and batchname="")
df, dfs, dfgeo, dd, hh = runmodel("urban", "Toymodel", 1.0, save=true, seed=1234); # reproducible single run, price areas run separately
df, dfs, dfgeo, dd, hh = runmodel("all", "Logged", 1.0, save=true, runs=10, batchname="test1"); # batch of 10 runs
```

## Reloading saved runs

Runs are saved to the Julia work folder (run `pwd()` to print the current working directory) with file names
`Gridmodelrun <batchname> <selectcells>_<coincidence> <seed> table.csv` and `... timeviolations.mat`.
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
