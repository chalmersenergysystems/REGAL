module REGALpublic

using ProgressMeter, TimerOutputs, CSV, MAT, Combinatorics

export runmodel, readrun, readbatch, daymatrix, DataFrame

include("dataconversion.jl")
include("manors_profiles.jl")
include("inputdata.jl")
include("networkmodel.jl")


# gridarea ("SE1" ... "SE4") restricts the run to the cells of one price area; with house profiles per price area and
# gridarea="", each cell uses the profiles of its own area. buildingpoolname: the (area-independent) building pool file
# made by `save_building_pool` (default: apartments filtered to ~5% electrically heated, logged EVs with grid-side
# charging energy).
function runmodel(selectcells="city", profilename="Logged", shareEV=1, sharePV_HH=1, sharePV_AP=1;
                runs=1, iterations_per_cell=100, save=true, seed=0, batchname="", cellids=Int[],
                gridarea="", buildingpoolname="building_pool")

    datasets = readdatasets(selectcells, profilename, cellids; gridarea, buildingpoolname)
    (; dfgeo) = datasets
    selectcells = datasets.selectcells      # includes the price area if gridarea is given (for output file names)

    # If sharePV_HH or sharePV_AP are Dicts, map them to vectors based on the municipality of each cell
    if sharePV_HH isa AbstractDict
        sharePV_HH = [min(get(sharePV_HH, m, 0.14), 1.0) for m in dfgeo.munic]
    end
    if sharePV_AP isa AbstractDict
        sharePV_AP = [min(get(sharePV_AP, m, 0.02), 1.0) for m in dfgeo.munic]
    end

    seed = (seed > 0) ? seed : rand(1:999999)
    println("\nRandom seed to reproduce this run (or batch): $seed\n")
    batchname = isempty(batchname) ? "" : "$batchname "

    if runs > 1
        avgbatchviolations_days, avgbatchviolations_hours = zeros(Float64, 365, 5), zeros(Float64, 24, 5)
        ncells = size(dfgeo, 1)
        dfs = summarize()
        dft = DataFrame(zeros(Float32, ncells, 9), names(dfs))
        dft.min_minVoltage .= Inf
        columns = names(dfs)[3:end]
        Random.seed!(seed)
        seeds = rand(1:999999, runs)

        local df
        for i = 1:runs
            println("Run $i/$runs:")
            df, dayviols, hourviols = singlerun(datasets, shareEV, sharePV_HH, sharePV_AP; iterations_per_cell, save, seed=seeds[i], batchname)
            avgbatchviolations_days .+= dayviols
            avgbatchviolations_hours .+= hourviols
            dfs = [dfs; summarize(df, seeds[i])]
            dft[:, 3:end] .+= df[:, columns]
            dft.min_minVoltage .= min.(dft.min_minVoltage, df.minVoltage)
            println()
        end
        avgbatchviolations_days ./= runs
        avgbatchviolations_hours ./= runs
        dft[:, 3:end] ./= runs

        if save
            CSV.write("Gridmodelsummary $batchname$(selectcells)_$profilename $seed table.csv", dfs)
            CSV.write("Gridmodelmeancells $batchname$(selectcells)_$profilename $seed table.csv", dft)
        end

        return dft, dfs, dfgeo, avgbatchviolations_days, avgbatchviolations_hours
    else
        df, dayviols, hourviols = singlerun(datasets, shareEV, sharePV_HH, sharePV_AP; iterations_per_cell, save, seed, batchname)
        return df, summarize(df, seed), dfgeo, dayviols, hourviols
    end
end

function summarize(df=nothing, seed=0)
    columns = [:minVoltage, :maxVoltage, :max_deltaPower, :viol_voltagelow, :viol_voltagehigh, :viol_transformer, :viol_cable, :viol_any]
    if df === nothing
        df1 = DataFrame(min_minVoltage=Float32[], max_maxVoltage=Float32[], max_maxPower=Float32[])
        df2 = DataFrame(zeros(Float32, 0, 8), columns)
    else
        populated = (df.Pop_density .> 0)
        df1 = DataFrame(min_minVoltage=minimum(df.minVoltage[populated]), max_maxVoltage=maximum(df.maxVoltage[populated]), max_maxPower=maximum(df.max_deltaPower[populated]))
        df2 = DataFrame(mean(Matrix(df[populated, columns]), dims=1), columns)
    end
    return [df1 df2]
end

function singlerun(datasets, shareEV, sharePV_HH, sharePV_AP; iterations_per_cell, save, seed, batchname)
    (; dfgeo) = datasets
    params = getparams(2, 3)

    resultnames = [:Pop_density, :Pop_type, :nBranches, :CustomersCalc, :CustomersInitial, :CustomersPerKm,
                    :CustomersPerTransformer, :NumberOfTransformers, :TrCap, :AVGEnergy, :LLVMax,
                    :maxZearth, :Cable1, :Cable2, :Cable3, :Cable4, :Cable5, :nCab1, :nCab2, :nCab3, :nCab4, :nCab5,
                    :TransformerDemand, :meanCableDemand, :minVoltage, :maxVoltage, :max_deltaPower, :annual_common_load, :annual_residential_load, :annual_EV_load, :annual_PV_production, :tot_PV_installations, :PV_sites, :total_EVs, :total_houses, :total_apts,
                    :viol_voltagelow, :viol_voltagehigh, :viol_transformer, :viol_cable, :viol_any, iterationnames..., :area_factor, :area_factor_apt]
    if params.area_factor_levels > 0                # fixed area-factor levels: per-level statistics as extra columns
        nlev = length(params.af_level_weights)
        iterations_per_cell % nlev == 0 || error("fixed area-factor levels: iterations_per_cell ($iterations_per_cell) must be a multiple of the number of levels ($nlev)")
        append!(resultnames, levelnames(nlev))
        println("Area factor at $nlev fixed levels, $(iterations_per_cell ÷ nlev) years each: weights ",
                round.(params.af_level_weights, digits=5), ", house factors ", round.(params.af_level_house, digits=4),
                ", apartment factors ", round.(params.af_level_apt, digits=4))
    end

    nresults = length(resultnames)
    ncells = size(dfgeo, 1)
    results = zeros(Float32, nresults, ncells)

    p = 5
    cablevars = (; cable_R=zeros(p), cable_X=zeros(p), nCables=zeros(Int, p), ixCable=zeros(Int, p), Cable=zeros(Int, p), Z_earth=zeros(p+1))
    # number of precomputed combinations per aggregate: taken from the files (all must have at least ncombos)
    houseEV0 = first(values(datasets.houseprofiles)).EV0
    len_t = size(houseEV0, 1)
    ncombos = minimum([size(houseEV0, 3); [size(pv, 3) for pv in datasets.profilesPV]])
    # violating steps per day of year / hour of day: Float64 so that years can be weighted (fixed area-factor levels)
    preallocated_arrays = (; violations_days=zeros(365, p),
        violations_hours=zeros(24, p), totalviolations_days=zeros(365, p), totalviolations_hours=zeros(24, p),
        cablevars, buildingload=zeros(Float32, len_t, p+1, ncombos),      # aggregated buildings per segment (+1 for remaining customers at transformer)
        buildingload_noEV=zeros(Float32, len_t, p+1, ncombos),           # apartment-only part (incl. common areas) of the same buildings
        buildingcommon=zeros(p+1, ncombos),                              # annual common-area energy of each building combination [kWh]
        rindex=zeros(Int32, p+1, iterations_per_cell, 5),                # per-cell combination indexes (segment, iteration, HH_EV0/HH_EV1/HH_EV2/buildings/PV)
        nsmall=zeros(Int32, p+1, iterations_per_cell, 3),                # number of individually drawn houses (segment, iteration, class)
        unitidx=zeros(Int32, MAX_HOUSES_DRAWN, p+1, iterations_per_cell, 3),   # which individual houses
        iterstats=zeros(iterations_per_cell, 14))                      # per-iteration statistics (see summarize_iterations!)
    threaded_preallocated = [deepcopy(preallocated_arrays) for i=1:Threads.nthreads()+1]

    println("Iterating over $ncells cells, with $iterations_per_cell random combinations of aggregated profiles per cell.")
    progressbar = Progress(ncells, 1)
    @time Threads.@threads for cell in 1:ncells
        thr = Threads.threadid()
        preallocated = (; threaded_preallocated[thr]..., ncombos, seed)     # seed for the per-cell random draws
        cell_sharePV_HH = sharePV_HH isa AbstractVector ? sharePV_HH[cell] : sharePV_HH
        cell_sharePV_AP = sharePV_AP isa AbstractVector ? sharePV_AP[cell] : sharePV_AP
        results[:, cell] = networkmodel!(cell, shareEV, cell_sharePV_HH, cell_sharePV_AP, iterations_per_cell, preallocated, datasets, params)
        preallocated.totalviolations_days .+= preallocated.violations_days
        preallocated.totalviolations_hours .+= preallocated.violations_hours
        next!(progressbar)
    end

    viol_days = sum(p.totalviolations_days for p in threaded_preallocated)
    viol_hours = sum(p.totalviolations_hours for p in threaded_preallocated)

    df = DataFrame(results', resultnames)
    intcolumns = [1:5; 7:9; 13:22]
    df[!, intcolumns] .= Int.(df[!, intcolumns])
    df.cellid = dfgeo.cellid            # exact cell id (Float32 results cannot hold 13-digit ids), for postprocessing
    avgviolations_days, avgviolations_hours = viol_days/iterations_per_cell, viol_hours/iterations_per_cell

    if save
        (; selectcells, profilename) = datasets
        savefiles("$batchname$(selectcells)_$profilename $seed", df, avgviolations_days, avgviolations_hours)
    end

    return df, avgviolations_days, avgviolations_hours
end

function savefiles(selectcells, df, dayviolations, hourviolations)
    profilename = "$selectcells"
    CSV.write("Gridmodelrun $profilename table.csv", df)
    matopen("Gridmodelrun $profilename timeviolations.mat", "w"; compress=true) do file
        write(file, "dayviolations", dayviolations)
        write(file, "hourviolations", hourviolations)
    end
end

function readrun(selectcells, hh, apt)
    profilename = "$selectcells $(hh)_$apt"
    df = CSV.read("Gridmodelrun $profilename table.csv", DataFrame)
    matopen("Gridmodelrun $profilename timeviolations.mat") do file
        dayviolations = read(file, "dayviolations")
        hourviolations = read(file, "hourviolations")
        return df, dayviolations, hourviolations
    end
end

function readbatch(batchname, selectcells, profilename)
    batchname = isempty(batchname) ? "" : "$batchname "
    runs = 0
    avgbatchviolations_days, avgbatchviolations_hours = zeros(Float64, 366, 5), zeros(Float64, 24, 5)
    for fname in readdir(".")
        if startswith(fname, "Gridmodelrun $batchname$selectcells") && endswith(fname, "timeviolations.mat")
            runs += 1
            matopen(fname) do file
                dayviolations = read(file, "dayviolations")
                hourviolations = read(file, "hourviolations")
                if runs == 1 && size(dayviolations, 1) == 365
                    avgbatchviolations_days = avgbatchviolations_days[1:365, :]
                end
                avgbatchviolations_days .+= dayviolations
                avgbatchviolations_hours .+= hourviolations
            end
        end
    end
    runs == 0 && error("No files with batchname=$batchname and selectcells=$selectcells found.")
    println("Aggregated results from $runs runs.")
    avgbatchviolations_days ./= runs
    avgbatchviolations_hours ./= runs
    dfs = CSV.read("Gridmodelsummary $batchname$(selectcells)_$profilename table.csv", DataFrame)
    dft = CSV.read("Gridmodelmeancells $batchname$(selectcells)_$profilename table.csv", DataFrame)
    return dft, dfs, avgbatchviolations_days, avgbatchviolations_hours
end

function daymatrix(dailyviolations::AbstractVector)
    violmat = zeros(31,12)
    dayofyear = 0
    for m in 1:12
        ndays = daysinmonth(Date(2021,m))
        violmat[1:ndays, m] = dailyviolations[dayofyear+1:dayofyear+ndays]
        dayofyear += ndays
    end
    return violmat
end

end
