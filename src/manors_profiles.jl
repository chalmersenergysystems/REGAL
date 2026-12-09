# Profiles for REGAL: the pool of apartment buildings (from the residential demand and logged EV charging data) and the
# house aggregates (from MANORS output).

"""save_building_pool(; outfile, aptfile, sizes, evrates, nunits, evshift_weeks, seed, elheat_share, elheat_threshold, eta_chargeEV)

Create the pool of apartment buildings from the APTLoadProfile set in `$DATAFOLDER/<aptfile>.h5` and `chargeenergy.csv`
and save it (in W, Float32) to `outfile`. Default `aptfile="residentialdemand_apts"`: all apartment load profiles,
unweighted, in local time with weekdays aligned to the EV profiles.

- `building`: apartment buildings (time × nunits × size class × EV-rate class), each the sum of N different random
  apartment profiles plus round(rate*N) EV profiles: different cars, and with more EVs than cars the cars again with
  other week shifts (see `draw_car_shifts`). Building unit u of a size class has the same
  apartments in every EV-rate class and nested EVs (the cars of a lower rate are a subset of those of a higher rate),
  so more EVs per apartment means the same building with more cars (comparisons across EV shares).
- `building_noEV`: the apartment-only part of each building (same layout as `building`)
- `building_sizes`: number of apartments per size class
- `building_evrate`: effective EVs per apartment after rounding (size × rate)
- metadata on what was drawn (0 = unused padding): `building_apts` (max size × nunits × size class), `building_ev_car`, `building_ev_week`
  (max EVs × nunits × size class; EV-rate class r uses the first round(rate*N) cars)

EV profiles are the logged charging profiles of each car, shifted by a random whole number of weeks in
-evshift_weeks:evshift_weeks (same circular shift as `add_shifted_profiles`), so that repeated cars don't charge
on the same days. Shifting by whole weeks keeps weekdays and daily routines. Set evshift_weeks=0 for no shifting.
The logged charging is measured in the car (energy into the battery) and is divided by `eta_chargeEV` (0.95, as in
MANORS) to get the energy drawn from the grid.

Electrically heated apartments: if `elheat_share` is a number, apartment profiles whose extra winter energy
(`winter_excess_kwh`) exceeds `elheat_threshold` kWh are treated as electrically heated and only a random subset
(seed `seed + 1`) is kept, so that they make up `elheat_share` of the apartments used for buildings (the metered sample
is over-represented; the national heated-area share is ~3% direct electric, ~7% incl. ground-source heat pumps,
Energimyndigheten EN0101_3, 2025). `building_apts` keeps the column numbers of the full APTLoadProfile set. `elheat_share=nothing`
uses all apartments."""
function save_building_pool(; outfile="$DATAFOLDER/building_pool.h5", aptfile="residentialdemand_apts",
            sizes=[4, 6, 9, 12, 18, 25, 35, 50, 75, 100], evrates=[0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75], nunits=100,
            evshift_weeks=3, seed=23, elheat_share=0.05, elheat_threshold=2500, eta_chargeEV=0.95)
    rng = MersenneTwister(seed)

    ap = loadHDF5(aptfile, "APTLoadProfile").APTLoadProfile # kWh per 15 min
    aptcols = collect(1:size(ap, 2))                # columns of APTLoadProfile used for buildings
    if elheat_share !== nothing
        heated = winter_excess_kwh(ap) .> elheat_threshold
        nother = count(.!heated)
        nkeep = min(count(heated), round(Int, elheat_share * nother / (1 - elheat_share)))
        keep = sort(sample(MersenneTwister(seed + 1), findall(heated), nkeep, replace=false))
        aptcols = sort(vcat(findall(.!heated), keep))
        println("Apartments: $(count(heated)) of $(size(ap, 2)) with winter excess > $elheat_threshold kWh, $nkeep kept " *
                "-> $(length(aptcols)) apartments, $(round(100 * nkeep / length(aptcols), digits=1))% electrically heated.")
        ap = ap[:, aptcols]
    end
    ap = Float64.(ap) * 1000 * SLOTS_PER_HOUR    # convert to W

    df = CSV.read("$DATAFOLDER/chargeenergy.csv", DataFrame)    # kWh per 15 min
    ev = Float64.(Matrix(df))
    ev[ev .< 0] .= 0
    ev .*= 1000 * SLOTS_PER_HOUR / eta_chargeEV    # convert to W, and from the battery (logged in the car) to the grid

    ntimes = size.((ap, ev), 1)
    if !allequal(ntimes)
        @warn "Input profiles have different numbers of timesteps (APT, EV) = $ntimes, truncating both to $(minimum(ntimes))."
        nt = minimum(ntimes)
        ap, ev = ap[1:nt, :], ev[1:nt, :]
    end
    nt = size(ap, 1)
    nap, ncars = size(ap, 2), size(ev, 2)

    # EV pool: all week-shifted copies of each car; column of car c with shift w is (c-1)*nshifts + w + evshift_weeks + 1
    evpool = add_shifted_profiles(ev; periods=0, weeks=evshift_weeks)
    nshifts = 2 * evshift_weeks + 1
    evcolumn(car, week) = (car - 1) * nshifts + week + evshift_weeks + 1
    println("Profiles: $nap apartments, $ncars EVs x $nshifts week shifts, $nt timesteps.")

    # buildings: draw all indices sequentially (reproducible), then sum in parallel
    nev_building = [round(Int, rate * N) for N in sizes, rate in evrates]
    maximum(sizes) > nap && error("Largest building ($(maximum(sizes)) apts) exceeds the $nap apartment profiles.")
    maximum(nev_building) > ncars * nshifts &&
        error("Largest building EV count ($(maximum(nev_building))) exceeds the $ncars cars x $nshifts week shifts.")
    maximum(nev_building) > ncars && println("Buildings with more than $ncars EVs reuse cars with another week shift.")
    nsizes, nrates = length(sizes), length(evrates)
    issorted(evrates) || error("evrates must be increasing.")
    units = [(s, u) for s = 1:nsizes for u = 1:nunits]
    apt_draws = [sample(rng, 1:nap, sizes[s], replace=false) for (s, u) in units]
    ev_draws = [draw_car_shifts(rng, nev_building[s, end], ncars, evshift_weeks) for (s, u) in units]   # enough for the highest rate
    car_draws, week_draws = first.(ev_draws), last.(ev_draws)

    building = zeros(Float32, nt, nunits, nsizes, nrates)
    building_noEV = zeros(Float32, nt, nunits, nsizes, nrates)
    building_apts = zeros(Int, maximum(sizes), nunits, nsizes)
    building_ev_car = zeros(Int, max(1, maximum(nev_building)), nunits, nsizes)
    building_ev_week = zeros(Int, size(building_ev_car))
    Threads.@threads for i in eachindex(units)
        s, u = units[i]
        evcols = evcolumn.(car_draws[i], week_draws[i])
        aptload = vec(sum(ap[:, apt_draws[i]], dims=2))
        evload = zeros(nt)
        added = 0
        for r = 1:nrates    # same apartments in every rate class, EVs added cumulatively (nested)
            for k = added+1:nev_building[s, r]
                evload .+= @view evpool[:, evcols[k]]
            end
            added = nev_building[s, r]
            building_noEV[:, u, s, r] .= aptload
            building[:, u, s, r] .= aptload .+ evload
        end
        building_apts[1:sizes[s], u, s] .= aptcols[apt_draws[i]]
        building_ev_car[1:length(evcols), u, s] .= car_draws[i]
        building_ev_week[1:length(evcols), u, s] .= week_draws[i]
    end
    building_evrate = nev_building ./ sizes

    h5open(outfile, "w") do file
        for (name, x) in (("building", building), ("building_noEV", building_noEV))
            file["/$name", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
        end
        file["/building_sizes"] = collect(sizes)
        file["/building_evrate"] = building_evrate
        for (name, x) in (("building_apts", building_apts), ("building_ev_car", building_ev_car), ("building_ev_week", building_ev_week))
            file["/$name", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
        end
    end
    println("Saved $outfile")
    nothing
end

"""draw_car_shifts(rng, k, ncars, evshift_weeks)

`k` EVs for one building as (cars, week shifts), no (car, shift) pair twice: different cars as long as possible
(the first `min(k, ncars)` EVs, so lower EV rates, which use the first EVs, have no repeated car), then the cars again
in a new random order, each with a week shift it does not have yet in this building."""
function draw_car_shifts(rng, k, ncars, evshift_weeks)
    cars, weeks = Int[], Int[]
    used = Set{Tuple{Int, Int}}()
    while length(cars) < k
        for c in sample(rng, 1:ncars, min(ncars, k - length(cars)), replace=false)
            w = rand(rng, [w for w in -evshift_weeks:evshift_weeks if (c, w) ∉ used])
            push!(cars, c); push!(weeks, w); push!(used, (c, w))
        end
    end
    return cars, weeks
end

"""winter_excess_kwh(x)

Extra winter energy of each profile in `x` (kWh per 15 min, time × profiles, one non-leap year from 1 January) [kWh]:
(mean power Dec-Feb - mean power May-Jun and Aug-Sep) x 24 h x 181 days (October-March). July is left out (summer
holidays). Electric space heating gives several MWh, floor heating / towel warmers ~1 MWh, lighting a few hundred kWh."""
function winter_excess_kwh(x)
    days(a, b) = (96 * (a - 1) + 1):(96 * b)
    winter = vcat(days(1, 59), days(335, 365))
    mild = vcat(days(121, 181), days(213, 273))
    pw = vec(mean(x[winter, :], dims=1)) .* SLOTS_PER_HOUR      # kW
    pm = vec(mean(x[mild, :], dims=1)) .* SLOTS_PER_HOUR
    return (pw .- pm) .* (24 * 181)
end

"""Largest group of houses stored as aggregates (the sizes in `profilenumbers` up to this). With 1,000 MANORS houses,
larger groups would mostly repeat the same houses; the largest group in the geodata is ~180 houses per transformer
area. Larger groups in REGAL scale the largest aggregate up, with a warning (see `draw_house_classes!`)."""
const MAX_HOUSE_AGGREGATE = 400

"""save_house_aggregations(houses; outfile, n=100, seed=31)

Aggregate unit house profiles: for each number of houses in `profilenumbers` up to
`MAX_HOUSE_AGGREGATE`, sum n random combinations of that many houses (time × sizes × n, W). `houses` is a NamedTuple of time × houses matrices
(W): `EV1`, `EV2` (total load of houses with 1 and 2 EVs) and `EV1_noEV`, `EV2_noEV` (household-only load of the same
houses). Saves to `outfile`:

- `HH_EV1`, `HH_EV2`: total load (household + EV charging)
- `HH_EV1_noEV`, `HH_EV2_noEV`: household load only, for exactly the same combinations of houses
  (REGAL gives EV charging power factor 1, so it needs the non-EV part separately)
- `HH_EV0`: houses without EV = household-only load of the house + 1 EV units (own combinations)
- `units_EV1`, `units_EV1_noEV`, `units_EV2`, `units_EV2_noEV`: the individual house profiles themselves (time × houses),
  from which REGAL draws houses directly for small groups (see `draw_house_classes!`)

Each class may have its own number of houses (at least `MAX_HOUSE_AGGREGATE`).
The combinations depend only on `seed`, `n` and the numbers of houses, so files for different price areas and cases
(same houses in the same order) get identical `HH_EV0` and household-only aggregates."""
function save_house_aggregations(houses; outfile, n=100, seed=31)
    sizes = filter(<=(MAX_HOUSE_AGGREGATE), getparams(2, 3).profilenumbers)
    rng = MersenneTwister(seed)
    for (a, b) in ((:EV1, :EV1_noEV), (:EV2, :EV2_noEV))
        size(houses[a]) == size(houses[b]) || error("$a and $b have different sizes: $(size(houses[a])), $(size(houses[b])).")
    end
    h5open(outfile, "w") do file
        for (name, total, noEV) in ((:EV0, houses.EV1_noEV, nothing), (:EV1, houses.EV1, houses.EV1_noEV), (:EV2, houses.EV2, houses.EV2_noEV))
            println("profiles HH_$name...")
            nhouses = size(total, 2)
            nhouses >= maximum(sizes) ||
                error("$name has only $nhouses houses; REGAL needs at least $(maximum(sizes)) per class.")
            sample_indexes = [stack(sample(rng, 1:nhouses, agg, replace=false) for _ = 1:n) for agg in sizes]
            @time write_aggregation(file, "HH_$name", total, sample_indexes)    # total load
            noEV === nothing || write_aggregation(file, "HH_$(name)_noEV", noEV, sample_indexes)    # household only, same combinations
        end
        for (name, x) in (("units_EV1", houses.EV1), ("units_EV1_noEV", houses.EV1_noEV), ("units_EV2", houses.EV2), ("units_EV2_noEV", houses.EV2_noEV))
            x = Float32.(x)    # individual houses, for drawing small groups directly
            file["/$name", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
        end
    end
    println("Saved $outfile")
    nothing
end

"""save_manors_house_aggregations(aggregatesdir, case, area; outfile, manorsseed=18, n=100, seed=31)

House aggregates (see `save_house_aggregations`) directly from MANORS output in `aggregatesdir`, for `case`:

- "Logged": `[area]_aggregates_baseline.csv` (logged charging, no optimization; independent of the tariff case and the
  price area) from the No tariff folders
- "Tariff0" (No tariff), "Tariff2" (All hours tariff), ...: `[area]_aggregates_optimized.csv` from that case's folders

House + 1 EV is read from folder `Seed[manorsseed]_[TariffX]`, house + 2 EVs from `Seed[manorsseed]_[TariffX]_2EV`, each
together with `[area]_aggregates_houseload.csv` (household load only), see `load_manors_houses`."""
function save_manors_house_aggregations(aggregatesdir, case, area; outfile, manorsseed=18, n=100, seed=31)
    houses = load_manors_houses(aggregatesdir, case, area; manorsseed)
    save_house_aggregations(houses; outfile, n, seed)
end

"""save_manors_house_aggregations_areas(aggregatesdir, case; areas=1:4, manorsseed=18, n=100, seed=31)

`save_manors_house_aggregations` for each price area -> `$DATAFOLDER/profile_aggregations_houses_[case]_SE[a].h5`,
with the same seed for all areas. The Logged case does not depend on the price area: one file
`profile_aggregations_houses_Logged.h5` from SE1 (see `load_house_aggregations`)."""
function save_manors_house_aggregations_areas(aggregatesdir, case; areas=1:4, manorsseed=18, n=100, seed=31)
    if case == "Logged"
        save_manors_house_aggregations(aggregatesdir, case, "SE1";
            outfile="$DATAFOLDER/profile_aggregations_houses_Logged.h5", manorsseed, n, seed)
        return
    end
    for a in areas
        save_manors_house_aggregations(aggregatesdir, case, "SE$a";
            outfile="$DATAFOLDER/profile_aggregations_houses_$(case)_SE$a.h5", manorsseed, n, seed)
    end
end

"""load_manors_houses(aggregatesdir, case, area; manorsseed=18)

Read MANORS output for houses (see `save_manors_house_aggregations` for cases and folders): returns
(; EV1, EV1_noEV, EV2, EV2_noEV), time × houses, W, Float32. Each CSV has a column `time` and one column per unit
(kWh per 15 min); a final column with the sum of all units is dropped (see `read_manors_csv`). Checks: 35040 time
steps, same units in the net-load and household-load files, net load never below household load."""
function load_manors_houses(aggregatesdir, case, area; manorsseed=18)
    tariff, file = case == "Logged" ? ("Tariff0", "baseline") : (case, "optimized")
    startswith(tariff, "Tariff") || error("case must be \"Logged\" or \"Tariff0\", \"Tariff2\", ..., got \"$case\".")
    kWh_to_W = 1000 * SLOTS_PER_HOUR
    result = Dict{Symbol, Matrix{Float32}}()
    for (name, suffix) in ((:EV1, ""), (:EV2, "_2EV"))
        dir = joinpath(aggregatesdir, "Seed$(manorsseed)_$(tariff)$(suffix)")
        net, netcols = read_manors_csv(joinpath(dir, "$(area)_aggregates_$file.csv"))
        load, loadcols = read_manors_csv(joinpath(dir, "$(area)_aggregates_houseload.csv"))
        netcols == loadcols || error("$dir: the $file and houseload files have different columns.")
        evpart = net .- load
        minimum(evpart) >= -1e-3 || error("$dir: net load below household load (min $(minimum(evpart)) kWh).")
        println("$name ($case, $area): $(size(net, 2)) houses, mean annual kWh: household ",
                round(Int, mean(sum(load, dims=1))), ", EV ", round(Int, mean(sum(evpart, dims=1))))
        result[name] = Float32.(net .* kWh_to_W)
        result[Symbol(name, :_noEV)] = Float32.(load .* kWh_to_W)
    end
    return (; EV1=result[:EV1], EV1_noEV=result[:EV1_noEV], EV2=result[:EV2], EV2_noEV=result[:EV2_noEV])
end

"""Read a MANORS aggregates CSV: returns (profiles in kWh per 15 min, unit column names). If the last column is the sum
of all other columns, it is dropped."""
function read_manors_csv(filename)
    df = CSV.read(filename, DataFrame)
    names(df)[1] == "time" || error("$filename: first column should be time.")
    df.time == 1:nrow(df) || error("$filename: time column is not 1, 2, 3, ...")
    nrow(df) == 35040 || error("$filename: $(nrow(df)) time steps, REGAL needs 35040 (one non-leap year of 15 min).")
    x = Matrix{Float64}(df[:, 2:end])
    unitnames = names(df)[2:end]
    if isapprox(vec(sum(x[:, 1:end-1], dims=2)), x[:, end], rtol=1e-4)
        println("$(basename(filename)): last column is the sum of all units, dropped.")
        x, unitnames = x[:, 1:end-1], unitnames[1:end-1]
    end
    return x, unitnames
end

"Sum the profiles in each column of each index matrix in `sample_indexes` (time × length(sample_indexes) × n, Float32)."
function aggregate_profiles(profiles, sample_indexes)
    agg = zeros(Float32, size(profiles, 1), length(sample_indexes), size(first(sample_indexes), 2))
    Threads.@threads for i in eachindex(sample_indexes)
        for (j, samples) in enumerate(eachcol(sample_indexes[i]))
            @views agg[:, i, j] .= vec(sum(profiles[:, samples], dims=2))
        end
    end
    return agg
end

function write_aggregation(file, name, profiles, sample_indexes)
    x = aggregate_profiles(profiles, sample_indexes)
    file["/$name", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
end

const HouseAggregates = NamedTuple{(:EV0, :EV1, :EV1_noEV, :EV2, :EV2_noEV, :unitsEV1, :unitsEV1_noEV, :unitsEV2, :unitsEV2_noEV),
                                   Tuple{Array{Float32, 3}, Array{Float32, 3}, Array{Float32, 3}, Array{Float32, 3}, Array{Float32, 3},
                                         Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Matrix{Float32}}}

"Read house aggregates and individual house profiles from $DATAFOLDER/[file].h5 (only the names in `datasets`)."
function read_house_file(file, datasets)
    h5open("$DATAFOLDER/$file.h5", "r") do f
        missing_ = [d for d in datasets if !haskey(f, d)]
        isempty(missing_) || error("$file.h5 lacks $(join(missing_, ", ")): rebuild it with save_manors_house_aggregations.")
        return NamedTuple{Tuple(Symbol.(datasets))}(Tuple(read(f, d) for d in datasets))
    end
end

"""load_house_aggregations(profilename, areas)

Return a Dict from price area to the house aggregates `(; EV0, EV1, EV1_noEV, EV2, EV2_noEV)` and the individual house
profiles `(; unitsEV1, unitsEV1_noEV, unitsEV2, unitsEV2_noEV)`.
"Logged" (no price dependence) uses the one file `$DATAFOLDER/profile_aggregations_houses_Logged.h5` for all cells (key 0).
Every other case uses `profile_aggregations_houses_[profilename]_SE[a].h5` for each area `a` in `areas`, never a
single file. `HH_EV0` and the household-only parts are the same in all areas (same houses, same combinations), so they
are loaded once and shared; a slice of them is checked in each area file."""
function load_house_aggregations(profilename, areas)
    all_ = ["HH_EV0", "HH_EV1", "HH_EV1_noEV", "HH_EV2", "HH_EV2_noEV", "units_EV1", "units_EV1_noEV", "units_EV2", "units_EV2_noEV"]
    tohouses(h) = (; EV0=h.HH_EV0, EV1=h.HH_EV1, EV1_noEV=h.HH_EV1_noEV, EV2=h.HH_EV2, EV2_noEV=h.HH_EV2_noEV,
                     unitsEV1=h.units_EV1, unitsEV1_noEV=h.units_EV1_noEV, unitsEV2=h.units_EV2, unitsEV2_noEV=h.units_EV2_noEV)
    if profilename == "Logged"
        println("Loading house aggregates profile_aggregations_houses_Logged.h5 (all areas)...")
        h = tohouses(read_house_file("profile_aggregations_houses_Logged", all_))
        warn_if_households_differ(h)
        return Dict{Int, HouseAggregates}(0 => h)
    end
    houses = Dict{Int, HouseAggregates}()
    for a in sort(unique(areas))
        file = "profile_aggregations_houses_$(profilename)_SE$a"
        isfile("$DATAFOLDER/$file.h5") || error("$file.h5 (needed for cells in SE$a) not found in $DATAFOLDER.")
        println("Loading house aggregates $file.h5...")
        if isempty(houses)
            houses[a] = tohouses(read_house_file(file, all_))
        else
            shared = first(values(houses))
            h5open("$DATAFOLDER/$file.h5", "r") do f
                for (name, x) in (("HH_EV0", shared.EV0), ("HH_EV1_noEV", shared.EV1_noEV), ("HH_EV2_noEV", shared.EV2_noEV))
                    k = size(x, 2)    # check the largest aggregate, first combination
                    f[name][:, k, 1] == x[:, k, 1] ||
                        error("$name in $file.h5 differs from the other areas: aggregate all areas with the same houses (same order) and seed.")
                end
                for (name, x) in (("units_EV1_noEV", shared.unitsEV1_noEV), ("units_EV2_noEV", shared.unitsEV2_noEV))
                    f[name][:, 1] == x[:, 1] || error("$name in $file.h5 differs from the other areas: use the same houses in the same order.")
                end
            end
            h = read_house_file(file, ["HH_EV1", "HH_EV2", "units_EV1", "units_EV2"])
            houses[a] = (; EV0=shared.EV0, EV1=h.HH_EV1, EV1_noEV=shared.EV1_noEV, EV2=h.HH_EV2, EV2_noEV=shared.EV2_noEV,
                           unitsEV1=h.units_EV1, unitsEV1_noEV=shared.unitsEV1_noEV, unitsEV2=h.units_EV2, unitsEV2_noEV=shared.unitsEV2_noEV)
        end
    end
    warn_if_households_differ(first(values(houses)))
    return houses
end

"""Individually drawn houses keep the same household when they gain EVs only if the 1-EV and 2-EV profiles contain the
same households in the same order (same household-only load in the same column). Warn otherwise."""
function warn_if_households_differ(h)
    n1, n2 = size(h.unitsEV1_noEV, 2), size(h.unitsEV2_noEV, 2)
    n = min(n1, n2)
    same = n1 == n2 && h.unitsEV1_noEV[:, 1:n] == h.unitsEV2_noEV[:, 1:n]
    same || @warn "The 1-EV ($n1) and 2-EV ($n2) house sets are not the same households in the same order: houses do not " *
                  "keep their household when gaining a second EV (only the first $n houses are drawn)."
end

"Load the building pool (total and apartment-only profiles, sizes and effective EV rates) of a pool file in $DATAFOLDER."
function load_building_pool(poolname="building_pool")
    building, building_noEV, sizes, evrate = loadHDF5(poolname, "building", "building_noEV", "building_sizes", "building_evrate")
    return (; building, building_noEV, sizes, evrate)
end

"""Probabilities of drawing each building size class, from a lognormal distribution (in log size) with coefficient of
    variation `cv`, shifted so that the mean size is exactly `meansize`. If `meansize` is outside the range of sizes,
    all weight goes to the smallest or largest class."""
function building_size_weights(sizes, meansize, cv)
    meansize <= first(sizes) && return [1.0; zeros(length(sizes) - 1)]
    meansize >= last(sizes) && return [zeros(length(sizes) - 1); 1.0]
    sigma = sqrt(log(1 + cv^2))
    logsizes = log.(sizes)
    weights(mu) = (logw = -(logsizes .- mu).^2 ./ (2sigma^2); w = exp.(logw .- maximum(logw)); w ./ sum(w))   # avoid underflow for small cv
    lo, hi = logsizes[1] - 10sigma, logsizes[end] + 10sigma     # mean size increases with mu, so bisect
    for _ = 1:100
        mid = (lo + hi) / 2
        sum(weights(mid) .* sizes) < meansize ? (lo = mid) : (hi = mid)
    end
    return weights((lo + hi) / 2)
end

"""EV-rate class for a building with uniform random number `u`: one of the two classes bracketing `evs_per_apt` in the
    (sorted) `rates`, with probabilities that give `evs_per_apt` in expectation. Outside the range of rates, the lowest
    or highest class. For a fixed `u` the class never decreases when `evs_per_apt` increases, so with the same `u`
    across runs a building only gains EVs as the EV share grows."""
function draw_rate_class(u, rates, evs_per_apt)
    evs_per_apt <= first(rates) && return 1
    evs_per_apt >= last(rates) && return length(rates)
    r = searchsortedlast(rates, evs_per_apt)
    p_upper = (evs_per_apt - rates[r]) / (rates[r+1] - rates[r])
    return u < p_upper ? r + 1 : r
end

"""aggregate_buildings!(out, out_noEV, commonenergy, pool, napts, meansize, evs_per_apt; rng, rng_rate, common, cv=0.5, maxbuildings=250)

Fill each column of `out` (time × n) with one random combination of whole buildings (load + EVs) from `pool`
(see `load_building_pool`), representing `napts` apartments in buildings of average size `meansize`, with `evs_per_apt`
EVs per apartment, and the same column of `out_noEV` with the apartment-only part of the same buildings.
Buildings are drawn one by one until they have at least `napts` apartments (at most `maxbuildings`). Each building's
size class is drawn from `building_size_weights` and its EV-rate class from `draw_rate_class`. Each combination is then
scaled down by napts / (apartments drawn) <= 1, so the total number of apartments (and EVs, in expectation) is right
and no building (with its EVs) is ever multiplied up.

Same buildings across EV shares: sizes and building units are drawn with `rng` (independent of `evs_per_apt`), and each
building gets one uniform number from `rng_rate` for its EV-rate class. With the same streams, a run with more EVs per
apartment draws the same buildings (same apartments, see the pool's nested EVs) and only gives some of them more EVs.

Common-area load (elevators, stairwell lighting, ventilation): if `common = (; shape, energy_per_building,
energy_extra_per_apt)` is given, `shape` (time steps, summing to 1) × the annual energy of the segment's buildings is
added to both `out` and `out_noEV` (power factor as household load). The energy follows the cell's actual number of
buildings: energy_per_building × napts/meansize + energy_extra_per_apt × napts [kWh], the same for all combinations.
(Not per drawn building: the shape is shared anyway, and drawn sizes spread around the average would give more
building-equivalents than the cell has.)
`commonenergy[j]` is the annual common-area energy [kWh] of combination j."""
function aggregate_buildings!(out, out_noEV, commonenergy, pool, napts, meansize, evs_per_apt; rng=Random.default_rng(),
            rng_rate=rng, common=nothing, cv=0.5, maxbuildings=250)
    out .= 0
    out_noEV .= 0
    commonenergy .= 0
    napts <= 0 && return out, out_noEV, commonenergy
    (; building, building_noEV, sizes, evrate) = pool
    nunits = size(building, 2)
    sizeweights = Weights(building_size_weights(sizes, meansize, cv))
    sizeclasses = Int[]
    for j in axes(out, 2)
        # draw buildings until they have at least napts apartments (max maxbuildings), so the combination is only ever
        # scaled down (never multiplying a building and its EVs up)
        empty!(sizeclasses)
        drawn = 0
        while drawn < napts && length(sizeclasses) < maxbuildings
            s = sample(rng, eachindex(sizes), sizeweights)
            push!(sizeclasses, s)
            drawn += sizes[s]
        end
        # different building units within each size class (independent of the EV rate), then each building's rate class
        for s in sort!(unique(sizeclasses))
            count = Base.count(==(s), sizeclasses)
            for u in sample(rng, 1:nunits, count, replace=(count > nunits))
                r = draw_rate_class(rand(rng_rate), view(evrate, s, :), evs_per_apt)
                @views out[:, j] .+= building[:, u, s, r]
                @views out_noEV[:, j] .+= building_noEV[:, u, s, r]
            end
        end
        scale = napts / drawn       # <= 1, except when maxbuildings is reached
        @views out[:, j] .*= scale
        @views out_noEV[:, j] .*= scale
    end
    if common !== nothing   # energy from the cell's actual number of buildings (napts/meansize), see docstring
        nbuildings_cell = meansize > 0 ? napts / meansize : 0.0    # building-equivalents in this segment
        commonenergy .= common.energy_per_building * nbuildings_cell + common.energy_extra_per_apt * napts
        commonW = Float32.(commonenergy[1] * 1000 * SLOTS_PER_HOUR .* common.shape)    # kWh per year -> W profile
        out .+= commonW
        out_noEV .+= commonW
    end
    return out, out_noEV, commonenergy
end

"Allocating version of `aggregate_buildings!`, returns (total, apartment-only, common-area energy per combination)."
function aggregate_buildings(pool, napts, meansize, evs_per_apt, n=100; kwargs...)
    nt = size(pool.building, 1)
    return aggregate_buildings!(zeros(Float32, nt, n), zeros(Float32, nt, n), zeros(n), pool, napts, meansize, evs_per_apt; kwargs...)
end
