velander(e, k1, k2) = k1*e + k2*sqrt(e)
velander2(ea, k1a, k2a, eb, k1b, k2b) = k1a*ea + k1b*eb + sqrt(k2a^2*ea + k2b^2*eb)

function networkmodel!(cell, shareEV, sharePV_HH, sharePV_AP, iterations_per_cell, preallocated, datasets, params)
    zero_preallocated!(preallocated)

    # SECTION 1 - Get cell-dependent data and estimate average household demand
    celldata = get_celldata(cell, shareEV, datasets)
    demandvars = estimate_demands(celldata, params)

    # SECTION 2 - Decide number of transformers
    transvars = optimize_transformers(preallocated, demandvars, celldata, params)

    # SECTION 3 - Decide cable lengths and distribute customers
    feedervars = calc_longest_feeder(transvars, celldata)
    branchvars = calc_branch_vectors(feedervars)

    # SECTION 4 - Decide cable capacity using heuristic and check all cable criteria
    cablevars = optimize_cables(preallocated, branchvars, demandvars, transvars, celldata, datasets, params)

    # SECTION 5 - Add new loads, check all violations (EV, solar PV etc.)
    violationvars = add_loads_check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params, sharePV_HH, sharePV_AP)
    (; TransformerDemand, CableDemand, min_voltage, max_voltage, max_deltaPower, violations, annual_common_load, annual_residential_load, annual_EV_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs, total_houses, total_apts, iterationstats, area_factor, area_factor_apt, levelstats) = violationvars

    (; NumberOfTransformers, customers_per_transformer, TrCap) = transvars
    CustomersPerKm = customers_per_transformer / feedervars.LengthLVPerTransformer
    CustomersCalc = customers_per_transformer * NumberOfTransformers

    (; Cable, nCables, Z_earth) = cablevars
    max_z_earth = maximum(Z_earth)

    return [celldata.pop, celldata.type, branchvars.num_segments, CustomersCalc, celldata.NumberOfCustomers, CustomersPerKm, customers_per_transformer,
            NumberOfTransformers, TrCap, demandvars.avgEnergyCustomer, branchvars.segment_length, max_z_earth,
            Cable..., nCables..., TransformerDemand, CableDemand, min_voltage, max_voltage, max_deltaPower, annual_common_load, annual_residential_load, annual_EV_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs, total_houses, total_apts, violations..., iterationstats..., area_factor, area_factor_apt, levelstats...]   # levelstats: fixed levels only (else empty)
end

function zero_preallocated!(preallocated)
    (; violations_days, violations_hours, cablevars) = preallocated
    (; cable_R, cable_X, nCables, ixCable, Cable, Z_earth) = cablevars
    fill!(violations_days, 0)
    fill!(violations_hours, 0)
    fill!(cable_R, 0.0)
    fill!(cable_X, 0.0)
    fill!(nCables, 0)
    fill!(ixCable, 0)
    fill!(Cable, 0)
    fill!(Z_earth, 0.0)
end

function get_celldata(cell, shareEV, datasets)
    geodata = datasets.dfgeo[cell, :]
    (; cellid, pop, cars_per_house, cars_per_apt, fracAP, apts, houses, gridarea, apt_buildings, avg_roof_area, region) = geodata
    cars_per_house, cars_per_apt = cars_per_house * shareEV, cars_per_apt * shareEV

    # Avoid division by zero and cap unrealistic outliers (e.g., max 150 apts per building)
    max_apts_per_building = 150.0
    avg_apts_per_building = apt_buildings > 0 ? min(apts / apt_buildings, max_apts_per_building) : 0.0

    # type: rural/town/city by population density; cable_length_adjustment: rough estimate from calibration data;
    # cable costs [SEK/km] from the Ei norm value list (normvärdeslistan)
    type, cable_length_adjustment, CostPerKmLineLV, CostPerKmLineMV =
        if pop <= 200
            1, 1.0, 177000.0, 512337.0      # rural (0-200)
        elseif pop <= 1000
            2, 0.5, 540000.0, 887790.0      # town (200-1000)
        else
            3, 0.4, 827000.0, 1140746.0     # city (>1000)
        end

    fracHH = 1 - fracAP
    fuse = 6 * fracAP + 16 * fracHH     # [A], rough estimates for apartments and houses
    NumberOfCustomers = round(Int, apts + houses)

    return (; cell, cellid, pop, gridarea, cars_per_house, cars_per_apt, type, cable_length_adjustment, CostPerKmLineLV, CostPerKmLineMV, fracAP, fracHH,
                NumberOfCustomers, fuse, avg_apts_per_building, avg_roof_area, region)
end

function estimate_demands(celldata, params)
    (; fracAP, fracHH, NumberOfCustomers) = celldata
    (; avgEnergyApt, avgEnergyHouse, trMargin_small, trMargin_large, trMargin_small_max_customers, trMargin_apt) = params

    avgEnergyCustomer = fracAP * avgEnergyApt + fracHH * avgEnergyHouse  # [kWh] Average annual energy use for one customer

    # Transformer margin by cell size, apartment cells separately (see getparams)
    trMargin = fracAP >= 0.8 ? trMargin_apt :
               NumberOfCustomers <= trMargin_small_max_customers ? trMargin_small : trMargin_large

    return (; avgEnergyCustomer, trMargin)
end

function optimize_transformers(preallocated, demandvars, celldata, params)
    (; NumberOfCustomers) = celldata
    (; TransformerCap, Transformer_Impedance, Z_TransformerR, Z_TransformerX, customers_per_transformer_k) = params

    # Number of transformers from the customers in the cell (see getparams). If the transformer voltage check fails or
    # no transformer size is large enough, add transformers until it passes.
    NumberOfTransformers = max(1, round(Int, sqrt(NumberOfCustomers) / customers_per_transformer_k))
    TrSize = 0
    while true
        TrSize = transformer_size_index(NumberOfTransformers, celldata, params, demandvars)
        _, customers_per_transformer, initialLoadTR = calc_transformer_stats(NumberOfTransformers, celldata, params)
        TrSize > 0 && transformer_voltage_ok(customers_per_transformer, initialLoadTR, Z_TransformerR[TrSize],
            Z_TransformerX[TrSize], NumberOfTransformers, celldata, params) && break
        NumberOfTransformers += 1
        NumberOfTransformers > NumberOfCustomers && error("No feasible transformer option for cell $(celldata.cellid).")
    end

    # Get transformer parameters for the selected option
    TrCap = TransformerCap[TrSize]
    Z_transformer = Transformer_Impedance[TrSize]
    Transformer_R = Z_TransformerR[TrSize]
    Transformer_X = Z_TransformerX[TrSize]
    area_per_transformer, customers_per_transformer, initialLoadTR = calc_transformer_stats(NumberOfTransformers, celldata, params)

    return (; NumberOfTransformers, customers_per_transformer, TrCap, TrSize, area_per_transformer, Z_transformer, Transformer_R, Transformer_X, initialLoadTR)
end

# Index into TransformerCap (sorted large to small) of the smallest standard size above the needed capacity
# (margin x Velander load per transformer), and at least the cell's smallest size: min_transformer_standard, or 50 kVA
# in a fixed share of the cells (one draw per cell id, the same for every run). Returns 0 if no size is large enough.
function transformer_size_index(ntf, celldata, params, demandvars)
    (; fracAP, fracHH, NumberOfCustomers, cellid) = celldata
    (; avgEnergyHouse, avgEnergyApt, k1_House, k2_House, k1_Apt, k2_Apt, TransformerCap,
        min_transformer_standard, share_min_transformer_50) = params
    (; trMargin) = demandvars

    customers_per_transformer = round(Int, NumberOfCustomers / ntf)
    needed_TRcapacity = trMargin * (velander(customers_per_transformer * fracHH * avgEnergyHouse, k1_House, k2_House) +
                            velander(customers_per_transformer * fracAP * avgEnergyApt, k1_Apt, k2_Apt))
    min_size = rand(Xoshiro(hash((cellid, :min_transformer)))) < share_min_transformer_50 ? 50 : min_transformer_standard

    indexTR = searchsortedlast(TransformerCap, needed_TRcapacity, rev=true, lt=(<=))   # smallest size strictly above the need
    indexTR == 0 && return 0
    TransformerCap[indexTR] < min_size && (indexTR = findlast(>=(min_size), TransformerCap))
    return indexTR
end

function calc_transformer_stats(NumberOfTransformers, celldata, params)
    (; NumberOfCustomers, fracHH, fracAP) = celldata
    (; k1_House, k2_House, k1_Apt, k2_Apt, avgEnergyHouse, avgEnergyApt) = params

    area_per_transformer = 1 / NumberOfTransformers   # Area per transformer (a "subcell") [km^2]

    customers_per_transformer = round(Int, NumberOfCustomers / NumberOfTransformers)

    initialLoadTR = (velander(customers_per_transformer * fracHH * avgEnergyHouse, k1_House, k2_House) +
                    velander(customers_per_transformer * fracAP * avgEnergyApt, k1_Apt, k2_Apt))

    return area_per_transformer, customers_per_transformer, initialLoadTR
end

function transformer_voltage_ok(customers_per_transformer, initialLoadTR, Transformer_R, Transformer_X, NumberOfTransformers, celldata, params)
    (; Vn, Design_voltage) = params
    tfvars = (; customers_per_transformer, Transformer_R, Transformer_X, NumberOfTransformers, initialLoadTR)
    vdropTR = calc_initial_voltage_drop(tfvars, params)
    return Vn - vdropTR >= Vn * Design_voltage.lower
end

function calc_longest_feeder(transvars, celldata)
    (; customers_per_transformer, area_per_transformer) = transvars
    cable_length_adjustment = celldata.cable_length_adjustment

    if customers_per_transformer == 1
        dist_between_customers, customers_per_side, customers_per_feeder = 0.1, 1, 1
    elseif customers_per_transformer == 2
        dist_between_customers, customers_per_side, customers_per_feeder = cable_length_adjustment * sqrt(area_per_transformer) / 4 + 0.02, 2, 2
    else
        customers_per_side = round(Int, sqrt(customers_per_transformer))
        customers_per_feeder = round(Int, customers_per_transformer / 4)
        if customers_per_side == 2      # i.e. customers_per_transformer in (3, 4, 5, 6), then customers_per_feeder = (1, 1, 1, 2)
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / customers_per_side  # as in the else clause, but with rounded sqrt
            customers_per_feeder = 2    # overrides (1, 1, 1, 2) above
        else
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / sqrt(customers_per_transformer)
        end
    end
    LengthLVPerTransformer = customers_per_transformer * dist_between_customers

    return (; dist_between_customers, customers_per_side, customers_per_feeder, LengthLVPerTransformer)
end

"calc_branch_vectors(feedervars): number of segments, customers per branch and segment length [m] of the longest feeder."
function calc_branch_vectors(feedervars)
    (; customers_per_side, customers_per_feeder, dist_between_customers) = feedervars
    # Number of branches (= segments) from the number of customers per side
    num_segments = customers_per_side in (3,4) ? 2 : clamp((customers_per_side-1) ÷ 2, 1, 5)    # number of branches/segments
    # Distribute customers between different cable branches
    initial_customers_per_branch = round(Int, customers_per_feeder/num_segments)
    customers_per_branch = fill(initial_customers_per_branch, num_segments)     # even distribution

    # Remaining customers: one extra per branch from the first
    remainingCustomersPerFeeder = customers_per_feeder - num_segments * initial_customers_per_branch
    customers_per_branch[1:remainingCustomersPerFeeder] .+= 1

    # Segment length = longest feeder length / number of segments
    segment_length = (customers_per_side - 1) * dist_between_customers * 1000 / num_segments    # [m]

    return (; num_segments, customers_per_branch=reverse(customers_per_branch), segment_length)
end

# Generate combinations of "parallel" cables, ensuring that the segments in each row are in descending order
# (i.e. more cables closer to the transformer). Sort the rows by increasing total number of cables.
function parallel_cable_combinations(max_parallel, nsegments)
    combos = with_replacement_combinations(max_parallel:-1:1, nsegments)    # reverse order so more cables are closer to the transformer
    return sort(collect(combos), by=sum)
end

# Heuristic to optimize number of cables per segment and cable capacities by checking all criteria at once.
# In steps 1-2 we minimize the number of "parallel" cables per segment needed (assuming max cable capacity
# everywhere), then in step 3 we check how far cable capacities can be reduced, one segment at a time.
function optimize_cables(preallocated, branchvars, demandvars, transvars, celldata, datasets, params)
    (; cablevars) = preallocated
    (; nCables, ixCable, Cable) = cablevars
    (; num_segments) = branchvars
    (; CableCapacity, min_cable_index) = params

    # Step 1. Limit the combinations to check (42504 in full) by a ceiling on parallel cables: with the largest
    # cable (230 A) in all segments, check nCables = [1,1,1,1,1], [2,2,2,2,2], ... [20,20,20,20,20]
    # until feasible. The result is max_parallel, available in the next step in nCables[1].
    ixCable[1:num_segments] .= length(CableCapacity)
    for max_parallel = 1:20
        nCables[1:num_segments] .= max_parallel
        ok = check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
        ok && break
    end

    # Step 2. Check all combinations of nCables up to max_parallel, still with 230 A cables. Cables never increase
    # outwards from the transformer; combinations are sorted by total number of cables, so the first feasible one is chosen.
    combos = datasets.cablecombos[nCables[1]]
    for cables in combos
        nCables[1:num_segments] .= cables[1:num_segments]
        ok = check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
        ok && break
    end

    # Step 3. Reduce cable capacities segment by segment, from the last segment inwards towards the transformer.
    # Ensure that total capacity (nCables * CableCapacity) always increases as we go inwards. When we reach
    # the innermost segment, start over again from the last segment until no further improvements are made.
    # Cables are not reduced below min_cable_index (Al50, see getparams).
    while true
        segment_improved = false
        for i = num_segments:-1:1
            ixCable[i] <= min_cable_index && continue
            i < num_segments && nCables[i] * CableCapacity[ixCable[i]-1] < nCables[i+1] * CableCapacity[ixCable[i+1]] && continue
            ixCable[i] -= 1
            ok = check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
            if ok
                segment_improved = true
            else
                ixCable[i] += 1
            end
        end
        !segment_improved && break
    end
    # Final run so that cablevars hold the values of the final choice
    check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
    Cable[1:num_segments] .= CableCapacity[ixCable[1:num_segments]]

    return cablevars
end

# Check all cable criteria at once, given vectors of number of cables per segment and capacity indexes
# 1. line current exceeds largest fuse (230 A)
# 2. cable too long to trip the fuse in case of a fault (or fuse current rating exceeds cable capacity)
# 3. voltage drop exceeds limits
# 4. earth loop impedance exceeds limits
function check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
    (; cable_R, cable_X, nCables, ixCable, Z_earth) = cablevars
    (; num_segments, customers_per_branch, segment_length) = branchvars
    (; maxfuse, CableCapacity, targetLineImpedance, Z_lineR_list, Z_lineX_list,
        PowerFactorX, Vn, PowerFactor, Design_voltage, Design_Z) = params

    customers_per_segment = reverse(cumsum(reverse(customers_per_branch)))
    sum_Z_earth = Z_earth[1] = transvars.Z_transformer
    V = Vn - calc_initial_voltage_drop(transvars, params)

    for s = 1:num_segments
        ncab, ix = nCables[s], ixCable[s]
        customers_ppc = ceil(Int, customers_per_segment[s] / ncab)      # ppc = per parallel cable
        peak_power_ppc, current_ppc = calc_line_current(customers_ppc, demandvars, celldata, params)
        current_ppc > maxfuse && return false
        fuse_ppc, max_cable_length = calc_max_cable_length_allowing_tripping(ix, current_ppc, sum_Z_earth, params)
        segment_length >= max_cable_length && return false
        fuse_ppc > CableCapacity[ix] && return false

        cable_R[s] = Z_lineR_list[ix] * segment_length / ncab
        cable_X[s] = Z_lineX_list[ix] * segment_length / ncab
        V -= (cable_R[s] + cable_X[s] * PowerFactorX) * peak_power_ppc * PowerFactor * ncab / Vn
        V < Vn * Design_voltage.lower && return false

        deltaZ = targetLineImpedance[ix] * segment_length / ncab
        Z_earth[s+1] = deltaZ
        sum_Z_earth += deltaZ
        sum_Z_earth > Design_Z && return false
    end

    # Service cable of one customer at design load after the last segment (see getparams)
    peak_power_1, _ = calc_line_current(1, demandvars, celldata, params)
    V -= service_R(celldata, params) * peak_power_1 * PowerFactor / Vn
    V < Vn * Design_voltage.lower && return false

    return true
end

# Service cable resistance per customer [ohm], houses and apartments weighted by their share of customers
service_R(celldata, params) = celldata.fracHH * params.service_R_house + celldata.fracAP * params.service_R_apt

function calc_line_current(customers_ppc, demandvars, celldata, params)
    (; avgEnergyCustomer) = demandvars
    (; k1_House, k2_House, Ufn, cable_design_margin) = params

    coincidence = velander(customers_ppc * avgEnergyCustomer, k1_House, k2_House) / (customers_ppc * velander(avgEnergyCustomer, k1_House, k2_House))
    current_ppc = cable_design_margin * coincidence * celldata.fuse * customers_ppc
    peak_power_ppc = current_ppc * Ufn * 3
    return peak_power_ppc, current_ppc
end

function calc_max_cable_length_allowing_tripping(cable_index, current_ppc, sum_Z_loop, params)
    (; targetFuseRatings, fuses_tripping_size, tripping_factor, Ufn, targetLineImpedance) = params
    index = searchsortedfirst(targetFuseRatings, current_ppc)
    fuse_ppc, fuse_tripping_current = targetFuseRatings[index], fuses_tripping_size[index]
    ZmaxThick = tripping_factor * Ufn / fuse_tripping_current
    max_cable_length = (ZmaxThick - sum_Z_loop) / targetLineImpedance[cable_index]
    return fuse_ppc, max_cable_length
end

"Calculate the initial voltage drop at the transformer."
function calc_initial_voltage_drop(transvars, params)
    (; Transformer_R, Transformer_X, initialLoadTR) = transvars
    (; PowerFactorX, Vn, PowerFactor) = params

    return initialLoadTR * (Transformer_R + Transformer_X * PowerFactorX) * PowerFactor * 1000 / Vn
end

"For each count in `n`, the index of the smallest aggregate in `profilenumbers` with at least that many profiles, and the factor scaling it to exactly `n`."
function profile_index_and_fudge(n, profilenumbers, len_p)
    index = min.(len_p, searchsortedfirst.(Ref(profilenumbers), n))
    return index, n ./ profilenumbers[index]
end

"Groups of up to this many houses of a class are drawn as individual houses instead of taken from the stored aggregates."
const MAX_HOUSES_DRAWN = 10

"""draw_house_classes!(nsmall, unitidx, rngs, houses_per_branch, shares, iterations, profilenumbers, len_p, nhouseholds)

For each segment and iteration, draw a whole number of houses (the expected number `houses_per_branch[s]` rounded
up or down at random so the expectation is exact) and assign each house to the class with 0, 1 or 2 EVs with
probabilities `shares`.

Same houses across EV shares (common random numbers): every house slot gets a household (different households within
a segment) and one uniform number, drawn from separate streams `rngs = (; count, class, id)` independently of `shares`.
The class follows from the uniform number by thresholds, so with more EVs per house the same households only move
from 0 to 1 to 2 EVs. The household is the same in every class (column of the individual profiles: household-only
load for 0 EVs, net load with 1 or 2 EVs).

Classes with at most `MAX_HOUSES_DRAWN` houses in a segment and iteration use these individual houses:
`nsmall[s, i, c]` = number of houses and `unitidx[1:n, s, i, c]` = their households. This also avoids a fixed stored set
of combinations for small groups. Larger groups use the stored aggregates (households there are only statistically
the same across runs; a group larger than the largest aggregate scales it up, with a warning): returns aggregate
index and scaling factor matrices (segments x iterations) for each class, `(index_EV0, fudge_EV0, index_EV1,
fudge_EV1, index_EV2, fudge_EV2)`, with fudge = 0 where the houses are drawn individually (or there are none)."""
function draw_house_classes!(nsmall, unitidx, rngs, houses_per_branch, shares, iterations, profilenumbers, len_p, nhouseholds)
    nseg = length(houses_per_branch)
    counts = zeros(Int, nseg, iterations, 3)
    cumshares = cumsum(collect(shares))
    nsmall .= 0
    ids, classes = Int[], Int[]
    for i = 1:iterations, s = 1:nseg
        expected = houses_per_branch[s]
        nhouses = floor(Int, expected) + (rand(rngs.count) < expected - floor(expected))
        nhouses == 0 && continue
        resize!(ids, nhouses); resize!(classes, nhouses)
        sample!(rngs.id, 1:nhouseholds, ids; replace=(nhouses > nhouseholds))    # households of the slots
        for k = 1:nhouses
            u = rand(rngs.class)                                # fixed per slot, independent of the EV share
            c = something(findfirst(>(u), cumshares), 3)        # 1 = EV0, 2 = EV1, 3 = EV2 (classes with share 0 never drawn)
            classes[k] = c
            counts[s, i, c] += 1
        end
        for c = 1:3
            n = counts[s, i, c]
            if 0 < n <= MAX_HOUSES_DRAWN                        # small group: the slots' own households
                nsmall[s, i, c] = n
                j = 0
                for k = 1:nhouses
                    if classes[k] == c
                        j += 1
                        unitidx[j, s, i, c] = ids[k]
                    end
                end
                counts[s, i, c] = 0     # not taken from the aggregates
            end
        end
    end
    nmax = maximum(counts)
    nmax > profilenumbers[len_p] && @warn "A group of $nmax houses of one class is larger than the largest stored " *
        "aggregate ($(profilenumbers[len_p]) houses): it is scaled up from that aggregate." maxlog=1
    index_EV0, fudge_EV0 = profile_index_and_fudge(counts[:, :, 1], profilenumbers, len_p)
    index_EV1, fudge_EV1 = profile_index_and_fudge(counts[:, :, 2], profilenumbers, len_p)
    index_EV2, fudge_EV2 = profile_index_and_fudge(counts[:, :, 3], profilenumbers, len_p)
    return index_EV0, fudge_EV0, index_EV1, fudge_EV1, index_EV2, fudge_EV2
end

"""Load of the houses of one class in segment s, iteration i at time t: (total, household only). Individually drawn
houses (`nsmall > 0`) are summed from the unit profiles, otherwise the stored aggregate `index` is scaled by `fudge`."""
@inline function house_load(t, s, i, c, icomb, nsmall, unitidx, units, units_noEV, agg, agg_noEV, index, fudge)
    total = household = 0.0
    n = @inbounds nsmall[s, i, c]
    @inbounds if n > 0
        for j = 1:n
            u = unitidx[j, s, i, c]
            total += units[t, u]
            household += units_noEV[t, u]
        end
    elseif fudge[s, i] != 0
        k = index[s, i]
        total = agg[t, k, icomb] * fudge[s, i]
        household = agg_noEV[t, k, icomb] * fudge[s, i]
    end
    return total, household
end

function add_loads_check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params, sharePV_HH, sharePV_AP)
    (; ncombos, rindex, nsmall, unitidx, violations_days, violations_hours, buildingload, buildingload_noEV, buildingcommon, iterstats, seed) = preallocated
    (; cell, fracHH, fracAP, cars_per_house, cars_per_apt, gridarea, avg_apts_per_building, avg_roof_area, region) = celldata
    (; customers_per_branch) = branchvars
    (; cable_R, cable_X, nCables, Cable) = cablevars
    (; customers_per_transformer, Transformer_R, Transformer_X, TrCap) = transvars
    (; houseprofiles, buildingpool, profilesPV, profileCommonArea, hourindex, dayindex) = datasets
    (; Vn, PowerFactorX, voltageLimit, thermallimit, profilenumbers, energy_per_building, energy_extra_per_apt, area_factor_sigma_house, area_factor_sigma_apt, area_factor_per_iteration,
       area_factor_levels, af_level_weights, af_level_house, af_level_apt) = params

    profilesPV_local = profilesPV[Symbol(region)]

    # House aggregates of the cell's price area (key 0 = Logged, the same profiles for all areas).
    # *_noEV: household-only part of the same house combinations. units*: individual house profiles for small groups
    # (houses without EV = household part of 1-EV houses).
    houses = houseprofiles[haskey(houseprofiles, 0) ? 0 : gridarea]
    profilesHH_EV0, profilesHH_EV1, profilesHH_EV1_noEV, profilesHH_EV2, profilesHH_EV2_noEV = houses.EV0, houses.EV1, houses.EV1_noEV, houses.EV2, houses.EV2_noEV
    unitsEV1, unitsEV1_noEV, unitsEV2, unitsEV2_noEV = houses.unitsEV1, houses.unitsEV1_noEV, houses.unitsEV2, houses.unitsEV2_noEV

    len_t, n_segments = size(profilesHH_EV0, 1), length(customers_per_branch)

    remaining_customers = customers_per_transformer - sum(customers_per_branch)     # customers on the transformer's other feeders
    push!(customers_per_branch, remaining_customers)                                # extra last row (n_segments+1), handled like a segment

    # Houses: expected number per segment, split into houses with 0, 1 or 2 EVs so that EVs per house = cars_per_house (max 2)
    houses_per_branch = fracHH .* customers_per_branch
    cars_per_house = min(cars_per_house, 2.0)
    share_EV0, share_EV1, share_EV2 = cars_per_house <= 1 ? (1 - cars_per_house, cars_per_house, 0.0) : (0.0, 2 - cars_per_house, cars_per_house - 1)
    houses_EV0, houses_EV1, houses_EV2 = share_EV0 .* houses_per_branch, share_EV1 .* houses_per_branch, share_EV2 .* houses_per_branch

    # Random numbers: one stream per purpose, from the run seed and the cell only (not thread count). `cell` is the row
    # in the run's geodata, so a cell subset gets other draws than the same cells in an "all" run. Separate streams keep
    # the same buildings and houses when the EV share or tariff case changes (common random numbers).
    stream(k) = Xoshiro(hash((seed, cell, k)))
    rng_buildings, rng_buildingrates, rng_combinations = stream(1), stream(2), stream(3)
    rngs_houses = (; count=stream(4), class=stream(5), id=stream(6))

    # Area energy factors of the cell (see getparams): lognormal with mean 1 on the household load of the houses and on
    # the apartment buildings, from normal numbers z of their own stream so that all other draws stay the same: one z
    # per iteration (area_factor_per_iteration) or one z for all iterations (the first of the same sequence).
    # Fixed levels (area_factor_levels > 0): consecutive equal blocks of iterations, one per level, with the level's
    # factors; iteration weights wit = nlevels x level weight (mean 1) make every total a level-weighted mean.
    if area_factor_levels > 0
        nlev = length(af_level_weights)
        nblock = iterations_per_cell ÷ nlev
        level_of(i) = (i - 1) ÷ nblock + 1
        afs_house = [af_level_house[level_of(i)] for i = 1:iterations_per_cell]
        afs_apt = [af_level_apt[level_of(i)] for i = 1:iterations_per_cell]
        wits = [nlev * af_level_weights[level_of(i)] for i = 1:iterations_per_cell]
        area_factor, area_factor_apt = mean(wits .* afs_house), mean(wits .* afs_apt)   # reported (= 1)
    else
        zs = area_factor_per_iteration ? randn(stream(7), iterations_per_cell) : fill(randn(stream(7)), iterations_per_cell)
        afs_house = area_factor_sigma_house > 0 ? exp.(area_factor_sigma_house .* zs .- area_factor_sigma_house^2 / 2) : ones(iterations_per_cell)
        afs_apt = area_factor_sigma_apt > 0 ? exp.(area_factor_sigma_apt .* zs .- area_factor_sigma_apt^2 / 2) : ones(iterations_per_cell)
        wits = ones(iterations_per_cell)
        area_factor, area_factor_apt = area_factor_per_iteration ? (mean(afs_house), mean(afs_apt)) : (afs_house[1], afs_apt[1])   # reported
    end

    # Buildings: aggregate whole buildings (apartments + EVs) from the pool, scaled to the exact number of apartments,
    # and the apartment-only part of the same buildings, plus the common-area load (elevators, stairwell lighting,
    # ventilation); buildingcommon[s, j] = annual common-area energy of combination j [kWh].
    apts_per_branch = fracAP .* customers_per_branch
    common = (; shape=profileCommonArea, energy_per_building, energy_extra_per_apt)
    for s in eachindex(customers_per_branch)
        aggregate_buildings!(view(buildingload, :, s, :), view(buildingload_noEV, :, s, :), view(buildingcommon, s, :),
                             buildingpool, apts_per_branch[s], avg_apts_per_building, cars_per_apt;
                             rng=rng_buildings, rng_rate=rng_buildingrates, common)
    end

    # Whole houses in each iteration (segment x iteration): the expected number rounded randomly, and each house given
    # 0, 1 or 2 EVs at random with the class shares as probabilities. Expected numbers of houses and EVs are preserved,
    # but no fractions of houses are combined (which would average households and EVs and smooth the load).
    # Small groups (<= MAX_HOUSES_DRAWN houses of a class) are drawn as individual houses; larger groups use the smallest
    # aggregate with at least that many houses, scaled to exactly that number (fudge = 0 for none or drawn individually).
    # Households are column indexes valid in all classes (same households, same order in the 1-EV and 2-EV profiles;
    # if the sets differ, only the first min(...) are used, see load_house_aggregations).
    len_p = size(profilesHH_EV0, 2)
    nhouseholds = min(size(unitsEV1_noEV, 2), size(unitsEV1, 2), size(unitsEV2, 2))
    profile_index_EV0, fudge_EV0, profile_index_EV1, fudge_EV1, profile_index_EV2, fudge_EV2 =
        draw_house_classes!(nsmall, unitidx, rngs_houses, houses_per_branch, (share_EV0, share_EV1, share_EV2), iterations_per_cell, profilenumbers, len_p, nhouseholds)

    # Combination indexes of the aggregates (houses EV0/EV1/EV2, buildings, PV) for each segment and iteration, drawn per
    # cell (6 different combinations per iteration), so cells are independent of each other.
    for k = 1:5, i = 1:iterations_per_cell
        sample!(rng_combinations, 1:ncombos, view(rindex, :, i, k); replace=false)
    end

    # Expected number of EVs, as simulated: houses capped at 2 (above), buildings at the highest EV-rate class of the pool
    # (1.75; draw_rate_class gives that class for any higher cars_per_apt; mean over the size classes' effective rates)
    EVs_per_branch = houses_EV1 .+ 2 .* houses_EV2 .+ min(cars_per_apt, mean(view(buildingpool.evrate, :, size(buildingpool.evrate, 2)))) .* apts_per_branch

    apt_buildings_per_branch = avg_apts_per_building > 0 ? (apts_per_branch ./ avg_apts_per_building) : zeros(length(customers_per_branch))

    apt_roof_utilization = 0.6  # Assume only 60% of an apt complex roof is usable

    usable_apt_roof_area = avg_roof_area * apt_roof_utilization

    PVs_per_branch_AP = (apt_buildings_per_branch .* usable_apt_roof_area) ./ 50.0   # assume 50m^2 needed per PV installation

    PVs_per_branch_HH = fracHH .* customers_per_branch

    # Calculate number of PV installations per segment (Houses + Apartments)
    PVs_per_branch = (sharePV_HH .* PVs_per_branch_HH) .+ (sharePV_AP .* PVs_per_branch_AP)

    # Find correct PV profile index and calculate fudge factor
    profile_indexPV = min.(size(profilesPV_local, 2), searchsortedfirst.(Ref(profilenumbers), PVs_per_branch))
    demandfudgePV = PVs_per_branch ./ profilenumbers[profile_indexPV]

    # Coefficients for the inner loop: voltage drop per W of load (transformer, cables, service cable), line current
    # per W (cables), transformer thermal limit [W], voltage limits [V]
    powerToVoltageTrX, powerToVoltageTrR = Transformer_X*PowerFactorX/Vn, Transformer_R/Vn
    powerToVoltageCablesX, powerToVoltageCablesR = cable_X * PowerFactorX/Vn, cable_R/Vn
    powerToVoltageService = service_R(celldata, params) / Vn / max(customers_per_branch[n_segments], 1)    # per W of last-branch load (average customer, see getparams)
    powerToLineCurrent = (1 / Vn / sqrt(3)) ./ nCables
    thermalcapTR = TrCap * 1000 * thermallimit
    lowerVoltage, upperVoltage = Vn * voltageLimit.lower, Vn * voltageLimit.upper

    max_deltaPower, min_voltage, max_voltage, max_deltaCurrentCable = -Inf, Inf, -Inf, fill(-Inf, n_segments)
    total_PV_production_sum = 0.0
    total_residential_power_sum = 0.0
    total_EV_power_sum = 0.0

    @fastmath @inbounds for i = 1:iterations_per_cell
        # Per-iteration (= per simulated year) statistics: peak transformer load with and without EV charging, lowest
        # voltage, transformer overload energy, violating steps per type, longest consecutive violation (transformer,
        # undervoltage). floatmax instead of Inf: Inf is not reliable under @fastmath.
        it_peak = it_peak_noEV = it_overload = 0.0
        it_minV = floatmax(Float64)
        n_vlow = n_vhigh = n_tr = n_cable = n_any = 0
        n_tr_noEV = n_cable_noEV = 0                                            # same households and buildings without EV charging
        af_house, af_apt = afs_house[i], afs_apt[i]                             # area factors of this iteration
        wit = wits[i]                                                           # iteration weight (1 unless fixed levels)
        sums_before = (total_PV_production_sum, total_residential_power_sum, total_EV_power_sum)
        run_tr = maxrun_tr = run_vlow = maxrun_vlow = 0
        for t = 1:len_t
            voltagedrop = lineload = EVload = PVload = load = servicedrop = 0.0
            violation_cable = violation_cable_noEV = false
            # Hot inner loop: most of the run time is spent here
            for s = n_segments:-1:1                                             # reverse segment order to accumulate loads & voltage drops towards transformer
                iEV0, iEV1, iEV2, iB, iPV = rindex[s, i, 1], rindex[s, i, 2], rindex[s, i, 3], rindex[s, i, 4], rindex[s, i, 5]   # per-cell combination indexes
                # houses incl. their EV charging (total) and the same houses' household load only (noEV), per class
                tot0, hh0 = house_load(t, s, i, 1, iEV0, nsmall, unitidx, unitsEV1_noEV, unitsEV1_noEV, profilesHH_EV0, profilesHH_EV0, profile_index_EV0, fudge_EV0)
                tot1, hh1 = house_load(t, s, i, 2, iEV1, nsmall, unitidx, unitsEV1, unitsEV1_noEV, profilesHH_EV1, profilesHH_EV1_noEV, profile_index_EV1, fudge_EV1)
                tot2, hh2 = house_load(t, s, i, 3, iEV2, nsmall, unitidx, unitsEV2, unitsEV2_noEV, profilesHH_EV2, profilesHH_EV2_noEV, profile_index_EV2, fudge_EV2)
                loadHH = tot0 + tot1 + tot2
                loadHH_noEV = hh0 + hh1 + hh2
                loadBuildings = buildingload[t, s, iB]                                  # buildings incl. common areas and EV charging
                loadBuildings_noEV = buildingload_noEV[t, s, iB]                        # same buildings, apartments + common areas only
                loadPV = profilesPV_local[t, profile_indexPV[s], iPV] * demandfudgePV[s]

                lineload += af_house * loadHH_noEV + af_apt * loadBuildings_noEV    # accumulate non-EV load & EVload separately along the segments
                EVload += (loadHH - loadHH_noEV) + (loadBuildings - loadBuildings_noEV)
                PVload += loadPV
                load = lineload + EVload - PVload

                # Voltage drop over the cable (EV charging is a pure resistive load, so only lineload in the X term).
                voltagedrop += powerToVoltageCablesX[s] * lineload + powerToVoltageCablesR[s] * load
                s == n_segments && (servicedrop = powerToVoltageService * load)      # service cable of the last branch's customers

                deltaCurrentCable = powerToLineCurrent[s] * abs(load)                               # abs() needed due to PV generation
                max_deltaCurrentCable[s] = max(max_deltaCurrentCable[s], deltaCurrentCable)
                violation_cable = violation_cable || deltaCurrentCable > Cable[s]
                violation_cable_noEV = violation_cable_noEV || powerToLineCurrent[s] * abs(lineload - PVload) > Cable[s]
            end

            # Remaining customers of the transformer
            r = n_segments + 1                                                      # row of the remaining customers
            iEV0, iEV1, iEV2, iB, iPV = rindex[r, i, 1], rindex[r, i, 2], rindex[r, i, 3], rindex[r, i, 4], rindex[r, i, 5]
            tot0, hh0 = house_load(t, r, i, 1, iEV0, nsmall, unitidx, unitsEV1_noEV, unitsEV1_noEV, profilesHH_EV0, profilesHH_EV0, profile_index_EV0, fudge_EV0)
            tot1, hh1 = house_load(t, r, i, 2, iEV1, nsmall, unitidx, unitsEV1, unitsEV1_noEV, profilesHH_EV1, profilesHH_EV1_noEV, profile_index_EV1, fudge_EV1)
            tot2, hh2 = house_load(t, r, i, 3, iEV2, nsmall, unitidx, unitsEV2, unitsEV2_noEV, profilesHH_EV2, profilesHH_EV2_noEV, profile_index_EV2, fudge_EV2)
            loadHH = tot0 + tot1 + tot2
            loadHH_noEV = hh0 + hh1 + hh2
            loadBuildings = buildingload[t, r, iB]                                  # not [end]: buildingload always has 6 segment slots
            loadBuildings_noEV = buildingload_noEV[t, r, iB]
            loadPV = profilesPV_local[t, profile_indexPV[end], iPV] * demandfudgePV[end]

            lineload += af_house * loadHH_noEV + af_apt * loadBuildings_noEV
            EVload += (loadHH - loadHH_noEV) + (loadBuildings - loadBuildings_noEV)
            PVload += loadPV
            load = lineload + EVload - PVload

            total_PV_production_sum += PVload
            total_residential_power_sum += lineload
            total_EV_power_sum += EVload

            V0 = Vn - powerToVoltageTrX * lineload - powerToVoltageTrR * load
            voltage = V0 - voltagedrop - servicedrop

            max_deltaPower = max(max_deltaPower, abs(load))
            violation_transformer = abs(load) > thermalcapTR

            min_voltage = min(min_voltage, voltage)
            max_voltage = max(max_voltage, voltage)

            violation_voltage_low = voltage < lowerVoltage
            violation_voltage_high = voltage > upperVoltage
            violation_any = violation_voltage_low || violation_voltage_high || violation_transformer || violation_cable

            allviolations = (violation_voltage_low, violation_voltage_high, violation_transformer, violation_cable, violation_any)
            viol_days = @view violations_days[dayindex[t], :]
            viol_hours = @view violations_hours[hourindex[t], :]
            viol_days .+= wit .* allviolations                                 # weighted counts (wit = 1: plain counts)
            viol_hours .+= wit .* allviolations

            it_peak = max(it_peak, abs(load))
            it_peak_noEV = max(it_peak_noEV, abs(lineload - PVload))     # same houses and buildings without EV charging
            it_overload += max(0.0, abs(load) - thermalcapTR)
            it_minV = min(it_minV, voltage)
            n_vlow += violation_voltage_low
            n_vhigh += violation_voltage_high
            n_tr += violation_transformer
            n_cable += violation_cable
            n_any += violation_any
            n_tr_noEV += abs(lineload - PVload) > thermalcapTR
            n_cable_noEV += violation_cable_noEV
            run_tr = violation_transformer ? run_tr + 1 : 0
            maxrun_tr = max(maxrun_tr, run_tr)
            run_vlow = violation_voltage_low ? run_vlow + 1 : 0
            maxrun_vlow = max(maxrun_vlow, run_vlow)
        end
        iterstats[i, 1], iterstats[i, 2], iterstats[i, 3], iterstats[i, 4] = it_peak / thermalcapTR, it_peak_noEV / thermalcapTR, it_minV, it_overload / SLOTS_PER_HOUR / 1000.0
        iterstats[i, 5], iterstats[i, 6] = maxrun_tr, maxrun_vlow       # in 15-min steps (averages, not durations)
        iterstats[i, 7], iterstats[i, 8], iterstats[i, 9], iterstats[i, 10], iterstats[i, 11] = n_vlow, n_vhigh, n_tr, n_cable, n_any
        iterstats[i, 12], iterstats[i, 13] = n_tr_noEV, n_cable_noEV
        iterstats[i, 14] = it_peak / max(it_peak_noEV, 1.0)            # increase in peak power in this year (paired; 1 W floor)
        if area_factor_levels > 0                                      # this year's energy sums weighted (fixed levels only)
            total_PV_production_sum = sums_before[1] + wit * (total_PV_production_sum - sums_before[1])
            total_residential_power_sum = sums_before[2] + wit * (total_residential_power_sum - sums_before[2])
            total_EV_power_sum = sums_before[3] + wit * (total_EV_power_sum - sums_before[3])
        end
    end
    violations = dropdims(sum(violations_hours, dims=1), dims=1) / iterations_per_cell
    if area_factor_levels > 0
        iterationstats, levelstats = summarize_levels!(iterstats, iterations_per_cell, af_level_weights, af_level_house, af_level_apt)
    else
        iterationstats, levelstats = summarize_iterations!(view(iterstats, 1:iterations_per_cell, :)), Float64[]
    end

    # Annual residential energy [kWh] (houses + apartments + common areas, excluding EV charging)
    annual_residential_load = (total_residential_power_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0 * transvars.NumberOfTransformers
    annual_EV_load = (total_EV_power_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0 * transvars.NumberOfTransformers   # home charging in houses and buildings [kWh]

    # Common-area energy of the building combinations actually used (same indexes as in the time loop) [kWh]
    common_sum = 0.0
    for i = 1:iterations_per_cell
        c = 0.0
        for s = 1:n_segments
            c += buildingcommon[s, rindex[s, i, 4]]
        end
        c += buildingcommon[n_segments+1, rindex[n_segments+1, i, 4]]
        common_sum += wits[i] * afs_apt[i] * c                          # with the area factor, as in the load (wits: levels)
    end
    annual_common_load = common_sum / iterations_per_cell * transvars.NumberOfTransformers

    annual_PV_production = ((total_PV_production_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0) * transvars.NumberOfTransformers

    tot_PV_installations = sum(PVs_per_branch) * transvars.NumberOfTransformers
    PV_sites = sum((sharePV_HH .* PVs_per_branch_HH) .+ (sharePV_AP .* apt_buildings_per_branch)) * transvars.NumberOfTransformers
    total_EVs = sum(EVs_per_branch) * transvars.NumberOfTransformers
    total_houses = sum(houses_per_branch) * transvars.NumberOfTransformers     # to check that counts match the geodata
    total_apts = sum(apts_per_branch) * transvars.NumberOfTransformers

    # Extra capacity needed to avoid the thermal violations (voltage violations not covered)
    TransformerDemand = TrCap * max(0, max_deltaPower / thermalcapTR - 1)               # kVA (scalar)
    CableDemand = Vn * sqrt(3) * Cable[1:n_segments] .* max.(0, max_deltaCurrentCable ./ Cable[1:n_segments] .- 1)  # W per segment (output: mean)

    return (; violations, TransformerDemand, CableDemand=mean(CableDemand), min_voltage, max_voltage, max_deltaPower=max_deltaPower/thermalcapTR, annual_common_load, annual_residential_load, annual_EV_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs, total_houses, total_apts, iterationstats, area_factor, area_factor_apt, levelstats)
end

"""summarize_iterations!(it)

Per-cell statistics over the simulated years (iterations), from `it` (rows of iterstats, years x 14: peak and no-EV peak
transformer load / thermal capacity, lowest voltage [V], overload energy [kWh per transformer], longest run of
consecutive violating 15-min steps for transformer and undervoltage, violating steps of the 5 violation types,
violating steps of transformer and cable for the same households and buildings without EV charging, per-year increase
in peak power). Columns are reordered in place (quantile!).
Returns (in the order of `iterationnames`): probability of a year with >= 1 violating step (5 types); median and p95
peak, median no-EV peak; median and p05 lowest voltage; mean and p95 overload energy; median and p95 of the longest
run of violating steps among years with that violation (NaN if none), transformer and undervoltage; without EV
charging: probability and mean violating steps per year, transformer and cable; median over the years of the
per-year increase in peak power (peak with EVs / peak of the same households without EVs in the same year)."""
function summarize_iterations!(it)
    iterations = size(it, 1)
    prob = [count(>(0), view(it, :, k)) / iterations for k = 7:11]
    noEV = [count(>(0), view(it, :, 12)) / iterations, count(>(0), view(it, :, 13)) / iterations,
            mean(view(it, :, 12)), mean(view(it, :, 13)), quantile!(view(it, :, 14), 0.5)]
    peak, peak_noEV, minV, overload = view(it, :, 1), view(it, :, 2), view(it, :, 3), view(it, :, 4)
    peakstats = (quantile!(peak, 0.5), quantile!(peak, 0.95), quantile!(peak_noEV, 0.5))
    voltagestats = (quantile!(minV, 0.5), quantile!(minV, 0.05))
    overloadstats = (mean(overload), quantile!(overload, 0.95))
    runstats = Float64[]
    for (col, ncol) in ((5, 9), (6, 7))                     # longest run: transformer, undervoltage (only years with violation)
        runs, n = view(it, :, col), 0
        for i = 1:iterations
            if it[i, ncol] > 0
                n += 1
                runs[n] = runs[i]                           # move the violating years to the front (n <= i)
            end
        end
        vr = view(runs, 1:n)
        append!(runstats, n == 0 ? (NaN, NaN) : (quantile!(vr, 0.5), quantile!(vr, 0.95)))
    end
    return [prob; peakstats...; voltagestats...; overloadstats...; runstats; noEV]
end

# Columns of iterationnames that are means over the years (probabilities, mean overload energy, no-EV probabilities and
# mean violating steps): with fixed levels, their level-weighted mean is the overall value. The others are quantiles
# (or quantiles among years with a violation), which cannot be combined from per-level values.
const additive_iterationcols = [1:5; 11; 17:20]

"""summarize_levels!(iterstats, iterations, weights, fhouse, fapt) -> (overall, perlevel)
Fixed area-factor levels: years in equal consecutive blocks, one per level. perlevel = for each level (level 1 first)
summarize_iterations! of its block (order of iterationnames) followed by the level's weight, house factor and apartment
factor (see levelnames). overall (order of iterationnames) = the level-weighted mean for the additive columns, NaN for
the quantile columns."""
function summarize_levels!(iterstats, iterations, weights, fhouse, fapt)
    nlev = length(weights)
    nblock = iterations ÷ nlev
    perlevel = [summarize_iterations!(view(iterstats, (b-1)*nblock+1:b*nblock, :)) for b = 1:nlev]
    overall = fill(NaN, length(iterationnames))
    for k in additive_iterationcols
        overall[k] = sum(weights[b] * perlevel[b][k] for b = 1:nlev)
    end
    return overall, reduce(vcat, [[perlevel[b]; weights[b]; fhouse[b]; fapt[b]] for b = 1:nlev])
end

"""Names of the per-level columns written with fixed area-factor levels: for each level b, <name>_L<b> for every
iterationname, then af_weight_L<b>, af_house_L<b>, af_apt_L<b> (level weight and factors, the same in every cell)."""
levelnames(nlev) = [Symbol(n, "_L", b) for b = 1:nlev for n in [iterationnames; :af_weight; :af_house; :af_apt]]

const iterationnames = [:prob_voltagelow, :prob_voltagehigh, :prob_transformer, :prob_cable, :prob_any,
                        :peak_med, :peak_p95, :peak_noEV_med, :minV_med, :minV_p05, :overloadE_mean, :overloadE_p95,
                        :run_med_transformer, :run_p95_transformer, :run_med_voltagelow, :run_p95_voltagelow,
                        :prob_transformer_noEV, :prob_cable_noEV, :viol_transformer_noEV, :viol_cable_noEV, :increase_med]
