velander(e, k1, k2) = k1*e + k2*sqrt(e)
velander2(ea, k1a, k2a, eb, k1b, k2b) = k1a*ea + k1b*eb + sqrt(k2a^2*ea + k2b^2*eb)

function networkmodel!(cell, shareEV, sharePV_HH, sharePV_AP, iterations_per_cell, preallocated, datasets, params)
    zero_preallocated!(preallocated)
    
    # SECTION 1 - Get cell-dependent data and estimate average household demand
    celldata = get_celldata(cell, shareEV, datasets)
    demandvars = estimate_demands(celldata, params)

    # SECTION 2 - Decides number of transformers.
    transvars = optimize_transformers(preallocated, demandvars, celldata, params)

    # SECTION 3 - Decides lengths of cables and distributes customers.
    feedervars = calc_longest_feeder(transvars, celldata)
    branchvars = calc_branch_vectors(feedervars)

    # SECTION 4 - Decide cable capacity using heuristic and check all cable criteria
    cablevars = optimize_cables(preallocated, branchvars, demandvars, transvars, celldata, datasets, params)

    # SECTION 5 - Add new loads, check all violations (EV, solar PV etc.)
    violationvars = add_loads_check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params, sharePV_HH, sharePV_AP)
    (; TransformerDemand, CableDemand, min_voltage, max_voltage, max_deltaPower, violations, annual_common_load, annual_residential_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs) = violationvars

    (; NumberOfTransformers, customers_per_transformer, TrCap) = transvars
    CustomersPerKm = customers_per_transformer / feedervars.LengthLVPerTransformer
    CustomersCalc = customers_per_transformer * NumberOfTransformers

    (; Cable, nCables, Z_earth) = cablevars
    max_z_earth = maximum(Z_earth)

    return [celldata.pop, celldata.type, branchvars.num_segments, CustomersCalc, celldata.NumberOfCustomers, CustomersPerKm, customers_per_transformer,
            NumberOfTransformers, TrCap, demandvars.avgEnergyCustomer, branchvars.segment_length, max_z_earth,
            Cable..., nCables..., TransformerDemand, CableDemand, min_voltage, max_voltage, max_deltaPower, annual_common_load, annual_residential_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs, violations...]
end

function zero_preallocated!(preallocated)
    (; ToTCost, violations_days, violations_hours, cablevars) = preallocated
    (; cable_R, cable_X, nCables, ixCable, Cable, Z_earth) = cablevars
    fill!(ToTCost, 0.0)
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
    (; pop, carsperHH, fracAP, apts, houses, gridarea, apt_buildings, avg_roof_area, region) = geodata
    carsperHH = carsperHH * shareEV

    # Avoid division by zero and cap unrealistic outliers (e.g., max 150 apts per building)
    max_apts_per_building = 150.0
    avg_apts_per_building = apt_buildings > 0 ? min(apts / apt_buildings, max_apts_per_building) : 0.0

    # type is city/urban/rural, cable_length_adjustment is an adjustment factor dependent on population density
    # (rough estimate from calibration data), cable costs are taken from normvardeslistan from EI.se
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
    
    return (; cell, pop, gridarea, carsperHH, type, cable_length_adjustment, CostPerKmLineLV, CostPerKmLineMV, fracAP, fracHH,
                NumberOfCustomers, fuse, avg_apts_per_building, avg_roof_area, region)
end

function estimate_demands(celldata, params)
    (; fracAP, fracHH, pop) = celldata
    (; avgEnergyApt, avgEnergyHouse,
        lowerPopLimTrMargin, higherPopLimTrMargin, trMarginHighPop, trMarginLowPop) = params

    avgEnergyCustomer = fracAP * avgEnergyApt + fracHH * avgEnergyHouse  # [kWh] Average annual energy use for one customer

    # Calculate transformer margin - varies depending on population density based on real world transformer data for Sweden
    if pop <= lowerPopLimTrMargin
        trMargin = trMarginLowPop   # higher transformer margin value for low population density
    elseif pop <= higherPopLimTrMargin
        trMargin = trMarginLowPop + (trMarginHighPop-trMarginLowPop)/(higherPopLimTrMargin-lowerPopLimTrMargin)*(pop-lowerPopLimTrMargin)   # transition area between lower and higher population density
    else
        trMargin = trMarginHighPop  # lower transformer margin value for high population density
    end
    
    return (; avgEnergyCustomer, trMargin)
end

function optimize_transformers(preallocated, demandvars, celldata, params)
    (; ToTCost) = preallocated
    (; NumberOfCustomers) = celldata
    (; TransformerCap, Transformer_Impedance, Z_TransformerR, Z_TransformerX) = params
    # Iterates over all possible numbers of transformers that can supply each cell and calculate costs
    # of power lines and transformers. Select the cheapest option.
    costview = @view ToTCost[1:NumberOfCustomers, :]
    costview .= Inf

    for ntf = 1:50  # hardcoded max 50 transformers per cell
        totalcost, indexTR = calc_transformer_costs(ntf, celldata, params, demandvars)
        _, customers_per_transformer, initialLoadTR = calc_transformer_stats(ntf, celldata, params)
        if !transformer_voltage_ok(customers_per_transformer, initialLoadTR, Z_TransformerR[indexTR], Z_TransformerX[indexTR], ntf, celldata, params)
            totalcost = Inf
        end
        ToTCost[ntf, indexTR] = totalcost
    end

    # Select option with lowest cost.
    NumberOfTransformers, TrSize = Tuple(argmin(costview))     # Tuple() needed because argmin returns a CartesianIndex which doesn't support multiple outputs: x,y = CartesianIndex(1,2)
    NumberOfTransformers == 50 && @warn "NumberOfTransformers hits the hardcoded maximum (50)."

    # Get transformer parameters for the selected option
    TrCap = TransformerCap[TrSize]                      
    Z_transformer = Transformer_Impedance[TrSize]
    Transformer_R = Z_TransformerR[TrSize]
    Transformer_X = Z_TransformerX[TrSize]
    area_per_transformer, customers_per_transformer, initialLoadTR = calc_transformer_stats(NumberOfTransformers, celldata, params)

    return (; NumberOfTransformers, customers_per_transformer, TrCap, TrSize, area_per_transformer, Z_transformer, Transformer_R, Transformer_X, initialLoadTR)
end

function calc_transformer_costs(ntf, celldata, params, demandvars)
    (; fracAP, fracHH, CostPerKmLineLV, CostPerKmLineMV, NumberOfCustomers) = celldata
    (; avgEnergyHouse, avgEnergyApt, k1_House, k2_House, k1_Apt, k2_Apt, TransformerCap, TransformerCost) = params
    (; trMargin) = demandvars
    
    # ntf: number of transformers to consider
    customers_per_transformer = round(Int, NumberOfCustomers / ntf)

    needed_TRcapacity = trMargin * (velander(customers_per_transformer * fracHH * avgEnergyHouse, k1_House, k2_House) +
                            velander(customers_per_transformer * fracAP * avgEnergyApt, k1_Apt, k2_Apt))

    indexTR = searchsortedlast(TransformerCap, needed_TRcapacity, rev=true, lt=(<=))
    indexTR == 0 && return Inf, 1
    TransformerCostArea = TransformerCost[indexTR] * ntf
    
    _area_per_transformer = 1 / ntf      # Area supplied per transformer in each 1 km^2 cell
    _customers_per_transformer  = round(Int, NumberOfCustomers / ntf)

    # Paper eq 15. Rough general estimate here, done properly in calc_longest_feeder() below.
    _dist_between_customers = sqrt(_area_per_transformer) / (sqrt(_customers_per_transformer) + 1) + 0.02
    
    # The following is very similar to nMV equations below, follows from the Manhattan geometry.
    # When odd, the transformer blocks a central customer.
    # When even, need to add extra lengths for the first smaller "ring" of customers around the transformer.
    if isodd(round(sqrt(_customers_per_transformer)))    
        _customers_supplied = _customers_per_transformer - 1
    else
        _customers_supplied = _customers_per_transformer + sqrt(_customers_per_transformer) - 2
    end
    
    if round(sqrt(ntf)) == 1    # equivalently ntf <= 2
        nMV = 0.5
    elseif isodd(round(sqrt(ntf)))
        nMV = ntf - 1.0
    else
        nMV = ntf + sqrt(ntf) - 2.0
    end
    
    LengthLVPerTransformer = _customers_supplied * _dist_between_customers
    LengthMV = nMV / (sqrt(ntf) + 1)        # Paper eq 16 (but not the same)
    MV_cost = LengthMV * CostPerKmLineMV                        # Medium-voltage cable costs, MV assumed 10-20 kV
    LV_cost = ntf * LengthLVPerTransformer * CostPerKmLineLV    # Low-voltage cable costs
    
    LineCost = LV_cost + MV_cost
    
    return TransformerCostArea + LineCost, indexTR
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
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / customers_per_side
            customers_per_feeder = 2    # not same as customers_per_feeder = (1, 1, 1, 2) for values of customers_per_transformer above
        else
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / sqrt(customers_per_transformer)
        end
    end
    LengthLVPerTransformer = customers_per_transformer * dist_between_customers

    return (; dist_between_customers, customers_per_side, customers_per_feeder, LengthLVPerTransformer)
end

"calc_branch_vectors(customers_per_side, customers_per_feeder): create branch vectors m and customers_per_branch according to this pattern: customers_per_side = 11 => m = [2, 2, 2, 2, 3], customers_per_side = 8 => m = [2, 2, 4], customers_per_side = 5 => m = [2, 3]." 
function calc_branch_vectors(feedervars)
    (; customers_per_side, customers_per_feeder, dist_between_customers) = feedervars
    # Set number of branches/segments based on number of customers per low-voltage grid. 
    num_segments = customers_per_side in (3,4) ? 2 : clamp((customers_per_side-1) ÷ 2, 1, 5)    # number of branches/segments
    # Distribute customers between different cable branches
    initial_customers_per_branch = round(Int, customers_per_feeder/num_segments)   
    customers_per_branch = fill(initial_customers_per_branch, num_segments)     # start with an even distribution of customers per branch
    
    # Distribute remaining customers after even distribution (one extra per branch until no more customers remain)
    remainingCustomersPerFeeder = customers_per_feeder - num_segments * initial_customers_per_branch
    customers_per_branch[1:remainingCustomersPerFeeder] .+= 1

    # Calculate segment lengths by dividing length of longest feeder with the number of segments, then make vector with lengths, one for each segment
    segment_length = (customers_per_side - 1) * dist_between_customers * 1000 / num_segments    # [m]

    return (; num_segments, customers_per_branch=reverse(customers_per_branch), segment_length)
end

# Generate combinations of "parallel" cables, ensuring that the segments in each row are in descending order
# (i.e. more cables closer to the transformer). Sort the rows by increasing total number of cables.
function parallel_cable_combinations(max_parallel, nsegments)
    combos = with_replacement_combinations(max_parallel:-1:1, nsegments)    # reverse order so more cables are closer to the transformer
    return sort(collect(combos), by=sum)
end

# New heuristic to optimize number of cables per segment and cable capacities by checking all criteria at once.
# In steps 1-2 we minimize the number of "parallel" cables per segment needed (assuming max cable capacity
# everywhere), then in step 3 we check how far cable capacities can be reduced, one segment at a time.
function optimize_cables(preallocated, branchvars, demandvars, transvars, celldata, datasets, params)
    (; cablevars) = preallocated
    (; nCables, ixCable, Cable) = cablevars
    (; num_segments) = branchvars
    (; CableCapacity) = params

    # Step 1. The full cablecombos dataset has 42504 combinations, so first we reduce the number of combinations
    # we need to check by first setting a ceiling for how many parallel cables are needed. Assume cable capacity
    # is 230A in all segments (index 7), then check nCables = [1,1,1,1,1], [2,2,2,2,2], ... [20,20,20,20,20]
    # until feasible. The result is max_parallel, available in the next step in nCables[1].
    ixCable[1:num_segments] .= length(CableCapacity)
    for max_parallel = 1:20
        nCables[1:num_segments] .= max_parallel
        ok = check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
        ok && break
    end

    # Step 2. Check all combinations of nCables up to max_parallel, still assuming all cables are 230A.
    # cablecombos is a vector of vectors containing all combinations of nCables for a given max_parallel.
    # By design the number of cables always decreases or is constant as we go outwards from the transformer.
    # The combinations are sorted by total number of cables, so we choose the first feasible one.
    combos = datasets.cablecombos[nCables[1]]
    for cables in combos
        nCables[1:num_segments] .= cables[1:num_segments]
        ok = check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
        ok && break
    end

    # Step 3. Reduce cable capacities segment by segment, from the last segment inwards towards the transformer.
    # Ensure that total capacity (nCables * CableCapacity) always increases as we go inwards. When we reach
    # the innermost segment, start over again from the last segment until no further improvements are made.
    while true
        segment_improved = false
        for i = num_segments:-1:1
            ixCable[i] == 1 && continue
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
    # One final run to ensure that variables are updated with the final values.
    check_cable_criteria!(cablevars, branchvars, demandvars, transvars, celldata, params)
    Cable[1:num_segments] .= CableCapacity[ixCable[1:num_segments]]

    return cablevars
end

# Efficiently check all cable criteria at once, given vectors of number of cables per segment and capacity indexes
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

    return true
end

function calc_line_current(customers_ppc, demandvars, celldata, params)
    (; avgEnergyCustomer) = demandvars
    (; k1_House, k2_House, Ufn) = params

    coincidence = velander(customers_ppc * avgEnergyCustomer, k1_House, k2_House) / (customers_ppc * velander(avgEnergyCustomer, k1_House, k2_House))
    current_ppc = coincidence * celldata.fuse * customers_ppc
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

function add_loads_check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params, sharePV_HH, sharePV_AP)
    (; random_index_100, violations_days, violations_hours) = preallocated
    (; fracHH, fracAP, carsperHH, gridarea, avg_apts_per_building, avg_roof_area, region) = celldata
    (; customers_per_branch) = branchvars
    (; cable_R, cable_X, nCables, Cable) = cablevars
    (; customers_per_transformer, Transformer_R, Transformer_X, TrCap) = transvars
    (; profilesHH, profilesAP, profiles_evs, profilesPV, profileCommonArea, hourindex, dayindex) = datasets
    (; Vn, PowerFactorX, voltageLimit, thermallimit, profilenumbers, energy_per_building, energy_extra_per_apt) = params

    profile_lookup = (length(profiles_evs) > 1 ? gridarea : 1)  # if profiles_evs has length 1 then the scenario does not have data for gridareas
    profilesEV = profiles_evs[profile_lookup]
    profilesPV_local = profilesPV[Symbol(region)]

    len_t, n_segments = size(profilesHH, 1), length(customers_per_branch)           # throw away EV coincidences for day 366

    remaining_customers = customers_per_transformer - sum(customers_per_branch)     # customers in other branches that connect to the same transformer
    push!(customers_per_branch, remaining_customers)                                # add remaining_customers to index 6 of customers_per_branch (to reuse some of the code instead of duplicating it for extra customers)

    EVs_per_branch = ceil.(Int, carsperHH * customers_per_branch)                   # (5,) 

    apts_per_branch = fracAP .* customers_per_branch
    apt_buildings_per_branch = avg_apts_per_building > 0 ? (apts_per_branch ./ avg_apts_per_building) : zeros(length(customers_per_branch))

    apt_roof_utilization = 0.6  # Assume only 60% of an apt complex roof is usable

    usable_apt_roof_area = avg_roof_area * apt_roof_utilization
    
    PVs_per_branch_AP = (apt_buildings_per_branch .* usable_apt_roof_area) ./ 50.0   # assume 50m^2 needed per PV installation
    
    PVs_per_branch_HH = fracHH .* customers_per_branch

    # Calculate number of PV installations per segment (Houses + Apartments)
    PVs_per_branch = (sharePV_HH .* PVs_per_branch_HH) .+ (sharePV_AP .* PVs_per_branch_AP)

    # Common-area electricity (elevators, stairwell lighting, ventilation), scaled per branch by number of apartment buildings it contains
    common_el_per_branch = (energy_per_building .+ energy_extra_per_apt * avg_apts_per_building) .* apt_buildings_per_branch   # [kWh/year]
    commonload_scale = common_el_per_branch .* (1000 * SLOTS_PER_HOUR) # [W]
    len_p = min(size(profilesHH, 2), size(profilesAP, 2))
    profile_index = min.(len_p, searchsortedfirst.(Ref(profilenumbers), customers_per_branch))    # for both HH and AP (weighted with fracAP later)
    profile_indexEV = min.(size(profilesEV, 2), searchsortedfirst.(Ref(profilenumbers), EVs_per_branch))
    demandfudge = customers_per_branch ./ profilenumbers[profile_index]

    # Find correct PV profile index and calculate fudge factor
    profile_indexPV = min.(size(profilesPV_local, 2), searchsortedfirst.(Ref(profilenumbers), PVs_per_branch))
    demandfudgePV = PVs_per_branch ./ profilenumbers[profile_indexPV]

    # Precalculate coefficients for the inner loop.                                  
    powerToVoltageTrX, powerToVoltageTrR = Transformer_X*PowerFactorX/Vn, Transformer_R/Vn              # Precalculate relationship between load and voltage drop for transformer (To be used to calculate voltage drops and check voltage limit)
    powerToVoltageCablesX, powerToVoltageCablesR = cable_X * PowerFactorX/Vn, cable_R/Vn                # (5,)  Precalculate relationship between load and voltage drop for cables (To be used to calculate voltage drops and check voltage limit)
    powerToLineCurrent = (1 / Vn / sqrt(3)) ./ nCables                                                  # (5,)  Precalculate relationship between load and line current for cables (To be used to check cable thermal limits)
    thermalcapTR = TrCap * 1000 * thermallimit                                                          # [W]  Transformer thermal limit
    lowerVoltage, upperVoltage = Vn * voltageLimit.lower, Vn * voltageLimit.upper                       # [V]  Voltage limits  

    max_deltaPower, min_voltage, max_voltage, max_deltaCurrentCable = -Inf, Inf, -Inf, fill(-Inf, n_segments)
    total_PV_production_sum = 0.0 
    total_residential_power_sum = 0.0
    total_common_power_sum = 0.0

    @fastmath @inbounds for i = 1:iterations_per_cell
        for t = 1:len_t
            voltagedrop = lineload = EVload = PVload = load = commonload = 0.0
            violation_cable = false
            # Most program time spent in this "hot inner loop". Do everything to make it fast!
            for s = n_segments:-1:1                                             # reverse segment order to accumulate loads & voltage drops towards transformer
                iHH, iAP, iEV, iPV = @view random_index_100[s, i, :]                 # prerandomized indexes 1..100
                loadHH = profilesHH[t, profile_index[s], iHH] * demandfudge[s]
                loadAP = profilesAP[t, profile_index[s], iAP] * demandfudge[s]
                loadCommon = profileCommonArea[t] * commonload_scale[s]
                loadPV = profilesPV_local[t, profile_indexPV[s], iPV] * demandfudgePV[s]
                loadEV = profilesEV[t, profile_indexEV[s], iEV] * EVs_per_branch[s]

                lineload += fracHH*loadHH + fracAP*loadAP + loadCommon                      # Accumulate lineload & EVload separately along the segments
                EVload += loadEV  
                PVload += loadPV                 
                commonload += loadCommon                             
                load = lineload + EVload - PVload

                # Calculate voltage drop over the cable (again, EV charging is a pure resistive load).
                voltagedrop += powerToVoltageCablesX[s] * lineload + powerToVoltageCablesR[s] * load

                # Calculate power demand in cable.
                deltaCurrentCable = powerToLineCurrent[s] * abs(load)                               # abs() needed due to PV generation 
                max_deltaCurrentCable[s] = max(max_deltaCurrentCable[s], deltaCurrentCable)
                violation_cable = violation_cable || deltaCurrentCable > Cable[s]
            end

            # finally get random profiles for load from the remaining customers of the transformer
            iHH, iAP, iEV, iPV = @view random_index_100[end, i, :]                 # prerandomized indexes 1..100
            loadHH = profilesHH[t, profile_index[end], iHH] * demandfudge[end]
            loadAP = profilesAP[t, profile_index[end], iAP] * demandfudge[end]
            loadCommon = profileCommonArea[t] * commonload_scale[end]
            loadPV = profilesPV_local[t, profile_indexPV[end], iPV] * demandfudgePV[end]
            loadEV = profilesEV[t, profile_indexEV[end], iEV] * EVs_per_branch[end]

            lineload += fracHH*loadHH + fracAP*loadAP + loadCommon
            EVload += loadEV
            PVload += loadPV
            commonload += loadCommon
            load = lineload + EVload - PVload

            total_PV_production_sum += PVload 
            total_residential_power_sum += lineload
            total_common_power_sum += commonload

            V0 = Vn - powerToVoltageTrX * lineload - powerToVoltageTrR * load
            voltage = V0 - voltagedrop

            # Calculate power demand on transformer.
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
            viol_days .+= allviolations
            viol_hours .+= allviolations
        end
    end
    violations = dropdims(sum(violations_hours, dims=1), dims=1) / iterations_per_cell

    # Calculate annual residential energy in kWh
    annual_residential_load = (total_residential_power_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0 * transvars.NumberOfTransformers

    annual_common_load = (total_common_power_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0 * transvars.NumberOfTransformers
    
    annual_PV_production = ((total_PV_production_sum / iterations_per_cell) / SLOTS_PER_HOUR / 1000.0) * transvars.NumberOfTransformers
    
    tot_PV_installations = sum(PVs_per_branch) * transvars.NumberOfTransformers
    PV_sites = sum((sharePV_HH .* PVs_per_branch_HH) .+ (sharePV_AP .* apt_buildings_per_branch)) * transvars.NumberOfTransformers
    total_EVs = sum(EVs_per_branch) * transvars.NumberOfTransformers

    # Calculate how much extra capacity the violations require (e.g. what is needed to avoid them) VOLTAGE VIOLATIONS ARE NOT COVERED.
    TransformerDemand = TrCap * max(0, max_deltaPower / thermalcapTR - 1)               # kVA (scalar)
    CableDemand = Vn * sqrt(3) * Cable[1:n_segments] .* max.(0, max_deltaCurrentCable ./ Cable[1:n_segments] .- 1)  # W (5,)

    return (; violations, TransformerDemand, CableDemand=mean(CableDemand), min_voltage, max_voltage, max_deltaPower=max_deltaPower/thermalcapTR, annual_common_load, annual_residential_load, annual_PV_production, tot_PV_installations, PV_sites, total_EVs)
end
