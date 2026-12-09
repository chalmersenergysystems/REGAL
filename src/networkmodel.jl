# Matlab always rounds ties upward (e.g. 2.5 -> 3), but Julia rounds to the nearest even number according to the ISO standard.
# So let's do it the Matlab way for now, while comparing exact results to the Matlab model. 
roundMAT(x::AbstractFloat) = round(x, RoundNearestTiesUp)
roundMAT(::Type{T}, x::AbstractFloat) where {T<:Integer} = round(T, x, RoundNearestTiesUp)

velander(e, k1, k2) = k1*e + k2*sqrt(e)
velander2(ea, k1a, k2a, eb, k1b, k2b) = k1a*ea + k1b*eb + sqrt(k2a^2*ea + k2b^2*eb)

function networkmodel!(cell, shareEV, iterations_per_cell, preallocated, datasets, params)
    zero_preallocated!(preallocated)
    
    # SECTION 1 - Demand estimation
    celldata = get_celldata(cell, shareEV, datasets)
    demandvars = calc_load_profiles(celldata, params)

    # SECTION 2 - Feeder length calculation
    transvars = optimize_transformers(preallocated, demandvars, celldata, params)
    feedervars = calc_longest_feeder(transvars, celldata)
    branchvars = calc_branch_vectors(feedervars)

    # SECTION 3 - Feeder sizing, capacity, voltage and tripping criteria (voltage and thermal limits)
    cablevars = optimize_cables(preallocated, branchvars, demandvars, transvars, celldata, datasets, params)

    # SECTION 4 - Adding new loads (EV, solar PV etc.)
    violationvars = check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params)
    (; TransformerDemand, CableDemand, min_voltage, max_deltaPower, violations) = violationvars

    (; NumberOfTransformers, customers_per_transformer, TrCap) = transvars
    CustomersPerKm = customers_per_transformer / feedervars.LengthLVPerTransformer
    CustomersCalc = customers_per_transformer * NumberOfTransformers

    (; Cable, nCables, Z_earth) = cablevars
    max_z_earth = maximum(Z_earth)

    return [celldata.pop, celldata.type, branchvars.num_segments, CustomersCalc, celldata.NumberOfCustomers, CustomersPerKm, customers_per_transformer,
            NumberOfTransformers, TrCap, demandvars.avgEnergyCustomer, feedervars.LLVMax, max_z_earth,
            Cable..., nCables..., TransformerDemand, CableDemand, min_voltage, max_deltaPower, violations...]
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
    (; pop, carsperHH, fracAP, apts, houses) = geodata
    carsperHH = carsperHH * shareEV

    # type and cable_length_adjustment are feeder parameters, cable costs are taken from normvardeslistan from EI.se
    type, cable_length_adjustment, CostPerKmLineLV, CostPerKmLineMV = 
        if pop <= 200
            1, 1.0, 177000.0, 512337.0      # rural (0-200)
        elseif pop <= 1000
            2, 0.5, 540000.0, 887790.0      # town (200-1000)
        else
            3, 0.4, 827000.0, 1140746.0     # city (>1000)
        end

    fracHH = 1 - fracAP
    fuse = 6 * fracAP + 16 * fracHH
    NumberOfCustomers = roundMAT(Int, apts + houses)
    
    return (; cell, pop, carsperHH, type, cable_length_adjustment, CostPerKmLineLV, CostPerKmLineMV, fracAP, fracHH,
                NumberOfCustomers, fuse)
end

function calc_load_profiles(celldata, params)
    (; fracAP, fracHH, pop) = celldata
    (; avgEnergyApt, avgEnergyHouseElHeat, avgEnergyHouseOtherHeat,
        lowerPopLimTrMargin, higherPopLimTrMargin, trMarginHighPop, trMarginLowPop) = params
       
    if pop >= 200
        avgEnergyHouse = avgEnergyHouseOtherHeat #lower household load for highly populated areas due to availability of alternative heating 
    elseif pop >= 100
        avgEnergyHouse = avgEnergyHouseElHeat-((avgEnergyHouseElHeat-avgEnergyHouseOtherHeat)/(200-100)*(pop-100))
    else
        avgEnergyHouse = avgEnergyHouseElHeat
    end

    avgEnergyCustomer = fracAP * avgEnergyApt + fracHH * avgEnergyHouse  #kWh #Average annual energy use for one customer

    #Calculate transformer margin - varies depending on population density based on real world transformer data for Sweden
    if pop <= lowerPopLimTrMargin
        trMargin = trMarginLowPop  #higher transformer margin value for low population density
    elseif pop <= higherPopLimTrMargin
        trMargin = trMarginLowPop+((trMarginHighPop-trMarginLowPop)/(higherPopLimTrMargin-lowerPopLimTrMargin)*(pop-lowerPopLimTrMargin)) #transition area between lower and higher population density
    else
        trMargin = trMarginHighPop    #lower transformer margin value for high population density
    end
    
    return (; avgEnergyCustomer, trMargin, avgEnergyHouse)
end

function optimize_transformers(preallocated, demandvars, celldata, params)
    (; ToTCost) = preallocated
    (; NumberOfCustomers) = celldata
    (; TransformerCap, Transformer_Impedance, Z_TransformerR, Z_TransformerX,  k1_Apt, k1_House, k2_Apt, k2_House, avgEnergyApt) = params
    # Iterates over all possible numbers of transformers that can supply each cell and calculate costs
    # of power lines and transformers. Select the cheapest option.
    costview = @view ToTCost[1:NumberOfCustomers, :]
    costview .= Inf

    for ntf = 1:50  # hardcoded max 50 transformers per cell
        totalcost, indexTR = calc_transformer_costs(ntf, celldata, params, demandvars)
        _, customers_per_transformer, initialLoadTR = calc_transformer_stats(ntf, demandvars, celldata, params)
        if !transformer_voltage_ok(customers_per_transformer, initialLoadTR, Z_TransformerR[indexTR], Z_TransformerX[indexTR], ntf, celldata, params)
            totalcost = Inf
        end
        ToTCost[ntf, indexTR] = totalcost
    end

    # Select option with lowest cost.
    NumberOfTransformers, TrSize = Tuple(argmin(costview))     # Tuple() needed because argmin returns a CartesianIndex which doesn't support multiple outputs: x,y = CartesianIndex(1,2)

    TrCap = TransformerCap[TrSize]
    Z_transformer = Transformer_Impedance[TrSize]
    Transformer_R = Z_TransformerR[TrSize]
    Transformer_X = Z_TransformerX[TrSize]
    area_per_transformer, customers_per_transformer, initialLoadTR = calc_transformer_stats(NumberOfTransformers, demandvars, celldata, params)

    return (; NumberOfTransformers, customers_per_transformer, TrCap, TrSize, area_per_transformer, Z_transformer, Transformer_R, Transformer_X, initialLoadTR)
end

function calc_transformer_costs(ntf, celldata, params, demandvars)
    (; fracAP, fracHH, CostPerKmLineLV, CostPerKmLineMV, NumberOfCustomers) = celldata
    (; avgEnergyApt, k1_House, k2_House, k1_Apt, k2_Apt,
        TransformerCap, TransformerCost) = params
    (; trMargin, avgEnergyHouse) = demandvars
    
    # ntf: number of transformers to consider
    customers_per_transformer = roundMAT(Int, NumberOfCustomers / ntf)

    needed_TRcapacity = trMargin * (velander(customers_per_transformer * fracHH * avgEnergyHouse, k1_House, k2_House) +
                            velander(customers_per_transformer * fracAP * avgEnergyApt, k1_Apt, k2_Apt))

    indexTR = searchsortedlast(TransformerCap, needed_TRcapacity, rev=true, lt=(<=))
    indexTR == 0 && return Inf, 1
    TransformerCostArea = TransformerCost[indexTR] * ntf
    
    area_per_transformer = 1 / ntf      # Area per transformer in each 1 km^2 cell
    _customers_per_transformer  = roundMAT(Int, NumberOfCustomers / ntf)

    _dist_between_customers = sqrt(area_per_transformer) / (sqrt(_customers_per_transformer) + 1) + 0.02       # Paper eq 15
    
    dMV = 1 / (sqrt(ntf) + 1)   # Length of medium voltage cables, Paper eq 16 (also see below)
    if isodd(roundMAT(sqrt(_customers_per_transformer)))
        n = _customers_per_transformer - 1
    else
        n = _customers_per_transformer + sqrt(_customers_per_transformer) - 2
    end
    
    if roundMAT(sqrt(ntf)) == 1
        nMV = 0.5
    elseif isodd(roundMAT(sqrt(ntf)))
        nMV = ntf - 1.0
    else
        nMV = ntf + sqrt(ntf) - 2.0
    end

    LengthLVPerTransformer = n * _dist_between_customers
    LengthMV = nMV * dMV                # Paper eq 16 (also see above)
    MV_cost = LengthMV * CostPerKmLineMV                        # Medium-voltage costs
    LV_cost = ntf * LengthLVPerTransformer * CostPerKmLineLV    # Low-voltage costs
    
    LineCost = LV_cost + MV_cost
    
    return TransformerCostArea + LineCost, indexTR
end

function calc_transformer_stats(NumberOfTransformers, demandvars, celldata, params)
    (; avgEnergyCustomer, avgEnergyHouse) = demandvars
    (; NumberOfCustomers, fracHH, fracAP) = celldata
    (; k1_House, k2_House, k1_Apt, k2_Apt, avgEnergyApt) = params

    area_per_transformer = 1 / NumberOfTransformers   # Area per transformer (a "subcell")

    customers_per_transformer = roundMAT(Int, NumberOfCustomers / NumberOfTransformers)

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
    # Special cases for 1 or 2 customers per transformer
    if customers_per_transformer == 1
        LLVMax = 0.1                                    # eq 19 in the paper
        dist_between_customers, n, customers_per_feeder = LLVMax, 1, 1
    elseif customers_per_transformer == 2
        LLVMax = cable_length_adjustment * sqrt(area_per_transformer) / 4 + 0.02        # eq 20 in the paper
        dist_between_customers, n, customers_per_feeder = LLVMax, 2, 2
    else
        n = roundMAT(Int, sqrt(customers_per_transformer))
        customers_per_feeder = roundMAT(Int, customers_per_transformer / 4)
        if n == 2
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / n
            LLVMax = dist_between_customers
            customers_per_feeder = 2
        else
            LLVMax = cable_length_adjustment * sqrt(area_per_transformer) * (n - 1)/n + 0.02     # eq 18 in the paper
            dist_between_customers = cable_length_adjustment * sqrt(area_per_transformer) / sqrt(customers_per_transformer)    # moved from above, this is where it is relevant

        end
    end
    LengthLVPerTransformer = customers_per_transformer * dist_between_customers

    return (; LLVMax, dist_between_customers, n, customers_per_feeder, LengthLVPerTransformer)
end

"calc_branch_vectors(n, customers_per_feeder): create branch vectors m and customers_per_branch according to this pattern: n = 11 => m = [2, 2, 2, 2, 3], n = 8 => m = [2, 2, 4], n = 5 => m = [2, 3]." 
function calc_branch_vectors(feedervars)
    (; n, customers_per_feeder, dist_between_customers) = feedervars
    # Set number of branches based on number of customers per low-voltage grid. 
    num_segments = n in (3,4) ? 2 : clamp((n-1) ÷ 2, 1, 5)    # number of branches
    # Distribute customers between different cable branches
    initial_customers_per_branch = roundMAT(Int, customers_per_feeder/num_segments)
    customers_per_branch = fill(initial_customers_per_branch, num_segments)
    
    # Distribute remaining customers after even distribution (one extra per branch until no more customers remain)
    remainingCustomersPerFeeder = customers_per_feeder - num_segments * initial_customers_per_branch
    customers_per_branch[1:remainingCustomersPerFeeder] .+= 1

    # Calculate segment lengths by dividing length of longest feeder with the number of segments, then make vector with lengths, one for each segment
    segment_length = (n - 1) * dist_between_customers * 1000 / num_segments

    return (; num_segments, customers_per_branch=reverse(customers_per_branch), segment_length)        # probably remove reverse() for customers_per_branch?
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
        fuse_ppc, max_cable_length = calc_fuse_and_impedance(ix, current_ppc, sum_Z_earth, params)
        max_cable_length <= segment_length && return false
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

function calc_fuse_and_impedance(cable_index, current_ppc, sum_Z_loop, params)
    (; targetFuseRatings, fuses_tripping_size, tripping_factor, Ufn, targetLineImpedance) = params
    index = searchsortedfirst(targetFuseRatings, current_ppc)
    fuse_ppc, fuse_tripping_current = targetFuseRatings[index], fuses_tripping_size[index]
    ZmaxThick = tripping_factor * Ufn / fuse_tripping_current
    max_cable_length = (ZmaxThick - sum_Z_loop) / targetLineImpedance[cable_index]
    return fuse_ppc, max_cable_length   # max_cable_length is now a scalar!
end

"Calculate the initial voltage drop at the transformer."
function calc_initial_voltage_drop(transvars, params)
    (; Transformer_R, Transformer_X, initialLoadTR) = transvars
    (; PowerFactorX, Vn, PowerFactor) = params
    
    return  initialLoadTR * (Transformer_R + Transformer_X * PowerFactorX) * PowerFactor * 1000/ Vn
end

function check_violations!(preallocated, celldata, branchvars, cablevars, transvars, iterations_per_cell, datasets, params)
    (; random_index_100, violations_days, violations_hours) = preallocated
    (; fracHH, fracAP, carsperHH) = celldata
    (; customers_per_branch) = branchvars
    (; cable_R, cable_X, nCables, Cable) = cablevars
    (; customers_per_transformer, Transformer_R, Transformer_X, TrCap) = transvars
    (; profilesHH, profilesAP, profilesEV, hourindex, dayindex) = datasets
    (; ChargePower, Vn, PowerFactorX, voltageLimit, thermallimit, profilenumbers) = params

    len_t, n_segments = size(profilesHH, 1), length(customers_per_branch)                         # throw away EV coincidences for day 366

    remaining_customers = customers_per_transformer - sum(customers_per_branch)                     # customers in other branches that connect to the same transformer
    push!(customers_per_branch, remaining_customers)                                              # add remaining_customers to index 6 of customers_per_branch (to reuse some of the code instead of duplicating it for extra customers)

    EVs_per_segment = ceil.(Int, carsperHH * customers_per_branch)                                # (5,)
    evchargepower = EVs_per_segment * ChargePower                               # (5,)

    len_p = min(size(profilesHH, 2), size(profilesAP, 2))
    profile_index = min.(len_p, searchsortedfirst.(Ref(profilenumbers), customers_per_branch))    # for both HH and AP (weighted with fracAP later)
    profile_indexEV = min.(size(profilesEV, 2), searchsortedfirst.(Ref(profilenumbers), EVs_per_segment))
    demandfudge = customers_per_branch ./ profilenumbers[profile_index]

    # Precalculate coefficients for the inner loop.                                  
    powerToVoltageTrX, powerToVoltageTrR = Transformer_X*PowerFactorX/Vn, Transformer_R/Vn
    powerToVoltageCablesX, powerToVoltageCablesR = cable_X * PowerFactorX/Vn, cable_R/Vn                                     # (5,)
    powerToLineCurrent = (1 / Vn / sqrt(3)) ./ nCables
    thermalcapTR = TrCap * 1000 * thermallimit
    lowerVoltage, upperVoltage = Vn * voltageLimit.lower, Vn * voltageLimit.upper

    max_deltaPower, min_voltage, max_deltaCurrentCable = -Inf, Inf, fill(-Inf, n_segments)

    @fastmath @inbounds for i = 1:iterations_per_cell
        for t = 1:len_t
            voltagedrop = lineload = EVload = load = 0.0
            violation_cable = false
            # Most program time spent in this "hot inner loop". Do everything to make it fast!
            for s = n_segments:-1:1                                             # reverse segment order to accumulate loads & voltage drops towards transformer
                iHH, iAP, iEV = @view random_index_100[s, i, :]                 # prerandomized indexes 1..100
                loadHH = profilesHH[t, profile_index[s], iHH] * demandfudge[s]
                loadAP = profilesAP[t, profile_index[s], iAP] * demandfudge[s]
                loadEV = profilesEV[t, profile_indexEV[s], iEV] * evchargepower[s]

                lineload += fracHH*loadHH + fracAP*loadAP                       # Accumulate lineload & EVload separately along the segments
                EVload += loadEV 
                load = lineload + EVload

                # Calculate voltage drop over the cable (EV charging is a pure resistive load).
                voltagedrop += powerToVoltageCablesX[s] * lineload + powerToVoltageCablesR[s] * load

                # Calculate power demand in cable.
                deltaCurrentCable = powerToLineCurrent[s] * load
                max_deltaCurrentCable[s] = max(max_deltaCurrentCable[s], deltaCurrentCable)
                violation_cable = violation_cable || deltaCurrentCable > Cable[s]
            end

            # finally get random profiles for load from the remaining customers of the transformer, stored in index 6 (end)
            iHH, iAP, iEV = @view random_index_100[end, i, :]                 # prerandomized indexes 1..100
            loadHH = profilesHH[t, profile_index[end], iHH] * demandfudge[end]
            loadAP = profilesAP[t, profile_index[end], iAP] * demandfudge[end]
            loadEV = profilesEV[t, profile_indexEV[end], iEV] * evchargepower[end]

            lineload += fracHH*loadHH + fracAP*loadAP
            EVload += loadEV
            load = lineload + EVload

            V0 = Vn - powerToVoltageTrX * lineload - powerToVoltageTrR * load
            voltage = V0 - voltagedrop

            # Calculate power demand on transformer.
            max_deltaPower = max(max_deltaPower, load)
            violation_transformer = load > thermalcapTR

            min_voltage = min(min_voltage, voltage)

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

    # Calculate how much extra power the violations require (e.g. what is needed to avoid them), and how long duration
    # this occurs over (in 10 min blocks). This can be used to identify reinforcements. VOLTAGE VIOLATIONS ARE NOT COVERED.
    TransformerDemand = TrCap * max(0, max_deltaPower / thermalcapTR - 1)               # kVA (scalar)
    CableDemand = Vn * sqrt(3) * Cable[1:n_segments] .* max.(0, max_deltaCurrentCable ./ Cable[1:n_segments] .- 1)  # W (5,)

    return (; violations, TransformerDemand, CableDemand=mean(CableDemand), min_voltage, max_deltaPower=max_deltaPower/thermalcapTR)
end
