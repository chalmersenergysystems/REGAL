using DataFrames, HDF5, H5Zzstd, Statistics, Dates

export readdatasets, getparams

"""readdatasets(selectcells="all"): Read large input datasets from $DATAFOLDER folder to a NamedTuple."""
function readdatasets(selectcells="all", profilename="", cellids=Int[])
    dfgeo = readgeodata(selectcells, "", cellids)
    
    profilesHH, profilesAP = loadHDF5("profile_aggregations_households", "HH", "AP")
    profiles_evs = loadHDF5("profile_aggregations_EV_$profilename")
    profilesPV = loadHDF5("profile_aggregations_PV") 
    profileCommonArea = Float32.(CSV.read("$DATAFOLDER/common_area_profile_normalized.csv", DataFrame).shape)   # single 35040-row shape, fractions summing to 1.0

    # Store index lookups for hour of day and day of year (assume not a leapyear and first period at midnight)
    # year = len_coin == 52560 ? 2021 : 2020
    year = 2021     # Hardcode year to non-leapyear to avoid leapyear issues (we'll toss away data for day 366 later)
    timeperiods = DateTime(year):Minute(INTERVAL):DateTime(year+1)-Minute(1)
    hourindex = hour.(timeperiods) .+ 1
    dayindex = dayofyear.(timeperiods)

    allcablecombos = parallel_cable_combinations(20, 5)         # all combinations of up to 20 parallel cables in 5 segments
    cmax = maximum.(allcablecombos)
    cablecombos = [allcablecombos[cmax .== i] for i = 1:20]     # store them in a vector indexed by max number of cables in a segment

    return (; dfgeo, profilesHH, profilesAP, profiles_evs, profilesPV, profileCommonArea, hourindex, dayindex, selectcells, profilename, cablecombos)
end

"getparams(voltagelevel, transformersize): Read all input parameters into a convenient NamedTuple for passing numerical data around."
function getparams(voltagelevel, transformersize)
    # Control parameters
    Zgrid = [0.3, 0.4, 0.55][voltagelevel]
    RXratio = [0.5, 2, 5][voltagelevel]
    voltageLimit = (lower = [0.9, 0.95, 0.95][voltagelevel], upper = [1.1, 1.05, 1.05][voltagelevel])
    thermallimit = [0.8, 1, 1.2][voltagelevel]
    factor = [1, 1, 1.4][voltagelevel]    # EnergyScaleFactor

    Xgrid = Zgrid / sqrt(1 + RXratio^2)
    Rgrid = Xgrid * RXratio

    # Transformer sizing    
    lowerPopLimTrMargin = 50 #Upper population limit for using low population Transformer margin value
    higherPopLimTrMargin = 500 #Lower population limit for starting to use high population Transformer margin value
    trMarginHighPop = 1.5 # transformer margin in high population areas
    trMarginLowPop = 1.5 # transformer margin in low population areas

    # Parameters originally defined in network_model_EV.m 
    Design_Z = 0.65         # Maximum earth loop impedance in Swedish distribution grids
    Design_voltage = (lower=0.95, upper=1.05)    # Design voltage

    AptBuilding_share = 1.25                # https://www.sciencedirect.com/science/article/pii/S0378778811005019#fig0010
    avgEnergyHouse = factor * 18.558 * 1000   # Average annual electricity consumption for house in Sweden with direct electric heating, Zimmermann, 18.558 familj m eluppvärmning, utan eluppvärmning 8.416
    avgEnergyApt = factor * 2.404 * 1000 * AptBuilding_share    # Zimmermann, 6 high average annual energy use of apartment
    energy_per_building = 1764.7   # kWh/year, per apt building, independent of size (elevators, stairwell lighting, ventilation)
    energy_extra_per_apt = 205.9    # kWh/year, per apt in the building

    # Velander coefficients
    k2_House = (0.025 + 0.05) / 2
    k1_House = 0.0003
    k2_Apt = 0.014
    k1_Apt = 0.000264

    TransformerCap = [1600, 1500, 1250, 1125, 1000, 900, 800,700, 600, 500, 400, 315, 200, 150, 100, 70, 50, 30]
    TransformerCost = [234551, 223450, 195272, 179381, 163835, 151090, 134751, 124778, 111211, 101565, 83255, 70501, 53509, 46769, 38446, 34731, 32140, 28647]
        # Transformer cost for additional transformer capacities calculated according to: C=-0,0137x^2 + 153,48x + 24055, where x is the transf capacity in kVA

    # Set power factor to 0.9 and calculate the corresponding reactive power share .
    PowerFactor = 0.9
    PowerFactorX = tand(acosd(PowerFactor))

    tripping_factor = 0.85    # dimensionless country-specific tripping factor (0.85 for Sweden, 0.95 elsewhere)
    Ufn = 230   # V
    Vn = 400    # V, nominal voltage of LV grid

    # Set data for fuse sizes, cable impedance and transformer impedance.
    Transformer_Impedance = [4.85, 5.15, 6.5,6.7, 7.5, 8.29, 10, 10.5, 12.1, 13, 17.6, 20, 32, 43.9, 65, 89, 130, 195] / 1000               # Ω (after dividing by 1000), 
    CableCapacity = [52, 67, 80, 94, 138, 178, 230]                             # A
    # Table 3 in EN60269, for fuses less than 16A from BS3036 (UK standard)   (1490 through linear interpolation). Can also be found in IEC 60269-1:2024 Table 4
    targetFuseRatings = [6, 10, 16, 20, 25, 32, 40, 50, 63, 80, 100, 125, 160, 200, 230] # 250, 315]                    # A
    fuses_tripping_size = [18, 32, 65, 85, 110, 150, 190, 250, 320, 425, 580, 715, 950, 1250, 1490] # 1650, 2200]       # A
    maxfuse = maximum(targetFuseRatings)
    Z_lineR_list = [1.83, 1.15, 0.76, 0.641, 0.32, 0.206, 0.125] / 1000              # Ω/m från NKT tabell 36
    Z_lineX_list = [0.0861, 0.0817, 0.0783, 0.0779, 0.0762, 0.0745, 0.0752] / 1000    # Ω/m
    targetLineImpedance = [4.18, 2.63, 1.91, 1.47, 0.746, 0.495, 0.324] / 1000        # Ω/m

    Z_TransformerR = [0.000635481, 0.000687407, 0.000848114120254821, 0.000987029, 0.001125944, 0.001279981, 0.00148841681507050, 0.00173793, 0.002096557, 0.00251028652976876,0.003434074, 0.00492770793724613, 0.00776114000116266, 0.011329575, 0.0202385770250776,0.028643915, 0.0404771540501553, 0.080327]
    Z_TransformerX = [0.005616973, 0.005935247, 0.00763302708229339, 0.008012082, 0.008391136, 0.009181162, 0.0119073345205640, 0.012122, 0.012337, 0.0125514326488438, 0.018351076, 0.0197108317489845, 0.0310445600046506, 0.042407125, 0.0607157310752329, 0.081303087, 0.121431462150466, 0.167632882]

    profilenumbers = [1,2,3,4,5,6,7,8,9,10,12,14,16,18,20,25,30,35,40,45,50,60,70,80,90,100,120,140,160,180,200,250,300,350,400,450,500,600,700,800,900,1000,1200]

    # Return all parameters as a NamedTuple, so they can be accessed by e.g. params.voltageLimit, or by unpacking to variables.
    return (; voltageLimit, thermallimit, factor, Xgrid, Rgrid, Design_Z, Design_voltage, profilenumbers, maxfuse,
        avgEnergyHouse, avgEnergyApt, energy_per_building, energy_extra_per_apt, k2_House, k1_House, k2_Apt, k1_Apt, TransformerCap, TransformerCost,
        PowerFactorX, PowerFactor, tripping_factor, Ufn, Vn, Transformer_Impedance, CableCapacity, fuses_tripping_size, lowerPopLimTrMargin, higherPopLimTrMargin,
        targetFuseRatings, Z_lineR_list, Z_lineX_list, targetLineImpedance, Z_TransformerR, Z_TransformerX, trMarginHighPop, trMarginLowPop)
end

# ---- Common-areas (non-apartment) load profile in residential buildings ----
# One fixed 15-min, 1-year normalized profile, rescaled per building by N_apt
# using a fixed + variable energy model.

const COMMON_YEAR = 2023
const COMMON_LAT_DEG = 59.3              # single representative Swedish latitude
const AVG_APT_ANNUAL_KWH = 2500          # typical apartment annual consumption

# Calibration anchors: (N_apt, target share of apt total)
const COMMON_ANCHOR_SMALL = (6, 0.20)
const COMMON_ANCHOR_LARGE = (40, 0.10)

function sunrise_sunset_hours(lat_deg, day_of_year)
    lat = deg2rad(lat_deg)
    decl = deg2rad(23.44) * sin(2π * (284 + day_of_year) / 365)
    cos_h = clamp(-tan(lat) * tan(decl), -1, 1)
    day_length = 2 * acos(cos_h) * 24 / (2π)
    return 12 - day_length / 2, 12 + day_length / 2
end

function build_common_area_shape()
    times = collect(DateTime(COMMON_YEAR, 1, 1):Minute(15):DateTime(COMMON_YEAR + 1, 1, 1) - Minute(15))
    raw = map(times) do t
        hour = Dates.hour(t) + Dates.minute(t) / 60
        occ = dayofweek(t) >= 6 ? 0.6 : 1.0
        sunrise, sunset = sunrise_sunset_hours(COMMON_LAT_DEG, dayofyear(t))
        dark = hour < sunrise || hour > sunset
        lighting = dark ? 0.35 + 0.65 * occ : 0.06
        ventilation = (6 <= hour < 22) ? 1.0 : 0.8
        elevator = (exp(-0.5 * ((hour - 7.5) / 1.2)^2) +
                    exp(-0.5 * ((hour - 18.0) / 1.5)^2) +
                    0.35 * exp(-0.5 * ((hour - 13.0) / 3.0)^2)) * occ
        (lighting, ventilation, elevator)
    end
    lighting = first.(raw)
    ventilation = getindex.(raw, 2)
    elevator = getindex.(raw, 3)
    elevator ./= maximum(elevator)
    shape = 0.35 .* lighting .+ 0.40 .* ventilation .+ 0.25 .* elevator
    return shape ./ sum(shape)
end

# Computed once, reused for every building
const COMMON_AREA_SHAPE = build_common_area_shape()

# E_common(n_apt) = E_FIXED_KWH + E_VAR_PER_APT_KWH * n_apt, solved from the anchors
const E_VAR_PER_APT_KWH = let (n1, p1) = COMMON_ANCHOR_SMALL, (n2, p2) = COMMON_ANCHOR_LARGE
    (p2 * n2 - p1 * n1) * AVG_APT_ANNUAL_KWH / (n2 - n1)
end
const E_FIXED_KWH = COMMON_ANCHOR_SMALL[2] * COMMON_ANCHOR_SMALL[1] * AVG_APT_ANNUAL_KWH -
                    E_VAR_PER_APT_KWH * COMMON_ANCHOR_SMALL[1]

annual_common_energy(n_apt) = max(E_FIXED_KWH + E_VAR_PER_APT_KWH * n_apt, 0.0)

common_area_profile(n_apt) = COMMON_AREA_SHAPE .* annual_common_energy(n_apt)

function export_common_area_shape(path="common_area_profile_normalized.csv")
    times = DateTime(COMMON_YEAR, 1, 1):Minute(15):DateTime(COMMON_YEAR + 1, 1, 1) - Minute(15)
    open(path, "w") do io
        println(io, "timestamp,shape")
        for (t, v) in zip(times, COMMON_AREA_SHAPE)
            println(io, Dates.format(t, "yyyy-mm-dd HH:MM:SS"), ",", v)
        end
    end
    return path
end

# Run to generate the csv file
function common_area_report()
    println("E_FIXED_KWH        = ", round(E_FIXED_KWH, digits=1))
    println("E_VAR_PER_APT_KWH  = ", round(E_VAR_PER_APT_KWH, digits=1))
    println("-> annual_common_kWh(n_apt) = $(round(E_FIXED_KWH, digits=1)) + $(round(E_VAR_PER_APT_KWH, digits=1)) * n_apt\n")
    for n in (6, 14, 40)
        total = sum(common_area_profile(n))
        println("N_apt=", lpad(n, 3), "  annual=", lpad(round(Int, total), 7),
                " kWh  share=", round(100 * total / (n * AVG_APT_ANNUAL_KWH), digits=1), "%")
    end
    export_common_area_shape()
end
