using DataFrames, HDF5, H5Zzstd, Statistics, Dates

export readdatasets, getparams

"""readdatasets(selectcells="all", profilename="", cellids=Int[]; gridarea="", buildingpoolname):
Read large input datasets from $DATAFOLDER folder to a NamedTuple. `gridarea` ("SE1" ... "SE4") restricts the cells
to one price area (only that area's house profiles are then loaded)."""
function readdatasets(selectcells="all", profilename="", cellids=Int[]; gridarea="", buildingpoolname="building_pool")
    dfgeo = readgeodata(selectcells, gridarea, cellids)

    # MANORS profiles, EV charging already included: aggregated houses with 0, 1 and 2 EVs (per price area, or one set for
    # all cells), with their household-only parts, and a pool of whole buildings (the same for all areas)
    houseprofiles = load_house_aggregations(profilename, dfgeo.gridarea)
    buildingpool = load_building_pool(buildingpoolname)
    profilesPV = loadHDF5("profile_aggregations_PV")
    profileCommonArea = Float32.(CSV.read(COMMON_AREA_FILE, DataFrame).shape)   # single 35040-row shape, fractions summing to 1.0

    # Store index lookups for hour of day and day of year (assume not a leapyear and first period at midnight)
    # year = len_coin == 52560 ? 2021 : 2020
    year = 2021     # Hardcode year to non-leapyear to avoid leapyear issues (we'll toss away data for day 366 later)
    timeperiods = DateTime(year):Minute(INTERVAL):DateTime(year+1)-Minute(1)
    hourindex = hour.(timeperiods) .+ 1
    dayindex = dayofyear.(timeperiods)

    allcablecombos = parallel_cable_combinations(20, 5)         # all combinations of up to 20 parallel cables in 5 segments
    cmax = maximum.(allcablecombos)
    cablecombos = [allcablecombos[cmax .== i] for i = 1:20]     # store them in a vector indexed by max number of cables in a segment

    selectcells = isempty(gridarea) ? selectcells : "$(selectcells)_$gridarea"     # used in output file names
    return (; dfgeo, houseprofiles, buildingpool, profilesPV, profileCommonArea, hourindex, dayindex, selectcells, profilename, cablecombos)
end

"""area_factor_level_table(bounds, sigma) -> (weights, factors)
Slices of a standard normal z cut at `bounds` (sorted; outer slices open to -Inf / Inf): weight = probability of the
slice, factor = mean of exp(sigma z - sigma^2/2) over the slice (factor 1 for sigma = 0). By numerical integration
(Simpson, z truncated at +-12), accurate to ~1e-12; weights sum to 1 and the weighted factors to 1."""
function area_factor_level_table(bounds, sigma)
    edges = [-12.0; bounds; 12.0]
    phi(z) = exp(-z^2 / 2) / sqrt(2pi)
    function simpson(f, a, b, n=20000)
        h = (b - a) / n
        return h / 3 * (f(a) + f(b) + 4sum(f(a + (2k - 1) * h) for k = 1:n÷2) + 2sum(f(a + 2k * h) for k = 1:n÷2-1))
    end
    w = [simpson(phi, edges[j], edges[j+1]) for j = 1:length(edges)-1]
    f = [simpson(z -> exp(sigma * z - sigma^2 / 2) * phi(z), edges[j], edges[j+1]) for j = 1:length(edges)-1] ./ w
    return w, f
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

    # Transformer sizing: needed capacity = margin x Velander load of the customers per transformer. Calibrated on DSO
    # station loading in mainly residential cells: 1.7 up to 20 customers, 1.2 above, 1.5 in apartment cells (apartment
    # share >= 0.8). The grid is dimensioned for residential load only.
    trMargin_small = 1.7
    trMargin_large = 1.2
    trMargin_small_max_customers = 20
    trMargin_apt = 1.5

    # Parameters originally defined in network_model_EV.m 
    Design_Z = 0.65         # Maximum earth loop impedance in Swedish distribution grids
    Design_voltage = (lower=0.95, upper=1.05)    # Design voltage

    avgEnergyHouse = factor * 18.558 * 1000   # Average annual electricity consumption for house in Sweden with direct electric heating, Zimmermann, 18.558 familj m eluppvärmning, utan eluppvärmning 8.416
    # Apartment sizing energy = simulated apartment load (~2,350 kWh) + common areas (1,200 kWh, below)
    avgEnergyApt = factor * 3550.0
    # Common-area electricity of apartment buildings (fans, pumps, elevators, common lighting): measured 7-30 kWh/m2
    # and year (Bagge, SBUF 11547, 2008; Freiholtz, UPTEC ES09 031, 2009); 1,200 kWh per apartment (~18 kWh/m2 at 68 m2).
    energy_per_building = 0.0      # kWh/year per apt building
    energy_extra_per_apt = 1200.0  # kWh/year per apartment

    # Consumption factor: areas differ persistently in household consumption (heating type, house size). A standard
    # normal z gives a lognormal factor exp(sigma z - sigma^2/2) (mean 1) on the household load of the cell's houses and
    # apartment buildings, not on EV charging; grid design not affected. 0 = off. Sigma calibrated on the spread of DSO
    # station loading in mainly residential cells.
    area_factor_sigma_house = 0.3
    area_factor_sigma_apt = 0.2
    # true: a new z in every iteration (simulated year); false: one z per cell for all iterations.
    area_factor_per_iteration = true
    # 1: fixed levels instead of random z (overrides area_factor_per_iteration). The z axis is cut at
    # area_factor_level_bounds into levels with weight = probability and factor = mean lognormal factor in the slice.
    # A cell's iterations are split into equal blocks, one per level (iterations a multiple of the number of levels).
    # Per-level results in columns <name>_L1 ... <name>_Ln; overall columns are weighted over the levels.
    # Paper: 9 levels x 112 years (1,008 iterations), bounds narrow in the upper tail where reinforcement comes from.
    area_factor_levels = 0
    area_factor_level_bounds = [-0.5, 0.5, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75]
    af_level_weights, af_level_house = area_factor_level_table(area_factor_level_bounds, area_factor_sigma_house)
    _, af_level_apt = area_factor_level_table(area_factor_level_bounds, area_factor_sigma_apt)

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

    # Smallest transformer size 50 kVA: DSOs use standard sizes even for a few customers
    min_transformer_size = 50
    keep = TransformerCap .>= min_transformer_size
    TransformerCap, TransformerCost, Transformer_Impedance, Z_TransformerR, Z_TransformerX =
        (x[keep] for x in (TransformerCap, TransformerCost, Transformer_Impedance, Z_TransformerR, Z_TransformerX))

    # Grid design rules calibrated against DSO data (transformers and capacity per cell, station loading, cable lengths).
    # Number of transformers per cell: customers per transformer = k x sqrt(customers in the cell).
    customers_per_transformer_k = 3.0
    # Smallest transformer 100 kVA, but 50 kVA in a fixed third of the cells (draw per cell id).
    min_transformer_standard = 100
    share_min_transformer_50 = 1 / 3
    # Smallest cable in the cable design: index into CableCapacity, 4 = Al50
    min_cable_index = 4
    # Design current (main fuse x Velander coincidence) multiplied by this margin when choosing cables
    cable_design_margin = 1.1
    # Service cable resistance per customer [ohm]: houses ~113 m at 1.23 ohm/km; apartments share the building service.
    # Used in the design voltage check and the simulated voltage, not in the earth-loop and fuse-tripping checks.
    service_R_house = 0.139
    service_R_apt = 0.017

    profilenumbers = [1,2,3,4,5,6,7,8,9,10,12,14,16,18,20,25,30,35,40,45,50,60,70,80,90,100,120,140,160,180,200,250,300,350,400,450,500,600,700,800,900,1000,1200]

    # Return all parameters as a NamedTuple, so they can be accessed by e.g. params.voltageLimit, or by unpacking to variables.
    return (; voltageLimit, thermallimit, factor, Xgrid, Rgrid, Design_Z, Design_voltage, profilenumbers, maxfuse,
        avgEnergyHouse, avgEnergyApt, energy_per_building, energy_extra_per_apt, area_factor_sigma_house, area_factor_sigma_apt, area_factor_per_iteration,
        area_factor_levels, area_factor_level_bounds, af_level_weights, af_level_house, af_level_apt, k2_House, k1_House, k2_Apt, k1_Apt, TransformerCap, TransformerCost,
        PowerFactorX, PowerFactor, tripping_factor, Ufn, Vn, Transformer_Impedance, CableCapacity, fuses_tripping_size,
        targetFuseRatings, Z_lineR_list, Z_lineX_list, targetLineImpedance, Z_TransformerR, Z_TransformerX,
        trMargin_small, trMargin_large, trMargin_small_max_customers, trMargin_apt,
        customers_per_transformer_k, min_transformer_standard, share_min_transformer_50, min_cable_index, cable_design_margin,
        service_R_house, service_R_apt)
end

# ---- Common-areas (non-apartment) load profile in residential buildings ----
# One fixed 15-min, 1-year normalized profile (sums to 1); the annual energy comes from getparams
# (energy_per_building, energy_extra_per_apt). Built from components, each normalized to an annual mean of 1 and
# weighted by its share of the annual energy (typical composition of property electricity in Swedish apartment
# buildings: fans dominate, then common lighting and circulation pumps, elevators):
const COMMON_YEAR = 2023
const COMMON_LAT_DEG = 59.3              # single representative Swedish latitude
const COMMON_SHARES = (fans=0.50, lighting=0.20, pumps=0.15, elevators=0.10, other=0.05)
# Shape file read by readdatasets: export_common_area_shape(...; smooth_hours=2) (2-hour moving average)
const COMMON_AREA_FILE = "$DATAFOLDER/common_area_profile_smoothed.csv"

function sunrise_sunset_hours(lat_deg, day_of_year)
    lat = deg2rad(lat_deg)
    decl = deg2rad(23.44) * sin(2π * (284 + day_of_year) / 365)
    cos_h = clamp(-tan(lat) * tan(decl), -1, 1)
    day_length = 2 * acos(cos_h) * 24 / (2π)
    return 12 - day_length / 2, 12 + day_length / 2
end

"""Common-area shape (sums to 1). `smooth_hours` > 0: centred moving average over that many hours (circular, so the
annual energy and the year-end are unchanged) to remove the on/off steps of the components."""
function build_common_area_shape(; smooth_hours=0)
    times = collect(DateTime(COMMON_YEAR, 1, 1):Minute(15):DateTime(COMMON_YEAR + 1, 1, 1) - Minute(15))
    raw = map(times) do t
        hour = Dates.hour(t) + Dates.minute(t) / 60
        occ = dayofweek(t) >= 6 ? 0.6 : 1.0
        sunrise, sunset = sunrise_sunset_hours(COMMON_LAT_DEG, dayofyear(t))
        dark = hour < sunrise || hour > sunset
        lighting = dark ? 0.35 + 0.65 * occ : 0.06                           # common lighting, mainly when dark
        fans = (6 <= hour < 22) ? 1.0 : 0.85                                 # ventilation, slightly reduced at night
        # circulation pumps: heating season (max mid-January, ~0 mid-July) on top of year-round hot-water circulation
        pumps = 0.3 + 0.7 * max(0.0, cos(2π * (dayofyear(t) - 15) / 365))
        elevator = (exp(-0.5 * ((hour - 7.5) / 1.2)^2) +
                    exp(-0.5 * ((hour - 18.0) / 1.5)^2) +
                    0.35 * exp(-0.5 * ((hour - 13.0) / 3.0)^2)) * occ
        (fans, lighting, pumps, elevator)
    end
    comps = (fans=getindex.(raw, 1), lighting=getindex.(raw, 2), pumps=getindex.(raw, 3), elevators=getindex.(raw, 4),
             other=ones(length(times)))
    shape = sum(COMMON_SHARES[k] .* comps[k] ./ mean(comps[k]) for k in keys(COMMON_SHARES))
    if smooth_hours > 0
        h = round(Int, smooth_hours * 60 / 15 / 2)             # half window in 15-min steps
        n = length(shape)
        shape = [mean(shape[mod1(i + k, n)] for k in -h:h) for i in 1:n]
    end
    return shape ./ sum(shape)
end

# Computed once, reused for every building
const COMMON_AREA_SHAPE = build_common_area_shape()

"""Write the common-area shape (one column `shape`, sums to 1) to `path`. readdatasets loads COMMON_AREA_FILE, made with
`smooth_hours=2`."""
function export_common_area_shape(path="common_area_profile_normalized.csv"; smooth_hours=0)
    shape = smooth_hours > 0 ? build_common_area_shape(; smooth_hours) : COMMON_AREA_SHAPE
    times = DateTime(COMMON_YEAR, 1, 1):Minute(15):DateTime(COMMON_YEAR + 1, 1, 1) - Minute(15)
    open(path, "w") do io
        println(io, "timestamp,shape")
        for (t, v) in zip(times, shape)
            println(io, Dates.format(t, "yyyy-mm-dd HH:MM:SS"), ",", v)
        end
    end
    return path
end

"Print key figures of the common-area shape (peak / mean power, winter / summer) and write the csv file to `path`."
function common_area_report(path="common_area_profile_normalized.csv")
    s = COMMON_AREA_SHAPE
    winter, summer = vcat(1:96*59, 96*334+1:length(s)), 96*151+1:96*243
    println("peak / mean power: ", round(maximum(s) / mean(s), digits=2), ", winter / summer mean power: ",
            round(mean(s[winter]) / mean(s[summer]), digits=2))
    export_common_area_shape(path)
end
