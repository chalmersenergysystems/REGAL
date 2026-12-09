using MAT, HDF5, H5Zzstd, Random, StatsBase, Rasters, ArchGDAL, GDAL_jll, Rasters.LookupArrays, Polynomials
import GeoDataFrames as GDF
import GeoFormatTypes as GFT
GI = GDF.GeoInterface
GO = GDF.GeometryOps
AG = ArchGDAL

DATAFOLDER = "$(@__DIR__)/../data"

const INTERVAL = 15    # minutes per time slot        
const SLOTS_PER_HOUR = 60 ÷ INTERVAL

export readgeodata, setup, loadHDF5, GDF, GFT, GI, GO, AG, CSV, Rasters, mean, openmap

"Read 1 km population data into a GeoDataFrame."
function getpop()
    # Geopackage of population in 1 km squares (114800 polygons of vector data):
    # https://www.scb.se/vara-tjanster/oppna-data/oppna-geodata/statistik-pa-rutor/
    # gdf = GDF.read("$DATAFOLDER/TotRut_SweRef.gpkg")              # 534712 polygons and SWEREF99 cell ID ("Ruta")
    # gdf = GDF.read("$DATAFOLDER/totalbefolkning_1km_221231.gpkg")   # 114800 polygons, SWEREF99 cell ID, cellsize (=1000), population
    gdf = GDF.read(GDF.ArchGDALDriver(), "$DATAFOLDER/Totalbefolkning_1km_211231.gpkg")   # 114800 polygons, SWEREF99 cell ID, cellsize (=1000), population
    select!(gdf, [:geometry, :Ruta, :Pop])
    rename!(gdf, [:geometry, :cellid, :pop])

    # Ruta/cellid refers to the lower left corner of each cell, so use the center to determine parent DeSO & municipality.
    #
    # julia> Gridmodel.Rasters.GeoInterface.coordinates(pp[1000,1])
    # 1-element Vector{Vector{Vector{Float64}}}:
    #  [[749000.0, 7.204e6], [749000.0, 7.205e6], [750000.0, 7.205e6], [750000.0, 7.204e6], [749000.0, 7.204e6]]
    #
    # julia> pp[1000,:].Ruta
    # "7490007204000"
    #
    # julia> Gridmodel.Rasters.GeoInterface.extent(pp[1000,1])
    # Extent(X = (749000.0, 750000.0), Y = (7.204e6, 7.205e6))
end

"""Read and merge GeoDataFrames of 1 km population and DeSO boundaries.

    When a 1 km cell is not inside a DeSO, assign it to DeSO in neighboring cells instead.
    
    Return (dfpop, dfdeso), where dfpop is a GeoDataFrame of 114799 (1 km) cells of population, coordinates and DeSO ID  
    and dfdeso is the original GeoDataFrame of 5984 DeSO polygons, names, ID and parent municipalities."""
function merge_pop_coords_deso()
    swe, dfdeso = getdesoraster()
    dfpop = getpop()
    indexes = lookup_all_cells_in_raster(dfpop, swe)
    ok = indexes .> 0   # one isolated cell left, "Svenska Högarna" outside Stockholm archepelago, just delete it (only 7 pop)
    dfpop = dfpop[ok, :]
    dfpop.deso .= dfdeso.deso[indexes[ok]]
    # https://www.google.com/maps/@59.44709028024455,19.50796402393453,12z
    dfpop.cellid .= parse.(Int, dfpop.cellid)   # Convert cellid to integers
    dfpop, dfdeso
end

function lookup_all_cells_in_raster(dfcells, raster)
    ncells = size(dfcells,1)
    indexes = zeros(Int, ncells)
    for i = 1:ncells
        x, y = decode_coords(dfcells.cellid[i])
        val = raster[X(At(x)),Y(At(y))]
        if val > 0
            indexes[i] = val
        else
            neighbors = view(raster, X(x-1000 .. x+1000), Y(y-1000 .. y+1000))
            if all(neighbors .== 0)
                neighbors = view(raster, X(x-2000 .. x+2000), Y(y-2000 .. y+2000))
            end
            realneighbors = neighbors[neighbors .> 0]
            indexes[i] = isempty(realneighbors) ? 0 : mostfrequentelement(realneighbors)
        end
    end
    return indexes
end

decode_coords(v::Vector) = permutedims(hcat(collect.(decode_coords.(v))...))
decode_coords(ruta::Int) = decode_coords(string(ruta))
decode_coords(ruta::String) = (parse(Int, ruta[1:6]), parse(Int, ruta[7:end])) .+ 500       # add 500 for center instead of lower left point

"""Rasterize DeSO boundaries using center points of our 1 km grid squares.
    IMPORTANT: Many DeSO areas enclose and (incorrectly) overlap smaller DeSOs. We account for
    this by calculating their areas and rasterizing them in order of decreasing area (so larger
    regions are burned into the resulting raster first and are then overwritten by smaller regions). 
    Return (swe, dfdeso), where swe is a Raster and dfdeso a GeoDataFrame of DeSO areas."""
function getdesoraster()
    # Geopackage of DeSO boundaries (vector data):
    # https://www.scb.se/vara-tjanster/oppna-data/oppna-geodata/deso--demografiska-statistikomraden/
    dfdeso = GDF.read(GDF.ArchGDALDriver(),"$DATAFOLDER/DeSO_2018_v2.gpkg")
    dfdeso.area_km2 = Rasters.GeoInterface.area.(dfdeso.geometry) / 1e6
    swe = rasterizeSWEREF99(dfdeso, :geometry)
    return swe, dfdeso
    # colorindex = repeat(1:8, 748)
    # colors = copy(swe)
    # colors[swe .> 0] .= colorindex[colors[swe .>0]]
    # return swe, colors, dfdeso
end

"""Rasterize a SWEREF99 GeoDataFrame using center points of our 1 km grid squares.
    Return (swe, dfdeso), where swe is a Raster and dfdeso a GeoDataFrame of DeSO areas."""
function rasterizeSWEREF99(gdf, column)
    # Build a raster by sampling the vector data every 1000 m in the *center* of our 1 km grid squares.
    # The SWEREF99 cell ID ("Ruta") refers to the lower left corner of each cell, not the center.
    # (outer coordinate limits: x: 181896.33 - 1086312.94, y: 6090353.78 - 7689478.31)
    rasterize_geovector(gdf[!, column], (181500,1086500), (6089500,7689500), 1000, EPSG(3006))
end

"""rasterize_geovector(gv, xlim, ylim, interval, crs; T=UInt32, missingval=UInt32(0))

    Rasterize a geovector `gv` (i.e. the geometry column containing polygons of a GeoDataFrame)
    between coordinate limits `xlim` and `ylim` (i.e. Tuples in format (xmin, xmax)),
    spaced by `interval` and using coordinate system `crs`. Return a Raster."""
function rasterize_geovector(gv, xlim, ylim, interval, crs; T=UInt32, missingval=UInt32(0))
    # x, y = values(ext)
    dimz = X(xlim[1]:interval:xlim[2]; mode=Projected(; sampling=Points(), crs)),
        Y(ylim[1]:interval:ylim[2]; mode=Projected(; sampling=Points(), crs))
    raster = Raster(zeros(T, dimz); missingval)
    for (i, g) in enumerate(gv)
        rasterize!(raster, g, fill=i)
    end
    return raster
end


# getcoords(point) = (GI.getcoord(point,1), GI.getcoord(point,2))
# centercoords(geometry) = getcoords(GI.getpoint(GI.getgeom(geometry, 1), 1)) .+ 500
# centerpoint(geometry) = AG.createpoint(centercoords(geometry))
# centerintersects(p1, p2) = GI.intersects(centerpoint(p1), p2)

"""aggregate_extents(gv)
    Calculate extent of the geovector `gv` by aggregating extents of its individual polygons."""
function aggregate_extents(gv)
    xmin, xmax, ymin, ymax = Inf, -Inf, Inf, -Inf
    for g in gv
        x, y = values(GI.extent(g)) 
        xmin = min(xmin, x[1])
        xmax = max(xmax, x[2])
        ymin = min(ymin, y[1])
        ymax = max(ymax, y[2])
    end
    return (X=(xmin,xmax), Y=(ymin,ymax))
end

function gridmap(df, rows, z)
    dd, zz = df[rows, :], z[rows]
    coords = decode_coords(dd.cellid)
    xlim, ylim = extrema(coords[:,1]), extrema(coords[:,2])
    # xx, yy = range(xlim..., step=1000), range(ylim..., step=1000)
    xlen, ylen = coordindex(xlim[2], xlim), coordindex(ylim[2], ylim)
    rr = zeros(ylen, xlen)
    for (i, row) in enumerate(eachrow(dd))
        x, y = coordindex(coords[i,1], xlim), coordindex(coords[i,2], ylim)
        rr[y, x] += zz[i]
    end
    rr[.!isfinite.(rr)] .= 0
    return rr
end

coordindex(x, xlim) = (x - xlim[1]) ÷ 1000 + 1

"""Read statistics given per DeSO area och check compatibility of mutual DeSO row order.
    Return `(cars, persons_per_house, persons_per_contract, households, dwellings)`, where each of these is a DataFrame of those DeSO statistics."""
function readdesostats(year=2021)
    yearstr = string(year)
    # https://www.scb.se/hitta-statistik/regional-statistik-och-kartor/regionala-indelningar/deso---demografiska-statistikomraden/deso-tabellerna-i-ssd--information-och-instruktioner/
    cars0 = CSV.read("$DATAFOLDER/Personbilar 2015-2021.csv", DataFrame)
    persons_per_house0 = CSV.read("$DATAFOLDER/Personer per hustyp 2018-2021.csv", DataFrame)
    persons_per_contract0 = CSV.read("$DATAFOLDER/Personer per upplåtelseform 2018-2021.csv", DataFrame)
    households0 = CSV.read("$DATAFOLDER/Antal hushåll 2018-2021.csv", DataFrame)
    dwellings0 = CSV.read("$DATAFOLDER/Antal lägenheter 2018-2021.csv", DataFrame)

    # number of cars per DeSO in traffic, not in traffic, and total
    cars = unstack(cars0[!, ["region", "status", yearstr]], :status, yearstr)
    rename!(cars, [:deso, :traffic, :dormant, :total])
    disallowmissing!(cars)

    # number of *PERSONS* per type of dwelling (single or multi-family), in each DeSO
    persons_per_house = unstack(persons_per_house0[!, ["region", "hustyp", yearstr]], :hustyp, yearstr)
    rename!(persons_per_house, [:deso, :single, :multi, :other, :special, :missing, :total])
    disallowmissing!(persons_per_house)

    # number of *PERSONS* per type of contract (rental, condo, owner), in each DeSO
    persons_per_contract = unstack(persons_per_contract0[!, ["region", "upplåtelseform", yearstr]], :upplåtelseform, yearstr)
    rename!(persons_per_contract, [:deso, :owner, :tenantowned, :rental, :missing, :total])
    select!(persons_per_contract, [:deso, :rental, :tenantowned, :owner, :missing, :total])
    disallowmissing!(persons_per_contract)

    # number of households per DeSO by type (single/couple, kids/no kids)
    households = unstack(households0[!, ["region", "hushållstyp", yearstr]], :hushållstyp, yearstr)
    rename!(households, [:deso, :couple_kids, :couple_nokids, :single_kids, :single_nokids, :other, :total])
    disallowmissing!(households)

    # number of dwellings per DeSO by ownership type 
    dwellings = unstack(dwellings0[!, ["region", "upplåtelseform", yearstr]], :upplåtelseform, yearstr)
    rename!(dwellings, [:deso, :rental, :tenantowned, :owner, :missing])
    dwellings.total .= sum(Matrix(dwellings[!, 2:5]), dims=2)
    disallowmissing!(dwellings)

    @assert all(cars.deso .== persons_per_house.deso)
    @assert all(cars.deso .== persons_per_contract.deso)
    @assert all(cars.deso .== households.deso)
    @assert all(cars.deso .== dwellings.deso)
    return cars, persons_per_house, persons_per_contract, households, dwellings
end

"Read and merge all DeSO level statistics together into a single DataFrame."
function buildDESOdata()
    println("Merging cells with DeSO areas...")
    dfpop, dfdeso = merge_pop_coords_deso()
    println("Inserting gridarea data...")
    dfgridareas = CSV.read("$DATAFOLDER/gridareas_cells.csv", DataFrame)
    dfpop.gridarea .= dfgridareas.gridarea  # ok because cellid are in the same order
    select!(dfpop, [:cellid, :deso, :gridarea, :pop])
    select!(dfdeso, [:deso, :kommunnamn, :lannamn, :area_km2])
    sort!(dfdeso, :deso)

    println("Reading DeSO statistics...")
    cars, pph, ppc, households, dwellings = readdesostats(2021)
    @assert all(dfdeso.deso .== cars.deso)

    # sanity checks:
    # sum(dwellings.missing) / sum(dwellings.total) # 0.00012, so very little dwelling data missing
    # sum(pph.missing) / sum(pph.total)             # 0.02469, but enough missing here to throw off house/apt stats
    # sum(pph.other + pph.special) / sum(pph.total) # 0.031, so more people in weird housing types
    # sum(ppc.missing) / sum(ppc.total)             # 0.02477, very similar but not identical
    # all(pph.total .== ppc.total)                  # true, so totals per DeSO add up
    # qq = households.total ./ dwellings.total      # these should be quite similar
    # extrema(qq)                                   # (0.40, 2.43), so some DeSO differ a lot
    # sum(qq .< 0.8 .|| qq .> 1.25)                 # 101, so only 101/5984 differ more than 20%

    dfdeso.pop .= pph.total
    dfdeso.cars .= cars.traffic
    dfdeso.houses .= dwellings.owner                            # "owner" not necessarily a house
    dfdeso.apts .= dwellings.rental .+ dwellings.tenantowned    # "rental" and "tenantowned" not necessarily apartments

    dfdeso.popdens .= dfdeso.pop ./ dfdeso.area_km2        # some DeSO polygons are wrong! (when large DeSOs enclose smaller ones area is double-counted)
    dfdeso.carspercapita .= dfdeso.cars ./ dfdeso.pop
    dfdeso.carsperHH .= dfdeso.cars ./ dwellings.total
    dfdeso.popperHH .= dfdeso.pop ./ dwellings.total

    missingfix = ppc.total ./ (ppc.total .- ppc.missing)        # adjust for missing pop in ppc table
    dfdeso.popperhouse .= ppc.owner ./ dwellings.owner .* missingfix
    dfdeso.popperapt .= (ppc.rental + ppc.tenantowned) ./ (dwellings.rental + dwellings.tenantowned) .* missingfix
    dfdeso.popperhouse2 .= pph.single ./ dfdeso.houses
    dfdeso.popperapt2 .= pph.multi ./ dfdeso.apts

    # fixes to avoid NaN issues for DeSOs with no apts or houses
    dfdeso.popperapt[dfdeso.apts.==0] .= 0
    dfdeso.popperhouse[dfdeso.houses.==0] .= 0
    dfdeso.popperapt2[dfdeso.apts.==0] .= 0
    dfdeso.popperhouse2[dfdeso.houses.==0] .= 0
    # mean_aptpop = mean(dfdeso.popperapt[dfdeso.popperapt .> 0])
    # mean_housepop = mean(dfdeso.popperhouse[dfdeso.popperhouse .> 0])
    # dfdeso.popperapt[dfdeso.popperapt.==0 .&& dfdeso.apts .> 0] .= mean_aptpop
    # dfdeso.popperhouse[dfdeso.popperhouse.==0 .&& dfdeso.houses .> 0] .= mean_housepop

    dfdeso.fracAP .= dfdeso.apts ./ (dfdeso.houses + dfdeso.apts)
    dfdeso.fracAP_pw .= (ppc.rental + ppc.tenantowned) ./ (ppc.owner + ppc.rental + ppc.tenantowned)
    dfdeso.fracAP_pw2 .= pph.multi ./ (pph.single + pph.multi)

    dfdeso.pop_in_houses = dfdeso.pop .* (1 .- dfdeso.fracAP_pw)
    dfdeso.pop_in_apts = dfdeso.pop .* dfdeso.fracAP_pw

    # more checks:
    # sum(ppc.owner.*missingfix) / sum(dwellings.owner)     # roughly 2.69 persons/house nationally
    # sum(pph.single) / sum(dfdeso.houses)                  # ... but 2.8 persons/house using other stats
    # (sum(ppc.rental.*missingfix) + sum(ppc.tenantowned.*missingfix)) / (sum(dwellings.rental) + sum(dwellings.tenantowned))
    #                                                       # roughly 1.67 persons/apt nationally
    # sum(pph.multi) / sum(dfdeso.apts)                     # ... but 1.4 persons/house using other stats
    #
    # n_apts1 = dfdeso.fracAP.*(dfdeso.apts + dfdeso.houses)
    # n_apts2 = dfdeso.fracAP_pw.*dfdeso.pop./dfdeso.popperapt      # identical except for NaNs

    println("There are also DeSO stats for population sliced by age, gender, birthplace, etc.")
    println("There are also DeSO stats for income and type of work (sliced by sector).")
    println("\nShould we use fracAP_pw or fracAP_pw2?")

    # colnames = [:deso, :kommunnamn, :lannamn, :cars, :pop_in_houses, :pop_in_apts]
    # newnames = [:deso, :munic, :region, :desocars, :desopop_in_houses, :desopop_in_apts]
    # df = innerjoin(dfpop, dfdeso[!, colnames], on=:deso)
    # rename!(df, Dict(c => n for (c,n) in zip(colnames, newnames)))

    df = innerjoin(dfpop, dfdeso[!, [:deso, :kommunnamn, :lannamn, :popperapt, :popperhouse]], on=:deso)
    rename!(df, Dict(:kommunnamn => :munic, :lannamn => :region))

    # THESE COMBINED CELL STATS ARE APPROXIMATE ONLY!! (Because they assume each cell is allocated to a single DeSO)
    # calculate and insert column :area_ncells in dfdeso
    gdf = DataFrames.groupby(df, :deso, sort=true)
    gdf_rows = DataFrames.combine(gdf, nrow => :area_ncells, :pop => sum)
    leftjoin!(dfdeso, gdf_rows, on=:deso)
    replace!(dfdeso.area_ncells, missing => 0)
    replace!(dfdeso.pop_sum, missing => 0)
    select!(dfdeso, 1:4, :area_ncells, 5:size(dfdeso,2))
    disallowmissing!(dfdeso)

    # Adjust DeSO stats for population in cells allocated to each DeSO
    popfix = dfdeso.pop_sum ./ dfdeso.pop
    dfdeso.cars .*= popfix
    dfdeso.pop_in_houses .*= popfix
    dfdeso.pop_in_apts .*= popfix

    distribute_fracAP_and_cars_in_cells!(df, dfdeso)
    df.apts .= df.pop_in_apts ./ df.popperapt
    df.houses .= (df.pop .- df.pop_in_apts) ./ df.popperhouse
    df.apts[df.popperapt.==0] .= 0              # avoid NaN issue for DeSOs with no apts or houses
    df.houses[df.popperhouse.==0] .= 0          # avoid NaN issue for DeSOs with no apts or houses
    households = df.apts .+ df.houses
    
    rows = households .== 0 .&& df.pop .> 0                 # cells with missing data (but all in DeSOs with fracAP==1)
    df.apts[rows] .= df.pop[rows] ./ df.popperapt[rows]     # so add back apts data
    households[rows] .= df.apts[rows]
    df.pop_in_apts[rows] .= df.pop[rows]

    df.carsperHH .= min.(2.5, df.cars ./ households)
    df.fracAP .= df.apts ./ households
    df.fracAP_pw .= df.pop_in_apts ./ df.pop

    select!(df, Not(:pop_in_apts))
    rename!(df, Dict(:popperapt => :popperapt_deso, :popperhouse => :popperhouse_deso))

    return df, dfdeso
end

"""distribute_fracAP_and_cars_in_cells!(dfcell, dfdeso)

Distributes DeSO-level data on fracAP and cars to cells based on population density
using empirical relationships (see gridcharts.jl), specifically a logistic curve (fracAP)
and 2nd-degree polynomial (cars). Writes new columns to dfcell and dfdeso."""
function distribute_fracAP_and_cars_in_cells!(dfcell, dfdeso)
    log_pd = log10.(dfcell.pop)
    fracAP = fracAPformula_pw.(log_pd)     # fraction *persons* in apts or houses, logistic curve fitted to DeSO data
    carspercap = carformula.(log_pd)

    # now interpret these fracAP as weights and match DeSO-level AP to total cell-level AP
    ncells, ndesos = size(dfcell,1), size(dfdeso,1)
    dfcell.cars = zeros(ncells)
    dfcell.pop_in_apts = zeros(ncells)
    dfdeso.totcars = zeros(ndesos)
    dfdeso.totpop_in_apts = zeros(ndesos)
    for desorow in eachrow(dfdeso)
        rows = dfcell.deso .== desorow.deso
        !any(rows) && continue
        cellpop = dfcell.pop[rows]

        aptpop = cellpop .* fracAP[rows]
        desorow.totpop_in_apts = sum(aptpop)
        fudge_apts = (desorow.totpop_in_apts > 0) ? desorow.pop_in_apts / desorow.totpop_in_apts : 1.0
        new_aptpop = aptpop * fudge_apts
        new_aptpop[new_aptpop .> cellpop] .= cellpop[new_aptpop .> cellpop]
        dfcell.pop_in_apts[rows] .= new_aptpop

        cars = cellpop .* carspercap[rows]
        desorow.totcars = sum(cars)
        fudge_cars = (desorow.totcars > 0) ? desorow.cars / desorow.totcars : 1.0
        dfcell.cars[rows] .= cars * fudge_cars
    end
end

# empirical curves fitted to DeSO data, see gridcharts.jl
logistic(x, x0, k) = 1 ./ (1 + exp(-k * (x - x0)))
fracAPformula(log_pd) = log_pd < 1.7 ? 0 : logistic(log_pd, 2.5, 2.75)
fracAPformula_pw(log_pd) = log_pd < 1.7 ? 0 : logistic(log_pd, 2.75, 2.75)

carpoly(x) = Polynomial(0.6696887920332156 - 0.02658599714105161*x - 0.01884416753214118*x^2)
carformula(log_pd) = log_pd < 0 ? carpoly(0.0) : carpoly(log_pd)

function setup(scenarios)
    if scenarios == "full"
        save_profile_aggregations()
    elseif scenarios == "minimal"
        save_profile_aggregations(["Logged"])
    else
        error("Please choose either 'full' or 'minimal'.")
    end
    savegeodata_DESO()
end

function savegeodata_DESO()
    dfgeo, dfdeso = buildDESOdata()
    CSV.write("$DATAFOLDER/geodata_DESO.csv", dfgeo)
end

# Geodataportalen
# https://www.geodata.se/geodataportalen/srv/swe/catalog.search
#     SE.PF Energiproduktionsanläggningar (NACE D) 
#     SE.PF Tillverkningsindustrier (NACE C) 


function mostfrequentelement(x)
    d = Dict{eltype(x), Int}()
    for e in x
        d[e] = get(d, e, 0) + 1
    end
    return argmax(d)
end

function openmap(ruta::Int; bing=false)
    east, north = decode_coords(ruta)
    lat, lon = AG.reproject((north, east), EPSG(3006), EPSG(4326))
    openmap(lon, lat; bing)
end

function openmap(lon::Real, lat::Real; bing=false)
    if bing
        url = "https://bing.com/maps/default.aspx?cp=$lat~$lon\"&\"lvl=18\"&\"style=a\"&\"sp=point.$(lat)_$(lon)_"
    else
        url = "http://maps.google.com/maps?t=k\"&\"q=loc:$lat+$lon"
    end
    # Extra quotes to avoid errors with special chars ? and &:
    # https://superuser.com/questions/36728/can-i-launch-urls-from-command-line-in-windows
    # https://discourse.julialang.org/t/quoting-special-characters-of-a-url-in-cmd-objects-on-windows/44324
    c = Cmd(`cmd /c start \"\" $url`, windows_verbatim=true)
    run(c)
end

"""readgeodata(selectcells, gridarea):

Returns a DataFrame (114799 x 15), Swedish 1 km cells in rows, important columns: pop, carsperHH, fracAP."""
function readgeodata(selectcells::String, gridarea="", cellids=Int[])
    if isempty(gridarea)
        text = ""
        gridnumber = 0
    else
        text = " for grid area $gridarea"
        gridnumber = parse(Int, gridarea[3])
    end

    println("    loading cell geodata$text...")
    df = CSV.read("$DATAFOLDER/geodata_DESO_roofs_new_cars.csv", DataFrame)
    
    if selectcells == "cells"
        ii = indexin(cellids, df.cellid) |> sort
        dfgeo = df[ii, :]
        return dfgeo
    else
        if selectcells == "all"
            lowerpop, upperpop = 1, Inf
        elseif selectcells == "rural"
            lowerpop, upperpop = 1, 200
        elseif selectcells == "urban"
            lowerpop, upperpop = 200, 1000
        elseif selectcells == "city"
            lowerpop, upperpop = 1000, Inf
        elseif selectcells == "fast"
            lowerpop, upperpop = 6000, Inf
        else
            error("Unrecognized selectcells, must be one of [all,rural,urban,city].")
        end
        rows = df.pop .>= lowerpop .&& df.pop .< upperpop
        if gridnumber > 0
            rows = rows .&& df.gridarea .== gridnumber
        end
        dfgeo = df[rows, :]
        return dfgeo
    end
end

"insertcoords!(df): Calculate X & Y coordinates using the polygons in column 1 and insert into the dataframe."
function insertcoords!(df)
    len = nrow(df)
    insertcols!(df, 2, :X => zeros(Int, len), :Y => zeros(Int, len)) 
    for row in eachrow(df)
        coordvect = GI.coordinates(row.geometry)[1]
        coords = reduce(hcat, coordvect)'       # combine into matrix
        row.X, row.Y = round.(Int, mean(coords, dims=1))
    end
    return df
end

"""
loadHDF5(filename, varnames...): Reads variables [varname1, varname2, ...] of the HDF5 file $DATAFOLDER/[filename].h5 and
    returns them as a NamedTuple. If no varnames are given, reads all variables in the file.
"""
function loadHDF5(filename, varnames...)
    h5open("$DATAFOLDER/$filename.h5", "r") do file
        varnames = (isempty(varnames) ? Tuple(keys(file)) : varnames)
        data = read(file, varnames...)
        varnames_symbols = Symbol.(varnames)
        return NamedTuple{varnames_symbols}(length(varnames) == 1 ? (data,) : data)
    end
end

function saveHDF5(x, filename="coincidence", varname="coincidence")
    h5open("$filename.h5", "w") do file
        file["/$varname", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
    end
end


function get_charge_samples!(k, average_charge, charge)
    for j = 1:1000
        chargingcars = sample(1:429, k, replace=false)      # random sample, select k of the 429 cars for charging
        average_charge[:, j] = sum(charge[:, chargingcars], dims=2) / k
    end
    ndx = sortperm(vec(maximum(average_charge, dims=1)))    # sort the 1000 samples by max charge over the year (save index only)
    return average_charge[:, ndx[1:10:1000]]                # choose every 10th sample, return avg charge for all 10 minute periods
end

function save_profile_aggregations(scenarios=["Logged", "Toymodel"]; n=100)
    # Runtime 22 + 17 + 51 seconds on laptop
    (; profilenumbers) = getparams(2, 3)

    hh, ap = loadHDF5("residentialdemand", "HHLoadProfile", "APTLoadProfile") # kWh per 15 min
    hh .*= 1000 * SLOTS_PER_HOUR    # convert to W
    ap .*= 1000 * SLOTS_PER_HOUR

    DemandHH = hh       # number of profiles must exceed max CustomersPerTransformer
    DemandAP = ap       # number of profiles must exceed max CustomersPerTransformer

    h5open("$DATAFOLDER/profile_aggregations_households.h5", "w") do file
        println("profilesHH...")
        @time x = randomize_profile_aggregations(DemandHH, profilenumbers, n; seed=23)
        file["/HH", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x    # total load
        x = 0; GC.gc()
        println("profilesAP...")
        @time x = randomize_profile_aggregations(DemandAP, profilenumbers, n; seed=24)
        file["/AP", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x    # total load
        x = 0; GC.gc()
    end

    dfgeo = CSV.read("$DATAFOLDER/geodata_DESO.csv", DataFrame)
    pv_regions = unique(dfgeo.region)

    h5open("$DATAFOLDER/profile_aggregations_PV.h5", "w") do h5file
        for (i, region) in enumerate(pv_regions)
            println("profilesPV $region...")
            
            # 1. Load the specific CSV for this region 
            filename = "$DATAFOLDER/pv_profiles_$region.csv"
            pv_data = CSV.read(filename, DataFrame)
            
            # 2. Process the data
            pv = coalesce.(Matrix(pv_data), 0.0)  # Replace missing values with 0.0
            pv[pv .< 0] .= 0
            pv .*= 1000 * SLOTS_PER_HOUR    # convert to W
            
            # 3. Create aggregations and save to HDF5 under the region name
            @time x = randomize_profile_aggregations(pv, profilenumbers, n; seed=26+i)
            h5file["/$region", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x
            
            # clean up memory before loading the next region
            x = 0; pv = 0; pv_data = 0; GC.gc() 
        end
    end

    for scenarioEV in scenarios
        if scenarioEV == "Logged"
            regions = ["default"]
            df = CSV.read("$DATAFOLDER/chargeenergy.csv", DataFrame)
            cc_2d = Matrix(df)
            chargedata = reshape(cc_2d, (size(cc_2d)..., 1))    # make 3D array with single region
            chargedata[chargedata .< 0] .= 0
        elseif scenarioEV == "Toymodel"
            regions = ["SE1", "SE2", "SE3", "SE4"]
            chargedata, cars = read_toymodel_charging()
        end

        h5open("$DATAFOLDER/profile_aggregations_EV_$scenarioEV.h5", "w") do file
            for (regnr, region) in enumerate(regions)
                println("profilesEV $scenarioEV $region...")
                cc = chargedata[:, :, regnr] * 1000 * SLOTS_PER_HOUR    # convert to W
                DemandEV = add_shifted_profiles(cc; periods=0, weeks=2)     # expands EV profiles 5x; total must exceed max carsperHH*CustomersPerTransformer

                @time x = randomize_profile_aggregations(DemandEV, profilenumbers, n; seed=25)
                file["/$region", chunk=HDF5.heuristic_chunk(x), filters=ZstdFilter()] = x ./ profilenumbers[1:size(x,2)]'   # coincidence (so divide by profilenumbers after summing to get mean)
            end
        end
    end
    nothing
end

random_indices(nindices, nsamples, niterations) = stack(sample(1:nindices, nsamples, replace=false) for i = 1:niterations)

function randomize_profile_aggregations(profiles, num_aggregates, n; seed=23)
    Random.seed!(seed)
    ntime, nprof = size(profiles)
    num_aggregates = num_aggregates[num_aggregates .<= nprof]
    len_agg = length(num_aggregates)
    sample_indexes = [random_indices(nprof, agg, n) for agg in num_aggregates]
    aggprofiles = zeros(Float32, ntime, len_agg, n)
    Threads.@threads for i = 1:len_agg
        for (j, samples) in enumerate(eachcol(sample_indexes[i]))
            @views aggprofiles[:, i, j] .= sum(profiles[:, samples], dims=2)
        end
    end
    return aggprofiles
end

"Expand the number of available 15-minute profiles by adding timeshifted profiles (e.g. +/- 2 hours, +/- 1 week)."
function add_shifted_profiles(profilemat; periods, weeks)
    nperiods, nprofiles = size(profilemat)
    combos = [(profile, period, week) for profile = 1:nprofiles for period = -periods:periods for week = -weeks:weeks]
    new_profilemat = zeros(nperiods, length(combos))
    for (i, combo) in enumerate(combos)
        profile, period, week = combo
        shift = period + week * 24 * 7 * SLOTS_PER_HOUR
        indexes = circshift(1:nperiods, shift)
        new_profilemat[:, i] .= profilemat[indexes, profile]
    end
    return new_profilemat
end

function read_toymodel_charging()
    df = CSV.read("$DATAFOLDER/Test_2_74_yes_15_min_2024.csv", DataFrame)
    cars = unique(df.trsp)
    nt, nc, np = 365 * 24 * SLOTS_PER_HOUR, length(cars), 4
    toymodel_charge = zeros(nt, nc, np)
    i = 1
    for t = 1:nt, c = 1:nc, p = 1:np
        toymodel_charge[t,c,p] = df.value[i]   # kWh/15min
        i += 1
    end
    return toymodel_charge, cars
end
