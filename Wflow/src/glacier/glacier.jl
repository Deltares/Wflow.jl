abstract type AbstractGlacierModel end

"Struct for storing glacier model variables"
@with_kw struct GlacierVariables
    # Water within the glacier [mm]
    glacier_store::Vector{Float64}
    # Glacier melt [mm Δt⁻¹]
    glacier_melt::Vector{Float64}
end

"Initialize glacier model variables"
function GlacierVariables(
    dataset::NCDataset,
    config::Config,
    indices::Vector{CartesianIndex{2}},
)
    glacier_store = ncread(
        dataset,
        config,
        "glacier_ice__initial_leq_depth";
        sel = indices,
        defaults = 5500.0,
        type = Float64,
        fill = 0.0,
    )
    n = length(glacier_store)
    vars = GlacierVariables(;
        glacier_store = glacier_store,
        glacier_melt = fill(MISSING_VALUE, n),
    )
    return vars
end

"Struct for storing boundary condition (snow storage from a snow model) of a glacier model"
@with_kw struct SnowStateBC
    # Snow storage [mm]
    snow_storage::Vector{Float64}
end

"Struct for storing glacier HBV model parameters"
@with_kw struct GlacierHbvParameters
    # Threshold temperature for glacier melt [ᵒC]
    g_ttm::Vector{Float64}
    # Degree-day factor [mm ᵒC⁻¹ Δt⁻¹] for glacier
    g_cfmax::Vector{Float64}
    # Fraction of the snowpack on top of the glacier converted into ice [Δt⁻¹]
    g_sifrac::Vector{Float64}
    # Fraction covered by a glacier [-]
    glacier_frac::Vector{Float64}
    # Maximum snow to glacier conversion rate [mm Δt⁻¹]
    max_snow_to_glacier::Float64
end

"Glacier HBV model"
@with_kw struct GlacierHbvModel <: AbstractGlacierModel
    boundary_conditions::SnowStateBC
    parameters::GlacierHbvParameters
    variables::GlacierVariables
end

struct NoGlacierModel <: AbstractGlacierModel
    n::Int
end

"Initialize glacier HBV model parameters"
function GlacierHbvParameters(
    dataset::NCDataset,
    config::Config,
    indices::Vector{CartesianIndex{2}},
    land_parameters::LandParameters,
    dt::Second,
)
    (; water_fraction, river_fraction) = land_parameters
    g_ttm = ncread(
        dataset,
        config,
        "glacier_ice__melting_temperature_threshold";
        sel = indices,
        defaults = 0.0,
        type = Float64,
        fill = 0.0,
    )
    g_cfmax =
        ncread(
            dataset,
            config,
            "glacier_ice__degree_day_coefficient";
            sel = indices,
            defaults = 3.0,
            type = Float64,
            fill = 0.0,
        ) .* (dt / BASETIMESTEP)
    g_sifrac =
        ncread(
            dataset,
            config,
            "glacier_firn_accumulation__snowpack_dry_snow_leq_depth_fraction";
            sel = indices,
            defaults = 0.001,
            type = Float64,
            fill = 0.0,
        ) .* (dt / BASETIMESTEP)
    glacier_frac = ncread(
        dataset,
        config,
        "glacier_surface__area_fraction";
        sel = indices,
        defaults = 0.0,
        type = Float64,
        fill = 0.0,
    )
    # limit glacier fraction by land fraction
    glacier_frac = @. min(glacier_frac, max(1.0 - water_fraction - river_fraction), 0.0)
    max_snow_to_glacier = 8.0 * (dt / BASETIMESTEP)
    glacier_hbv_params =
        GlacierHbvParameters(; g_ttm, g_cfmax, g_sifrac, glacier_frac, max_snow_to_glacier)
    return glacier_hbv_params
end

"Initialize glacier HBV model"
function GlacierHbvModel(
    dataset::NCDataset,
    config::Config,
    indices::Vector{CartesianIndex{2}},
    land_parameters::LandParameters,
    dt::Second,
    bc::SnowStateBC,
)
    params = GlacierHbvParameters(dataset, config, indices, land_parameters, dt)
    vars = GlacierVariables(dataset, config, indices)
    model =
        GlacierHbvModel(; boundary_conditions = bc, parameters = params, variables = vars)
    return model
end

"Update glacier HBV model for a single timestep"
function update!(model::GlacierHbvModel, atmospheric_forcing::AtmosphericForcing)
    (; temperature) = atmospheric_forcing
    (; glacier_store, glacier_melt) = model.variables
    (; snow_storage) = model.boundary_conditions
    (; g_ttm, g_cfmax, g_sifrac, glacier_frac, max_snow_to_glacier) = model.parameters

    n = length(temperature)

    threaded_foreach(1:n; basesize = 1000) do i
        snow_storage[i], _, glacier_store[i], glacier_melt[i] = glacier_hbv(
            glacier_frac[i],
            glacier_store[i],
            snow_storage[i],
            temperature[i],
            g_ttm[i],
            g_cfmax[i],
            g_sifrac[i],
            max_snow_to_glacier,
        )
    end
    return nothing
end

function update!(model::NoGlacierModel, atmospheric_forcing::AtmosphericForcing)
    return nothing
end

# wrapper methods
get_glacier_melt(model::NoGlacierModel) = Zeros(model.n)
get_glacier_melt(model::AbstractGlacierModel) = model.variables.glacier_melt
get_glacier_fraction(model::NoGlacierModel) = Zeros(model.n)
get_glacier_fraction(model::AbstractGlacierModel) = model.parameters.glacier_frac
get_glacier_store(model::NoGlacierModel) = Zeros(model.n)
get_glacier_store(model::AbstractGlacierModel) = model.variables.glacier_store
