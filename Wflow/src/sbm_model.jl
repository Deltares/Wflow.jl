"""
	Model(config::Config, type::SbmModel)

Initial part of the SBM model concept. Reads the input settings and data as defined in the
Config object. Will return a Model that is ready to run.
"""
function Model(config::Config, type::SbmModel)
    # unpack the paths to the netCDF files
    static_path = input_path(config, config.input.path_static)
    dataset = NCDataset(static_path)

    reader = NCReader(config)
    clock = Clock(config, reader)

    @info "General model settings." (;
        snow = config.model.snow__flag,
        gravitational_snow_transport = config.model.snow_gravitational_transport__flag,
        glacier = config.model.glacier__flag,
        reservoirs = config.model.reservoir__flag,
        pits = config.model.pit__flag,
        water_demand = do_water_demand(config),
    )...

    domain = Domain(dataset, config, type)

    land_hydrology = LandHydrologySBM(dataset, config, domain.land)
    routing = Routing(dataset, config, domain, land_hydrology.soil, type)
    mass_balance = HydrologicalMassBalance(domain, routing.subsurface_flow, config)

    (; maximum_number_of_layers) = land_hydrology.soil.parameters
    modelmap = (land = land_hydrology, routing, mass_balance)
    writer = Writer(
        config,
        modelmap,
        domain,
        dataset;
        extra_dim = (name = "layer", value = Float64.(1:(maximum_number_of_layers))),
    )
    close(dataset)

    model = Model(
        config,
        domain,
        routing,
        land_hydrology,
        mass_balance,
        clock,
        reader,
        writer,
        SbmModel(),
    )

    set_states!(model)

    @info "Initialized model"
    return model
end

"Update the `sbm` or `sbm_gwf` model type for a single timestep"
function update_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    update_interception_model!(model)
    update_snow_model!(model)
    update_glacier_model!(model)
    update_open_water_runoff_model!(model)
    update_water_demand_model!(model)
    update_water_allocation_model!(model)
    update_soil_water_model!(model)
    update_land_surface_temperature!(model)
    update_subsurface_flow_model!(model)
    update_soil_water_storage!(model)
    surface_routing!(model)
    update_total_water_storage!(model)
    return nothing
end

"Update interception model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_interception_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, clock) = model

    dt = tosecond(clock.dt)
    update_interception_model!(land, dt)
    return nothing
end

"Update snow model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_snow_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, domain, config, clock) = model

    dt = tosecond(clock.dt)
    update_snow_model!(land, domain, config, dt)
    return nothing
end

"Update glacier model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_glacier_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, clock) = model

    dt = tosecond(clock.dt)
    update_glacier_model!(land, dt)
    return nothing
end

"Update open water runoff model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_open_water_runoff_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, routing, domain, clock) = model

    dt = tosecond(clock.dt)
    update_open_water_runoff_model!(land, routing, domain, dt)
    return nothing
end

"Update water demand model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_water_demand_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, config, clock) = model

    dt = tosecond(clock.dt)
    update_water_demand_model!(land, config, dt)
    return nothing
end

"Update water allocation model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_water_allocation_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, routing, domain, clock) = model

    dt = tosecond(clock.dt)
    update_water_allocation_model!(land, routing, domain, dt)
    return nothing
end

"Update soil water model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_soil_water_model!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, domain, config, clock) = model
    dt = tosecond(clock.dt)
    update_soil_water_model!(land, domain, config, dt)
    return nothing
end

"Update land surface temperature model component of model type `sbm` or `sbm_gwf for a single timestep"
function update_land_surface_temperature!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, domain, config) = model
    update_land_surface_temperature!(land, domain, config)
    return nothing
end

"Update subsurface flow model component of model type `sbm` for a single timestep"
function update_subsurface_flow_model!(model::AbstractModel{<:SbmModel})

    (; routing, land, domain, config, clock) = model
    (; soil, allocation) = land
    (; kv_profile) = soil.parameters
    (; boundary_conditions) = routing.subsurface_flow

    dt = tosecond(clock.dt)

    # set river stage and storage (subsurface flow boundary)
    update_river_storage_stage!(boundary_conditions.river, routing.river_flow)

    # exchange of recharge [m s⁻¹] between SBM soil model and subsurface flow domain
    boundary_conditions.recharge.variables.rate .= soil.variables.recharge
    if do_water_demand(config)
        @. boundary_conditions.recharge.variables.rate -=
            allocation.variables.actual_groundwater_abstraction
    end

    # update lateral subsurface flow domain (kinematic wave)
    kh_layered_profile!(soil, routing.subsurface_flow, kv_profile)
    update_subsurface_flow_model!(routing.subsurface_flow, soil, domain, dt)

    return nothing
end

"Update soil water storage of model type `sbm` for a single timestep"
function update_soil_water_storage!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; land, routing, clock) = model
    dt = tosecond(clock.dt)
    update_soil_water_storage!(land, routing, dt)
    return nothing
end

"""
Update of the total water storage at the end of each timestep per model cell.
"""
function update_total_water_storage!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; routing, land, domain) = model

    update_total_water_storage!(land, domain, routing)
    return nothing
end

function set_states!(model::AbstractModel{<:Union{SbmModel, SbmGwfModel}})
    (; routing, land, domain, config) = model
    land_v = routing.overland_flow.variables
    river_v = routing.river_flow.variables

    (;
        river_routing,
        land_routing,
        cold_start__flag,
        reservoir__flag,
        floodplain_1d__flag,
    ) = config.model

    # read and set states in model object if cold_start=false
    if !cold_start__flag
        nriv = length(domain.river.network.indices)
        instate_path = input_path(config, config.state.path_input)
        @info "Set initial conditions from state file `$instate_path`."
        set_states!(instate_path, model; dimname = :layer)

        update_diagnostic_vars!(land.soil)

        if land_routing == RoutingType.kinematic_wave
            (; surface_flow_width, flow_length) = domain.land.parameters
            # make sure land cells with zero flow width are set to zero q and h
            for i in eachindex(surface_flow_width)
                if surface_flow_width[i] <= 0.0
                    land_v.q[i] = 0.0
                    land_v.h[i] = 0.0
                end
            end
            land_v.storage .= land_v.h .* surface_flow_width .* flow_length
        elseif land_routing == RoutingType.local_inertial
            (; river_location, x_length, y_length) = domain.land.parameters
            (; flow_width, flow_length) = domain.river.parameters
            (; bankfull_storage) = routing.river_flow.parameters
            for i in eachindex(land_v.storage)
                if river_location[i]
                    j = domain.land.network.river_indices[i]
                    if land_v.h[i] > 0.0
                        land_v.storage[i] =
                            land_v.h[i] * x_length[i] * y_length[i] + bankfull_storage[j]
                    else
                        land_v.storage[i] = river_v.h[j] * flow_width[j] * flow_length[j]
                    end
                else
                    land_v.storage[i] = land_v.h[i] * x_length[i] * y_length[i]
                end
            end
        end
        if config.model.type == ModelType.sbm
            (; water_table_depth, storage, head) = routing.subsurface_flow.variables
            (; specific_yield, soil_thickness, top) = routing.subsurface_flow.parameters
            @. water_table_depth = land.soil.variables.water_table_depth
            @. head = top - water_table_depth
            @. storage =
                specific_yield *
                (soil_thickness - water_table_depth) *
                domain.land.parameters.area
        elseif config.model.type == ModelType.sbm_gwf
            (; subsurface_flow) = routing
            subsurface_flow.variables.storage .=
                saturated_thickness(subsurface_flow) .* subsurface_flow.parameters.area .*
                storativity(subsurface_flow)
        end
        # only set active cells for river (ignore boundary conditions/ghost points)
        (; flow_width, flow_length) = domain.river.parameters
        river_v.storage[1:nriv] .=
            river_v.h[1:nriv] .* flow_width[1:nriv] .* flow_length[1:nriv]

        if floodplain_1d__flag && river_routing != RoutingType.kinematic_wave
            initialize_storage!(routing.river_flow, domain, nriv)
        end

        if reservoir__flag
            # storage must be re-initialized after loading the state with the current
            # waterlevel otherwise the storage will be based on the initial water level
            reservoirs = routing.river_flow.boundary_conditions.reservoir
            reservoirs.variables.storage .= initialize_storage(
                reservoirs.parameters.storage_curve_type,
                reservoirs.parameters.area,
                reservoirs.variables.waterlevel,
                reservoirs.parameters.storage_waterlevel_curve,
            )
        end
    else
        @info "Set initial conditions from default values."
    end
    return nothing
end
