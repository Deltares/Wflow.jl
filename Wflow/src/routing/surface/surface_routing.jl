"""
    surface_routing!(model)

Run surface routing (land and river) for a single timestep. Kinematic wave for overland flow
and kinematic wave or local inertial model for river flow.
"""
function surface_routing!(model)
    (; land, routing, domain, config, clock) = model
    (; soil, runoff, allocation) = land
    (; overland_flow, river_flow, subsurface_flow) = routing
    (; reservoir) = river_flow.boundary_conditions

    # correct overland flow water levels in case of reinfiltration
    if config.model.land_surface_water_reinfiltration__flag
        update_overland_flow_and_depth!(overland_flow, soil, domain, clock.dt)
    end

    # update lateral inflow for kinematic wave overland flow
    update_lateral_inflow!(
        overland_flow,
        (; soil, allocation, subsurface_flow),
        domain,
        config,
        clock.dt,
    )
    # run kinematic wave overland flow
    update_overland_flow_model!(overland_flow, domain.land, clock.dt)

    # update lateral inflow river flow
    update_lateral_inflow!(
        river_flow,
        (; allocation = river_flow.allocation, runoff, overland_flow, subsurface_flow),
        domain,
        clock.dt,
    )
    # update reservoir inflow (overland and subsurface flow), inflow from river flow is
    # added within the river routing scheme
    update_inflow!(
        reservoir,
        river_flow,
        (; overland_flow, subsurface_flow),
        domain.reservoir.network,
    )
    if using_observed_outflow(reservoir, config)
        @debug log_message_observed_outflow(reservoir)
    end
    # update river flow
    update_river_flow_model!(river_flow, domain, clock)
    return nothing
end

"""
    surface_routing!(
    model::Model{R},
) where {
    R <: Routing{
        <:OverlandFlowModel{<:LocalInertial},
        <:RiverFlowModel{<:LocalInertial},
    },
}

Run surface routing (land and river) for a model type that contains the routing components
`OverlandFlowModel{<:LocalInertial}` and `RiverFlowModel{<:LocalInertial}` for a single
timestep.
"""
function surface_routing!(
        model::Model{R},
    ) where {
        R <: Routing{<:OverlandFlowModel{<:LocalInertial}, <:RiverFlowModel{<:LocalInertial}},
    }
    (; routing, land, domain, clock, config) = model
    (; soil, runoff, allocation) = land
    (; overland_flow, river_flow, subsurface_flow) = routing
    (; reservoir) = river_flow.boundary_conditions

    update_bc_overland_flow_model!(
        overland_flow,
        (;
            soil,
            runoff,
            land_allocation = allocation,
            river_allocation = river_flow.allocation,
            subsurface_flow,
        ),
        config,
        domain,
        clock.dt,
    )
    # update reservoir inflow (subsurface flow), inflow from river and overland flow is
    # added within the river and overland routing schemes
    update_inflow!(reservoir, river_flow, subsurface_flow, domain.reservoir.network)
    if using_observed_outflow(reservoir, config)
        @debug log_message_observed_outflow(reservoir)
    end
    # update overland and river flow
    update_overland_flow_model!(overland_flow, river_flow, domain, clock)

    return nothing
end
