@testitem "Run model sbm_gwf (kinematic wave routing)" begin
    using Dates: DateTime
    include("testing_utils.jl")
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.dir_output = mktempdir()

    model = Wflow.Model(config)
    (; domain) = model

    @testset "initial states and depending variables" begin
        # test if states and depending variables are consistent between soil and groundwater
        # flow models
        (; subsurface_flow) = model.routing
        (; water_table_depth, unsaturated_store_capacity) = model.land.soil.variables
        (; land_indices) = model.domain.river.network
        @test all(
            water_table_depth .==
                subsurface_flow.parameters.top .-
                min.(subsurface_flow.variables.head, subsurface_flow.parameters.top),
        )
        @test all(unsaturated_store_capacity[land_indices] .== 0.0)
        @test all(
            subsurface_flow.variables.head[land_indices] .==
                subsurface_flow.parameters.top[land_indices],
        )
    end

    Wflow.run_timestep!(model)

    # test if the first timestep was written to the CSV file
    flush(model.writer.csv_writer.output_io)  # ensure the buffer is written fully to disk
    @testset "CSV output" begin
        row = csv_first_row(model.writer.csv_writer.output_path)

        @test row.time == DateTime("2000-06-01T00:00:00")
        @test row.Q_av ≈ 0.01619703129434486
        @test row.head ≈ 1.6466006412729106
    end

    @testset "first timestep" begin
        (; soil) = model.land

        @test model.clock.iteration == 1
        @test soil.parameters.theta_s[1] ≈ 0.44999998807907104
        @test soil.variables.runoff[1] == 0.0
        @test soil.variables.soil_evaporation[1] == 0.0
        @test soil.variables.transpiration[1] ≈ 3.5402352814410006e-9
        @test soil.variables.total_storage[1] ≈ 0.594859200902034
        @test soil.variables.total_storage[6] ≈ 0.6650260781409222 # river cell
    end

    # run the second timestep
    Wflow.run_timestep!(model)

    @testset "second timestep" begin
        (; soil) = model.land
        @test soil.parameters.theta_s[1] ≈ 0.44999998807907104
        @test soil.variables.runoff[1] == 0.0
        @test soil.variables.soil_evaporation[1] == 0.0
        @test soil.variables.transpiration[4] ≈ 1.1047988106735302e-8
        @test soil.variables.total_storage[1] ≈ 0.5946412481941371
        @test soil.variables.total_storage[6] ≈ 0.6468344274025224 # river cell
    end

    @testset "overland flow (kinematic wave)" begin
        q = model.routing.overland_flow.variables.q_average
        @test sum(q) ≈ 2.2319312569903814e-7
    end

    @testset "river domain (kinematic wave)" begin
        q = model.routing.river_flow.variables.q_average
        river = model.routing.river_flow
        @test sum(q) ≈ 0.03025208375758796
        @test q[6] ≈ 0.006665169891136884
        @test river.variables.storage[6] ≈ 4.037102927161714
        @test river.boundary_conditions.inwater[6] ≈ 0.0001323377399268941
        @test q[13] ≈ 0.0005348254420989118
        @test q[domain.river.network.order[end]] ≈ 0.006956110669004074
    end

    @testset "groundwater" begin
        gwf = model.routing.subsurface_flow
        @test gwf.boundary_conditions.river.variables.stage[1] ≈ 1.212479774379469
        @test gwf.variables.head[17:21] ≈ [
            1.2499617962076572,
            1.3146958617176479,
            1.7999999523162842,
            1.6201330681295285,
            1.3726090475101977,
        ]
        @test gwf.boundary_conditions.river.variables.flux[1] ≈ -0.000513462969509927
        @test gwf.boundary_conditions.drain.variables.flux[1] ≈ 0.0
        @test gwf.boundary_conditions.recharge.variables.rate[19] ≈ -1.6482866380610536e-8
    end

    @testset "no drains" begin
        config.model.drain__flag = false
        delete!(
            config.output.netcdf_grid.variables,
            "land_drain_water__to_subsurface_volume_flow_rate",
        )
        model = Wflow.Model(config)
        @test typeof.(
            Wflow.get_boundaries(model.routing.subsurface_flow.boundary_conditions),
        ) == (Wflow.RechargeModel, Wflow.GwfRiverModel, Nothing, Nothing)
    end

    Wflow.close_files(model; delete_output = false)
end

@testitem "Run sbm_gwf (local inertial routing)" begin
    # test complete run including logging entry TOML file (not set)
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")

    # test local-inertial option for river flow routing
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.dir_output = mktempdir()
    config.model.river_routing = "local_inertial"

    config.input.static["river_bank_water__elevation"] = "bankfull_elevation"
    config.input.static["river_bank_water__depth"] = "bankfull_depth"

    model = Wflow.Model(config)

    Wflow.run_timestep!(model)
    Wflow.run_timestep!(model)

    @testset "river domain (local inertial)" begin
        q = model.routing.river_flow.variables.q_average
        river = model.routing.river_flow
        @test sum(q) ≈ 0.021521084547539975
        @test q[6] ≈ 0.004598563634057708
        @test river.variables.storage[6] ≈ 6.169062629400154
        @test river.boundary_conditions.inwater[6] ≈ -9.510722621694914e-5
        @test q[13] ≈ 0.000389969767596223
        @test q[5] ≈ 0.004699224180900602
    end
    Wflow.close_files(model; delete_output = false)

    # test local-inertial option for river and overland flow routing
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.model.river_routing = "local_inertial"
    config.model.land_routing = "local_inertial"

    config.input.static["river_bank_water__elevation"] = "bankfull_elevation"
    config.input.static["river_bank_water__depth"] = "bankfull_depth"
    config.input.static["land_surface_water_flow__ground_elevation"] = "wflow_dem"

    pop!(Dict(config.state.variables), "land_surface_water__instantaneous_volume_flow_rate")
    config.state.variables.land_surface_water__depth = "h_av_land"
    config.state.variables.land_surface_water__x_component_of_instantaneous_volume_flow_rate = "qx_land"
    config.state.variables.land_surface_water__y_component_of_instantaneous_volume_flow_rate = "qy_land"

    model = Wflow.Model(config)
    Wflow.run_timestep!(model)
    Wflow.run_timestep!(model)

    @testset "river and land domain (local inertial)" begin
        q = model.routing.river_flow.variables.q_average
        @test sum(q) ≈ 0.021521072635048613
        @test q[6] ≈ 0.004598566560558798
        @test q[13] ≈ 0.00038996995865291496
        @test q[5] ≈ 0.004699203348707801
        h = model.routing.river_flow.variables.h
        @test h[6] ≈ 0.06169046479599844
        @test h[5] ≈ 0.059452526028619744
        @test h[13] ≈ 0.06377260202490082
        qx = model.routing.overland_flow.variables.qx
        qy = model.routing.overland_flow.variables.qy
        @test all(qx .== 0.0)
        @test all(qy .== 0.0)
    end
    Wflow.close_files(model; delete_output = false)

    # test with warm start
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.model.cold_start__flag = false

    model = Wflow.Model(config)
    (; domain) = model

    Wflow.run_timestep!(model)
    Wflow.run_timestep!(model)

    @testset "second timestep warm start" begin
        sbm = model.land
        @test sbm.soil.variables.runoff[1] == 0.0
        @test sbm.soil.variables.soil_evaporation[1] ≈ 3.2972938259285734e-9
        @test sbm.soil.variables.transpiration[1] ≈ 1.171601181097342e-8
    end

    @testset "river domain warm start (kinematic wave)" begin
        q = model.routing.river_flow.variables.q_average
        river_flow_model = model.routing.river_flow
        @test sum(q) ≈ 0.011927558704212266
        @test q[6] ≈ 0.002439237560893128
        @test river_flow_model.variables.storage[6] ≈ 2.2297897880708595
        @test river_flow_model.boundary_conditions.inwater[6] ≈ -1.4361419680049275e-5
        @test q[13] ≈ 6.915367636708339e-5
        @test q[domain.river.network.order[end]] ≈ 0.0024769176125029905
    end

    @testset "groundwater warm start" begin
        (; subsurface_flow) = model.routing
        @test subsurface_flow.boundary_conditions.river.variables.stage[1] ≈
            1.2030201719029363
        @test subsurface_flow.variables.head[17:21] ≈ [
            1.226363413451762,
            1.2844302137711752,
            1.7999999523162842,
            1.5860343731919113,
            1.2068931431179248,
        ]
        @test subsurface_flow.boundary_conditions.river.variables.flux[1] ≈
            -7.491067650398826e-5
        @test subsurface_flow.boundary_conditions.drain.variables.flux[1] ≈ 0.0
        @test subsurface_flow.boundary_conditions.recharge.variables.rate[19] ≈
            -1.6482866380610536e-8
    end

    Wflow.close_files(model; delete_output = false)
end

@testitem "overland flow warm start (kinematic wave)" begin
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.dir_output = mktempdir()
    config.model.cold_start__flag = false

    model = Wflow.Model(config)

    Wflow.run_timestep!(model)
    Wflow.run_timestep!(model)

    q = model.routing.overland_flow.variables.q_average
    @test sum(q) ≈ 1.4233852635648338e-5
end

@testitem "Drain flux, inwater and internal timestepping" begin
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.model.subsurface_water_flow__alpha_coefficient = 0.001

    model = Wflow.Model(config)
    gwf = model.routing.subsurface_flow
    drain = gwf.boundary_conditions.drain
    idx = model.domain.drain.network.land_indices
    area = model.domain.land.parameters.area[idx]

    Wflow.run_timestep!(model)

    net_runoff = model.land.soil.variables.net_runoff[idx[1]] * area[1]
    inwater = model.routing.overland_flow.boundary_conditions.inwater[idx[1]]

    @test drain.variables.flux_average[1] ≈ -2.0373447459781432e-7
    @test drain.variables.flux[1] ≈ 0.0
    @test -drain.variables.flux_average[1] + net_runoff ≈ inwater
end

@testitem "run wflow sbm_gwf" begin
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.dir_output = mktempdir()
    config.time.endtime = "2000-06-04"
    Wflow.run(config)
end

@testitem "water balance sbm with groundwater" begin
    tomlpath = joinpath(@__DIR__, "sbm_gwf_config.toml")
    config = Wflow.Config(tomlpath)
    config.dir_output = mktempdir()
    config.model.water_mass_balance__flag = true
    model = Wflow.Model(config)
    (; land_water_balance, routing) = model.mass_balance
    (; overland_water_balance, river_water_balance, subsurface_water_balance) = routing
    Wflow.run_timestep!(model)
    @testset "water balance first timestep" begin
        @test all(e -> abs(e) < 1.0e-9, land_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, land_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, overland_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, overland_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, river_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, river_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, subsurface_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, subsurface_water_balance.relative_error)
    end
    Wflow.run_timestep!(model)
    @testset "water balance second timestep" begin
        @test all(e -> abs(e) < 1.0e-9, land_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, land_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, routing.overland_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, routing.overland_water_balance.relative_error)
        @test all(re -> abs(re) < 1.0e-9, routing.overland_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, river_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, river_water_balance.relative_error)
        @test all(re -> abs(re) < 1.0e-9, river_water_balance.relative_error)
        @test all(e -> abs(e) < 1.0e-9, subsurface_water_balance.error)
        @test all(re -> abs(re) < 1.0e-9, subsurface_water_balance.relative_error)
    end
    Wflow.close_files(model; delete_output = false)
end
