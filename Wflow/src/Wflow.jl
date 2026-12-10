module Wflow

import BasicModelInterface as BMI

using Accessors: @optic, @reset, PropertyLens
using Base.Threads: nthreads
using CFTime: CFTime, monthday, dayofyear
using CompositionsBase: decompose
using Dates:
    Dates,
    Second,
    Minute,
    Hour,
    Day,
    Month,
    year,
    TimeType,
    DatePeriod,
    TimePeriod,
    Date,
    DateTime,
    now,
    isleapyear,
    datetime2unix,
    canonicalize
using DelimitedFiles: readdlm
using FillArrays: Zeros
using EnumX: @enumx, EnumX
using Glob: glob
using Graphs:
    add_edge!,
    add_vertex!,
    DiGraph,
    dst,
    edges,
    Graph,
    Graphs,
    induced_subgraph,
    inneighbors,
    is_cyclic,
    ne,
    nv,
    outneighbors,
    SimpleDiGraph,
    src,
    topological_sort_by_dfs,
    vertices
using LoggingExtras:
    ConsoleLogger,
    Debug,
    EarlyFilteredLogger,
    Error,
    FormatLogger,
    Info,
    LogLevel,
    MinLevelLogger,
    NullLogger,
    TeeLogger,
    Warn,
    with_logger
using NCDatasets:
    NCDatasets, NCDataset, CFVariable, dimnames, dimsize, nomissing, defDim, defVar, path
using OrderedCollections: OrderedDict
using Parameters: @with_kw
using Polyester: @batch
using ProgressLogging: @progress
using PropertyDicts: PropertyDict
using StaticArrays: SVector, pushfirst, setindex
using Statistics: mean, median, quantile!
using TerminalLoggers: TerminalLogger
using TOML: TOML

const VERSION =
    VersionNumber(TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))["version"])

const GRAVITATIONAL_ACCELERATION = 9.80665 # m s⁻²
const WATER_DENSITY = 1.0e3 # [kg m⁻³]
# standard sea level density of air at 101.325 kPa and 15 °C
const AIR_DENSITY = 1.225 # [kg m⁻³]
const AIR_SPECIFIC_HEAT_CAPACITY = 1005.0 # [J kg⁻¹ K⁻¹]
const WATER_KINEMATIC_VISCOSITY = 1.16e-6 # [m² s⁻¹]
# local drain direction pit [-]
const LDD_PIT = 5
const STANDARD_HEIGHT_AGROMETEOROLOGY = 2.0 # [m]
# FAO minimum wind speed for computation aerodynamic resistance to consider vapour exchange
# on the surface induced by air buoyancy and layer instability effects.
const FAO_MINIMUM_WIND_SPEED = 0.5 # [m s⁻¹]

"""
    Clock{T}

Simulation clock that keeps track of the model time.

# Fields
- `time::T`: current model time, in the calendar of `config.time.calendar`. It equals
  `starttime` before the first timestep; `advance!` moves it to the end of the timestep
  that is computed next (right-labeling).
- `iteration::Int`: number of timesteps taken since `starttime`.
- `dt_sec::Second`: model timestep as a `Dates.Period`, used for calendar arithmetic on
  `time`.
- `dt::Float64`: model timestep [s], used in model computations.

`dt_sec` and `dt` are constant: both are set from `config.time.timestepsecs` at
initialization.
"""
mutable struct Clock{T}
    time::T
    iteration::Int
    const dt_sec::Second
    const dt::Float64
end

function Clock(config)
    # this constructor is used by reset_clock!, since if the Clock has already
    # been constructed before, the config is complete
    starttime = cftime(config.time.starttime, config.time.calendar)
    dt = config.time.timestepsecs
    dt_sec = Second(dt)
    return Clock(starttime, 0, dt_sec, dt)
end

function Clock(config, reader)
    nctimes = reader.dataset_times

    # if the timestep is not given, use the difference between netCDF time 1 and 2
    if isnothing(config.time.timestepsecs)
        timestepsecs = Dates.value(Second(nctimes[2] - nctimes[1]))
        config.time.timestepsecs = timestepsecs
    end
    dt = config.time.timestepsecs
    dt_sec = Second(dt)

    # if the config file does not have a start or endtime, follow the netCDF times
    # and add them to the config
    if isnothing(config.time.starttime)
        starttime = first(nctimes) - dt_sec
        config.time.starttime = starttime
    end
    if isnothing(config.time.endtime)
        endtime = last(nctimes)
        config.time.endtime = endtime
    end

    if config.fews_run__flag
        config.time.starttime += dt_sec
    end
    starttime = cftime(config.time.starttime, config.time.calendar)

    return Clock(starttime, 0, dt_sec, dt)
end

abstract type AbstractModel{T} end
abstract type AbstractLandModel end
abstract type AbstractMassBalance end

# different model types (used for dispatch)
abstract type AbstractModelType end
struct SbmModel <: AbstractModelType end         # "sbm" type / sbm_model.jl
struct SbmGwfModel <: AbstractModelType end      # "sbm_gwf" type / sbm_gwf_model.jl
struct SedimentModel <: AbstractModelType end    # "sediment" type / sediment_model.jl

abstract type AbstractDemandModel end
abstract type AbstractAllocationModel end

include("units.jl")
include("config_structure.jl")
include("config_utils.jl")
include("config_init.jl")
include("io.jl")
include("network.jl")
include("routing/routing.jl")
include("domain.jl")

"""
    Model{R <: Routing, L <: AbstractLandModel, M <: AbstractMassBalance, W <: Writer, T <: AbstractModelType} <: AbstractModel{T}

Composite type that represents all different aspects of a Wflow Model, such as the network,
parameters, clock, configuration and input and output.
"""
struct Model{
        R <: Routing,
        L <: AbstractLandModel,
        M <: AbstractMassBalance,
        W <: Writer,
        T <: AbstractModelType,
    } <: AbstractModel{T}
    config::Config                  # all configuration options
    domain::Domain                  # domain connectivity (network) and shared parameters
    routing::R                      # routing model (horizontal fluxes), moves along network
    land::L                         # land model simulating vertical fluxes, independent of each other
    mass_balance::M                 # mass balance error
    clock::Clock                    # to keep track of simulation time
    reader::NCReader                # provides the model with dynamic input
    writer::W                       # writes model output
    type::T                         # model type
end

"""
   Model(config::Config)::Model

Initialization of a `Model` based on the `config` object (parsed configuration TOML file
with input, model and output settings).
"""
function Model(config::Config)::Model
    model_type = config.model.type

    @info "Initialize model variables for model type `$model_type`."

    type = if model_type == ModelType.sbm
        SbmModel()
    elseif model_type == ModelType.sbm_gwf
        SbmGwfModel()
    elseif model_type == ModelType.sediment
        SedimentModel()
    end

    return Model(config, type)
end

# prevent a large printout of model components and arrays
Base.show(io::IO, ::AbstractModel{T}) where {T} = print(io, "model of type ", T)

const MISSING_VALUE = Float64(NaN)

include("forcing.jl")
include("vegetation/parameters.jl")
include("vegetation/rainfall_interception.jl")
include("vegetation/canopy.jl")
include("snow/snow_process.jl")
include("snow/snow.jl")
include("glacier/glacier_process.jl")
include("glacier/glacier.jl")
include("surfacewater/runoff.jl")
include("soil/soil.jl")
include("soil/soil_process.jl")
include("land_surface_temperature.jl")
include("sbm.jl")
include("routing/utils.jl")
include("routing/timestepping.jl")
include("routing/subsurface/connectivity.jl")
include("routing/subsurface/groundwater.jl")
include("routing/subsurface/lateral_subsurface_flow.jl")
include("routing/subsurface/subsurface_process.jl")
include("routing/subsurface/boundary_conditions.jl")
include("routing/surface/reservoir.jl")
include("routing/surface/floodplain.jl")
include("routing/surface/surface_flow.jl")
include("routing/surface/surface_kinwave.jl")
include("routing/surface/surface_staggered_scheme.jl")
include("routing/surface/surface_routing.jl")
include("routing/surface/surface_process.jl")
include("demand/water_demand.jl")
include("sbm_model.jl")
include("sediment/erosion/erosion_process.jl")
include("sediment/erosion/rainfall_erosion.jl")
include("sediment/erosion/overland_flow_erosion.jl")
include("sediment/erosion/soil_erosion.jl")
include("sediment/erosion/river_erosion.jl")
include("sediment/sediment_transport/deposition.jl")
include("sediment/sediment_transport/transport_capacity_process.jl")
include("sediment/sediment_transport/transport_capacity.jl")
include("sediment/sediment_transport/overland_flow_transport.jl")
include("sediment/sediment_transport/land_to_river.jl")
include("sediment/sediment_transport/river_transport.jl")
include("erosion.jl")
include("sediment_flux.jl")
include("sediment_model.jl")
include("routing/initialize_routing.jl")
include("sbm_gwf_model.jl")
include("standard_name/standard_name_utils.jl")
include("standard_name/standard_name_domain.jl")
include("standard_name/standard_name_routing.jl")
include("standard_name/standard_name_sbm.jl")
include("standard_name/standard_name_sediment.jl")

const STANDARD_NAME_MAPS = (
    ("sbm", sbm_standard_name_map, LandHydrologySBM),
    ("sediment", sediment_standard_name_map, SoilLossModel),
    ("domain", domain_standard_name_map, Domain),
    ("routing", routing_standard_name_map, Routing),
)

include("utils.jl")
include("bmi.jl")
include("subdomains.jl")
include("logging.jl")
include("states.jl")
include("mass_balance.jl")

"""
    run(tomlpath::AbstractString; silent = false)
    run(config::Config)
    run!(model::Model)
    run()

Run an entire simulation starting either from a path to a TOML settings file, a prepared
`Config` object, or an initialized `Model` object. This allows more flexibility if you want
to for example modify a `Config` before initializing the `Model`. Logging to a file is only
part of the `run(tomlpath::AbstractString)` method. To avoid logging to the terminal, set
the `silent` keyword argument to `true`, or put that in the TOML.

The 0 argument version expects ARGS to contain a single entry, pointing to the TOML path.
This makes it easier to start a run from the command line without having to escape quotes:

    julia -e "using Wflow; Wflow.run()" "path/to/config.toml"
"""
function run(tomlpath::AbstractString; silent = nothing)
    config = Config(tomlpath)
    # if the silent kwarg is not set, check if it is set in the TOML
    if isnothing(silent)
        silent = config.logging.silent
    end
    logger, logfile = init_logger(config; silent)
    with_logger(logger) do
        @info "Wflow version `v$VERSION`"
        # to catch stacktraces in the log file a try-catch is required
        try
            run(config)
        catch e
            # avoid logging backtrace for the single line FEWS log format
            # that logger also uses SimpleLogger which doesn't result in a good backtrace
            if config.fews_run__flag
                @error "Wflow simulation failed" exception = e _id = :wflow_run
            else
                @error "Wflow simulation failed" exception = (e, catch_backtrace()) _id =
                    :wflow_run
            end
            rethrow()
        finally
            close(logfile)
        end
    end
    return nothing
end

function run(config::Config)
    model = Model(config)
    load_fixed_forcing!(model)
    run!(model)
    return model
end

function run_timestep!(model::Model; update_func = update_model!, write_model_output = true)
    (; mass_balance) = model
    advance!(model.clock)
    load_dynamic_input!(model)
    storage_prev!(model, mass_balance)
    update_func(model)
    compute_mass_balance!(model, mass_balance)
    if write_model_output
        write_output(model)
    end
    return nothing
end

function run!(model::Model; close_files = true)
    (; config, writer, clock) = model

    model_type = config.model.type

    # determine timesteps to run
    starttime = clock.time
    dt = clock.dt_sec
    endtime = cftime(config.time.endtime, config.time.calendar)
    times = range(starttime + dt, endtime; step = dt)

    @info "Run information" model_type = String(Symbol(model_type)) starttime dt endtime nthreads()
    runstart_time = now()
    @progress for (i, time) in enumerate(times)
        @debug "Starting timestep." time i now()
        run_timestep!(model)
    end
    @info "Simulation duration: $(canonicalize(now() - runstart_time))"

    # write output state netCDF
    if !isnothing(writer.endstate_writer.output_path)
        @info "Write output states to netCDF file `$(writer.endstate_writer.output_path)`."
    end
    write_netcdf_timestep(model, writer.endstate_writer)

    reset_clock!(model.clock, config)

    # option to support running function twice without re-initializing
    # and thus opening the netCDF files
    if close_files
        Wflow.close_files(model; delete_output = false)
    end

    # Write config to dir_output, to archive what settings were used
    if !isnothing(config.dir_output)
        src = normpath(config.path)
        dst = output_path(config, basename(src))

        if src == dst
            @debug "Not writing config as the input path is equal to the output path."
        else
            @debug "Writing configuration." dst
            open(dst, "w") do io
                TOML.print(io, to_dict(config); sorted = true)
            end
        end
    end
    return nothing
end

function run()
    usage = "Usage: julia -e 'using Wflow; Wflow.run()' 'path/to/config.toml'"
    n = length(ARGS)
    if n != 1
        throw(ArgumentError(usage))
    end
    toml_path = only(ARGS)
    if !isfile(toml_path)
        throw(ArgumentError("File not found: $(toml_path)\n" * usage))
    end
    return run(toml_path)
end

end # module
