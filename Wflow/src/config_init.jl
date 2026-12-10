argument_error(msg::String) = throw(ArgumentError(msg))

# Use convert_value wrapper to avoid type piracy
convert_value(::Type{<:PropertyDict}, dict::AbstractDict{String}) = PropertyDict(dict)
convert_value(::Type{LogLevel}, level::Int) = LogLevel(level)
convert_value(::Type{Vector{T}}, v::Vector) where {T <: AbstractConfigSection} =
    init_config_section.(T, v)

function convert_value(::Type{T}, value::Any) where {T}
    if value isa T
        return value
    elseif T isa Union
        T_ = get_something_type(T)
        if T_ <: AbstractConfigSection
            return init_config_section(T_, value)
        elseif T_ == VersionNumber
            return VersionNumber(value)
        else
            return convert(T_, value)
        end
    else
        return convert(T, value)
    end
end

convert_value(::Type{Union{Nothing, DateTime}}, s::AbstractString) = DateTime(s)

function convert_value(::Type{LogLevel}, input_string::String)
    level = get(log_level_map, lowercase(input_string), missing)
    ismissing(level) && argument_error(
        "Invalid loglevel = $input_string in the [logging] section of the TOML, must be one of $(keys(log_level_map)).",
    )
    return level
end

# Automatically convert strings into enumerator instances
function convert_value(
        ::Type{T},
        option_string::String,
    ) where {T <: Union{Nothing, EnumX.Enum}}
    option = Symbol(add_leading_underscore(option_string))
    for instance in instances(get_something_type(T))
        if option == Symbol(instance)
            return instance
        end
    end
    throw(
        ArgumentError(
            "Invalid value $option_string in the TOML, must be one of $(option_names(T)).",
        ),
    )
end

"""
Initialize the configuration section of type T<:AbstractConfigSection. If T itself contains fields of
type <:AbstractConfigSection, this function works recursively.
"""
function init_config_section(
        ::Type{T},
        dict::AbstractDict{String}
    )::T where {T <: AbstractConfigSection}
    args = Dict{Symbol, Any}()
    all_target_fields = fieldnames(T)

    for (option_string, value) in dict
        option = Symbol(option_string)
        if option in all_target_fields
            target_arg_type = fieldtype(T, option)
            # Recursively call this function if the target type is a AbstractConfigSection
            args[option] = if target_arg_type <: AbstractConfigSection
                init_config_section(target_arg_type, value)
            else
                try
                    convert_value(target_arg_type, value)
                catch
                    argument_error(
                        "Couldn't convert the value $option_string = $value in the TOML section $(section_name(T)) " *
                            "to the target type $target_arg_type.",
                    )
                end
            end
        else
            @warn "'$option_string' is not recognized as a valid field of the $(section_name(T)) section in the TOML, " *
                "this will be ignored."
        end
    end

    try
        return T(; args...)
    catch
        argument_error(
            "Couldn't parse the $(section_name(T)) section in the TOML with data $dict, check for missing mandatory fields.",
        )
    end
end

init_config_section_default(
    type::Type{<:AbstractConfigSection},
    dict::AbstractDict{String}
) = invoke(
    init_config_section,
    Tuple{Type{<:AbstractConfigSection}, AbstractDict{String}},
    type,
    dict,
)

init_config_section(::Type{T}, data::Any) where {T <: AbstractConfigSection} =
    argument_error(
    "Couldn't parse the $(section_name(T)) section in the TOML with data $data, must be a section.",
)

# Option 1 and 2 (see struct InputEntry)
function init_config_section(::Type{InputEntry}, dict::AbstractDict{String})
    netcdf_variable_name = get(dict, "netcdf_variable_name", nothing)
    value = get(dict, "value", nothing)

    if !isnothing(netcdf_variable_name)
        # Option 1
        len = missing

        for field_name in ("scale", "offset", "layer")
            if haskey(dict, field_name)
                value = dict[field_name]
                # Convert scalar to vector
                value = (value isa Number) ? [value] : value
                dict[field_name] = value
                if !ismissing(len) && length(value) != len
                    throw(
                        ArgumentError(
                            "In the TOML [input] section with netcdf variable name $netcdf_variable_name," *
                                "the 'scale' 'offset' and 'layer' values must all have the same length if provided.",
                        ),
                    )
                else
                    len = length(value)
                end
            end
        end

        # Add a proper amount of the default values
        len = coalesce(len, 0)
        !haskey(dict, "scale") && (dict["scale"] = ones(len))
        !haskey(dict, "offset") && (dict["offset"] = zeros(len))

        # Invoke default method
        return init_config_section_default(InputEntry, dict)
    elseif value isa String
        # Option 3
        return InputEntry(; external_name = value)
    elseif !isnothing(value)
        # Option 2
        return InputEntry(; value)
    end
    argument_error("Couldn't parse the section under [input] in the TOML with data $dict.")
end

# Option 3 (see struct InputEntry)
init_config_section(::Type{InputEntry}, external_name::String) = InputEntry(; external_name)
Base.convert(::Type{InputEntry}, external_name::String) = InputEntry(; external_name)
Base.convert(::Type{InputEntry}, value::Number) = InputEntry(; value)

convert_value(::Type{IndexSection}, i::Int) = IndexSection(; i)
convert_value(::Type{IndexSection}, dict::AbstractDict{String}) =
    init_config_section_default(IndexSection, dict)
init_config_section(::Type{IndexSection}, i::Int) = IndexSection(; i)

function init_config_section(::Type{InputEntries}, dict::AbstractDict{String})
    input_entries = InputEntries(
        Dict(key => init_config_section(InputEntry, value) for (key, value) in dict),
    )
    return input_entries
end

function init_config_section(::Type{InputSection}, dict::AbstractDict{String})
    # Move flexible part of the input section into input.location_maps
    location_maps = Dict{String, Any}()
    for key in collect(keys(dict))
        if key ∉ input_field_names
            location_maps[key] = pop!(dict, key)
        end
    end
    dict["_location_maps"] = location_maps
    # Invoke default method
    input = init_config_section_default(InputSection, dict)

    # Check whether there is overlap in specified parameters
    overlap = intersect(keys(input.static), keys(input.forcing), keys(input.cyclic))
    if !isempty(overlap)
        argument_error(
            "These parameters were specified in more than one of the static, forcing and cyclic" *
                "sections of the [input] in the TOML: $overlap.",
        )
    end

    return input
end

function init_config_section(::Type{NetCDFScalarVariable}, dict::AbstractDict{String})
    for key in ("name", "parameter")
        !haskey(dict, key) && throw(
            ArgumentError(
                "A variable in a [[output.netcdf_scalar.variable]] section in the TOML is missing the mandatory field $key.",
            ),
        )
    end

    if haskey(dict, "map")
        dict["_location_dim"] = dict["map"]
    elseif haskey(dict, "location")
        dict["_location_dim"] = dict["location"]
    else
        throw(
            ArgumentError(
                "The variable in the [[output.netcdf_scalar.variable]] section with name = '$(dict["name"])'" *
                    " is missing either a 'location' or a 'map' field.",
            ),
        )
    end
    # Invoke default method
    return init_config_section_default(NetCDFScalarVariable, dict)
end

"""
    Config(path::AbstractString
    Config(dict::AbstractDict; path::AbstractString)

Struct that contains the parsed TOML configurations, as well as a reference to the TOML
path. The object behaves largely like an mutable nested struct. Fields whose name start with
an underscore should not be specified in the TOML.
"""
function Config(path::AbstractString)
    dict = TOML.parsefile(path)
    config = Config(dict; path)
    check_model_section!(config.model)
    return config
end

function Config(dict::AbstractDict; path::AbstractString)
    # Add path to config
    dict["path"] = path
    config = init_config_section(Config, dict)
    return config
end

## Convert Config back to dict
function to_dict(
        config_section::T;
        dict = Dict{String, Any}(),
    ) where {T <: AbstractConfigSection}
    for field_name in fieldnames(T)
        value = getfield(config_section, field_name)
        # Skip internals and unspecified fields
        if startswith(string(field_name), "_") || isnothing(value)
            continue
        end
        # Skip subsections that were not specified in the original TOML
        if value isa AbstractConfigSection &&
                hasproperty(value, :_was_specified) &&
                !getfield(value, :_was_specified)
            continue
        end
        if value isa VersionNumber
            value = string(value)
        end
        dict[String(field_name)] = to_dict(value)
    end
    return dict
end

to_dict(input::InputSection) = invoke(
    to_dict,
    Tuple{AbstractConfigSection},
    input;
    dict = deepcopy(input._location_maps),
)
to_dict(input_entries::InputEntries) =
    Dict{String, Any}(name => to_dict(entry) for (name, entry) in input_entries.dict)

function to_dict(input_entry::InputEntry)
    (; external_name) = input_entry
    dict = invoke(to_dict, Tuple{AbstractConfigSection}, input_entry)
    if !isnothing(external_name)
        return external_name
    end
    return dict
end

function to_dict(index::IndexSection)
    # Return compact integer form when only `i` is set
    if !isnothing(index.i) && isnothing(index.x) && isnothing(index.y)
        return index.i
    end
    return invoke(to_dict, Tuple{AbstractConfigSection}, index)
end

to_dict(data::Vector) = to_dict.(data)

to_dict(x::Any) = x
to_dict(x::EnumX.Enum) = remove_leading_underscore(String(Symbol(x)))
to_dict(x::LogLevel) = lowercase(string(x))

Base.setproperty!(
    config_section::T,
    field::Symbol,
    value,
) where {T <: AbstractConfigSection} =
    setfield!(config_section, field, convert_value(fieldtype(T, field), value))
