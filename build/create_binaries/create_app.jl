using JuliaC
using TOML
using Pkg
using LicenseCheck

"""
Give the owner write permission on all read-only files in `bundle_dir`.

Files copied from the Julia depot, like the bundled artifacts and the dependency licenses,
keep the read-only permissions that Pkg sets in the depot. Since Java 25, the TeamCity
agent cannot overwrite read-only files on Windows. The wflow_cli test job needs to do that
when it unpacks the bundle artifact over the bundle that the build job left behind on the
same agent.
"""
function make_read_only_files_writable(bundle_dir::AbstractString)::Nothing
    for (dir_path, _, file_names) in walkdir(bundle_dir)
        for file_name in file_names
            file_path = joinpath(dir_path, file_name)
            islink(file_path) && continue
            file_permissions = filemode(file_path) & 0o777
            owner_can_write = !iszero(file_permissions & 0o200)
            owner_can_write && continue
            # On Windows `filemode` does not report execute permissions, while `chmod`
            # sets them, so add them back to keep executables like DLLs executable.
            if Sys.iswindows() && Sys.isexecutable(file_path)
                file_permissions |= 0o111
            end
            chmod(file_path, file_permissions | 0o200)
        end
    end
    return nothing
end

# change directory to this script's location
cd(@__DIR__)

project_dir = "../wflow_cli"
license_file = "../../LICENSE"
output_dir = "wflow_bundle"
git_repo = "../.."
sbom_file = "../../Wflow.spdx.json"

rm(output_dir; force = true, recursive = true)

ld_flags = String[]
# Workaround for `lib/julia/libgcc.a: error adding symbols: File format not recognized`
# Use Julia's bundled lld, to avoid old host ld not being able to read the compressed file
# See https://github.com/JuliaLang/julia/pull/61652
if Sys.islinux()
    bundled_lld = normpath(Sys.BINDIR, "..", "libexec", "julia", "lld")
    isfile(bundled_lld) || error("Julia's bundled lld linker was not found at $bundled_lld")
    lld_dir = mktempdir()
    symlink(bundled_lld, normpath(lld_dir, "ld"))
    ld_flags = ["-B$lld_dir"]
end

# JuliaC links the executable directly instead of loading a relocatable sysimage.
image_recipe = ImageRecipe(;
    output_type = "--output-exe",
    file = project_dir,
    verbose = true,
)
link_recipe = LinkRecipe(;
    image_recipe,
    outname = joinpath(output_dir, "wflow_cli"),
    rpath = "@bundle",
    ld_flags,
)
bundle_recipe = BundleRecipe(; link_recipe, output_dir)

compile_products(image_recipe)
link_products(link_recipe)
bundle_products(bundle_recipe)

include("add_metadata.jl")
add_metadata(project_dir, license_file, output_dir, git_repo, sbom_file)
make_read_only_files_writable(output_dir)
