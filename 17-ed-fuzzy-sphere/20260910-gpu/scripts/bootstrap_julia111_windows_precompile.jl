#!/usr/bin/env julia

include(joinpath(@__DIR__, "Julia111WindowsCompilecache.jl"))
using .Julia111WindowsCompilecache

Julia111WindowsCompilecache.install!() ||
    error("this bootstrap is only for Julia 1.11 on Windows")
ENV["O5_DISABLE_PKG_PRECOMPILE_WORKLOAD"] = "1"
ENV["O5_DISABLE_REPL_PRECOMPILE_WORKLOAD"] = "1"

const ROOT_PACKAGES = isempty(ARGS) ? ["CUDA", "KrylovKit", "FuzzifiED"] : ARGS
const ENVIRONMENT = Base.Precompilation.ExplicitEnv()
const PACKAGE_NAMES = copy(ENVIRONMENT.names)
const VISITED = Set{Base.UUID}()
const ORDER = Base.PkgId[]

function project_dependencies(package::Base.PkgId)
    source = Base.locate_package(package)
    source === nothing && return Base.UUID[]
    project = joinpath(dirname(dirname(source)), "Project.toml")
    isfile(project) || return Base.UUID[]
    metadata = Base.parsed_toml(project)
    dependencies = Base.UUID[]
    for (dependency_name, dependency_uuid) in get(Dict{String,Any}, metadata, "deps")
        parsed_uuid = Base.UUID(dependency_uuid)
        PACKAGE_NAMES[parsed_uuid] = dependency_name
        push!(dependencies, parsed_uuid)
    end
    return dependencies
end

function package_dependencies(uuid::Base.UUID)
    name = get(PACKAGE_NAMES, uuid, nothing)
    name === nothing && return Base.UUID[]
    package = Base.PkgId(uuid, name)
    if Base.is_stdlib(package)
        project = joinpath(Sys.STDLIB, name, "Project.toml")
        if isfile(project)
            metadata = Base.parsed_toml(project)
            dependencies = Base.UUID[]
            for (dependency_name, dependency_uuid) in
                    get(Dict{String,Any}, metadata, "deps")
                parsed_uuid = Base.UUID(dependency_uuid)
                PACKAGE_NAMES[parsed_uuid] = dependency_name
                push!(dependencies, parsed_uuid)
            end
            return dependencies
        end
    end
    haskey(ENVIRONMENT.deps, uuid) && return ENVIRONMENT.deps[uuid]
    return project_dependencies(package)
end

function visit!(uuid::Base.UUID)
    uuid in VISITED && return
    push!(VISITED, uuid)
    for dependency in package_dependencies(uuid)
        visit!(dependency)
    end
    name = get(PACKAGE_NAMES, uuid, nothing)
    name === nothing || push!(ORDER, Base.PkgId(uuid, name))
end

for name in ROOT_PACKAGES
    uuid = get(ENVIRONMENT.project_deps, name, nothing)
    if uuid === nothing
        package = Base.identify_package(name)
        package === nothing && error("package is not loadable from the environment stack: $name")
        uuid = package.uuid
        PACKAGE_NAMES[uuid] = package.name
    end
    visit!(uuid)
end

compiled = String[]
skipped = String[]
for package in ORDER
    if Base.in_sysimage(package) || Base.isprecompiled(package)
        push!(skipped, package.name)
        continue
    end
    source = Base.locate_package(package)
    source === nothing && error("cannot locate $(package.name)")
    println("PRECOMPILE_START=", package.name)
    flush(stdout)
    cachefile = Base.compilecache(package)
    Base.isprecompiled(package) ||
        error("cache verification failed for $(package.name): $cachefile")
    push!(compiled, package.name)
    println("PRECOMPILE_DONE=", package.name)
    flush(stdout)
end

println("PRECOMPILE_SUMMARY compiled=", length(compiled),
    " skipped=", length(skipped), " roots=", join(ROOT_PACKAGES, ','))
