module Julia111WindowsCompilecache

"""Install a narrow Julia 1.11/Windows compile-cache transport workaround.

Julia 1.11's stock `Base.create_expr_cache` streams the precompile program to
a child process through a `PipeEndpoint`.  On this Windows host that pipe is
invalid when Julia itself is launched under captured stdio (`EBADF`).  The
replacement below preserves Julia's cache flags and payload verbatim, but
writes the payload to a temporary `.jl` file and captures the child output in
temporary files.  No CUDA or package behavior is changed.
"""
function install!()
    applicable_host = Sys.iswindows() && v"1.11.0" <= VERSION < v"1.12.0"
    applicable_host || return false

    @eval Base.Filesystem begin
        # Julia 1.11 also attempts a POSIX-style chmod on the temporary cache
        # file.  The managed Windows volume reports EINVAL for that operation.
        # Cache files are newly created and writable already, so bypass only
        # this String-path/cache-directory specialization.  Octal permission
        # literals such as `0o777` are UInt16 on this runtime, so retain the
        # full Integer mode family while narrowing on the path type.
        function chmod(path::String, mode::Integer; recursive::Bool=false)
            cache_root = abspath(joinpath(first(Base.DEPOT_PATH), "compiled"))
            absolute = abspath(path)
            if startswith(lowercase(absolute), lowercase(cache_root))
                return path
            end
            return invoke(chmod, Tuple{AbstractString,Integer}, path, mode;
                recursive=recursive)
        end
    end

    @eval Base begin
        function create_expr_cache(pkg::PkgId, input::String, output::String,
                output_o::Union{Nothing,String},
                concrete_deps::typeof(_concrete_dependencies), flags::Cmd=``,
                cacheflags::CacheFlags=CacheFlags(),
                internal_stderr::IO=stderr, internal_stdout::IO=stdout,
                loadable_exts::Union{Vector{PkgId},Nothing}=nothing)
            @nospecialize internal_stderr internal_stdout
            rm(output; force=true)
            output_o === nothing || rm(output_o; force=true)
            depot_path = map(abspath, DEPOT_PATH)
            dl_load_path = map(abspath, DL_LOAD_PATH)
            load_path = map(abspath, Base.load_path())
            triggers = get(EXT_PRIMED, pkg, nothing)
            if triggers !== nothing
                parentid = triggers[1]
                for env in load_path
                    project_file = env_project_file(env)
                    if project_file === true
                        _, parent_project_file = entry_point_and_project_file(
                            env, parentid.name)
                        if parent_project_file !== nothing
                            parentproj = project_file_name_uuid(
                                parent_project_file, parentid.name)
                            parentproj == parentid &&
                                push!(load_path, parent_project_file)
                        end
                    end
                end
            end
            path_sep = Sys.iswindows() ? ';' : ':'
            any(path -> path_sep in path, load_path) &&
                error("LOAD_PATH entries cannot contain $(repr(path_sep))")

            if output_o === nothing
                cacheflags = CacheFlags(cacheflags, opt_level=0)
            end
            opts = translate_cache_flags(cacheflags, CacheFlags())
            if output_o !== nothing
                cpu_target = get(ENV, "JULIA_CPU_TARGET", nothing)
                push!(opts, "--output-o", output_o)
            else
                cpu_target = nothing
            end
            push!(opts, "--output-ji", output)
            isassigned(PRECOMPILE_TRACE_COMPILE) &&
                push!(opts, "--trace-compile=$(PRECOMPILE_TRACE_COMPILE[])")

            payload = """
                empty!(Base.EXT_DORMITORY)
                Base.track_nested_precomp($(_pkg_str(vcat(Base.precompilation_stack, pkg))))
                Base.loadable_extensions = $(_pkg_str(loadable_exts))
                Base.precompiling_extension = $(loading_extension)
                Base.precompilation_target = $(_pkg_str(pkg))
                Base.include_package_for_output($(_pkg_str(pkg)), $(repr(abspath(input))), $(repr(depot_path)), $(repr(dl_load_path)),
                    $(repr(load_path)), $(_pkg_str(concrete_deps)), $(repr(source_path(nothing))))
                """

            script_path, script_io = mktemp(; cleanup=false)
            stdout_path, stdout_io = mktemp(; cleanup=false)
            stderr_path, stderr_io = mktemp(; cleanup=false)
            close(stdout_io)
            close(stderr_io)
            try
                write(script_io, payload)
                close(script_io)
                command = addenv(`$(julia_cmd(; cpu_target)::Cmd)
                                   $(flags)
                                   $(opts)
                                   --output-incremental=yes
                                   --startup-file=no --history-file=no
                                   --warn-overwrite=yes
                                   $(have_color === nothing ? "--color=auto" : have_color ? "--color=yes" : "--color=no")
                                   $script_path`,
                                 "OPENBLAS_NUM_THREADS" => 1,
                                 "JULIA_NUM_THREADS" => 1)
                process = run(pipeline(ignorestatus(command);
                    stdin=devnull, stdout=stdout_path, stderr=stderr_path);
                    wait=true)
                write(internal_stdout, read(stdout_path))
                write(internal_stderr, read(stderr_path))
                return process
            finally
                isopen(script_io) && close(script_io)
                rm(script_path; force=true)
                rm(stdout_path; force=true)
                rm(stderr_path; force=true)
            end
        end
    end
    return true
end

end
