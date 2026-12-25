#!/usr/bin/env julia

generator = get(ENV, "FITZPATRICK_GENERATOR", "")
isempty(generator) && error("FITZPATRICK_GENERATOR is required")
generator = abspath(generator)
isfile(generator) || error("missing generator: $generator")
include(generator)

shim = strip(get(ENV, "FITZPATRICK_SHIM", ""))
if !isempty(shim)
    shim = abspath(shim)
    isfile(shim) || error("missing FuzzifiED shim: $shim")
    FuzzifiED.Libpath = shim
end

main(ARGS)
