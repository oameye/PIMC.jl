# The package source as the static gates of test/quality see it.
const SRC = normpath(joinpath(@__DIR__, "..", "..", "src"))

"""Every Julia file under src/, subdirectories included, relative to src/."""
source_files() = sort!([relpath(joinpath(dir, f), SRC) for (dir, _, fs) in walkdir(SRC) for f in fs if endswith(f, ".jl")])

"""The files src/PIMC.jl includes, in include order."""
includes() = [m.captures[1] for m in eachmatch(r"^include\(\"(.+)\"\)"m, read(joinpath(SRC, "PIMC.jl"), String))]

"""Syntax tree of a file given relative to src/."""
parse_source(file) = Meta.parseall(read(joinpath(SRC, file), String); filename = file)
