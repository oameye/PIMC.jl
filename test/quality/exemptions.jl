# Call sites where JET may report runtime dispatch, each with its reason. An entry is a
# (file basename, function name, reason) triple matched against the innermost frame of a
# report. An entry that no longer matches any report fails test/quality/inference.jl, so
# remove entries as their causes are fixed. Fix a new dispatch rather than adding an entry.
const EXEMPTIONS = NTuple{3, String}[]
