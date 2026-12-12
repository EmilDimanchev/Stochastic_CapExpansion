#=========================

Compares two golden runs (experiments/checks/golden_run.jl).

Usage, from the repo root:
  julia --project=. experiments/checks/golden_compare.jl <baseline_dir> <new_dir> [ignore_regex]

ignore_regex (optional) drops matching lines from both sides of every text file and the log, for a
change that is meant to remove or rename an output (e.g. "Contract (price|volume)").

Each <dir> has a sibling <dir>.log (the run's stderr). Prints every difference and exits with
status 1 if anything that should be deterministic changed. Two runs of identical code differ only
in the things left out here (checked by running the golden case twice on unchanged code):
  - raw .h5 files (compared through their text dumps in h5/) and the .jls raw cut copy
  - CSV columns whose name matches TIMING_COLUMN (solve times in Convergence.csv)
  - in the HDF5 dumps, run_id, the output folder's path and durations ("9.0 s") inside text
  - in the log, everything but the ITER| and SOLVE| lines, and the times on those lines
The log check also holds the solve order: the ITER|/SOLVE| sequences must match line for line.

=========================#

using CSV, DataFrames

const TIMING_COLUMN = r"Time|time|seconds"
const SKIPPED_FILE = r"\.(h5|jls)$"

# ITER|/SOLVE| lines with their timings replaced by "_"
function solve_sequence(log_path)
    lines = String[]
    for line in eachline(log_path)
        m = match(r"(ITER|SOLVE)\| .*", line)
        m === nothing && continue
        s = replace(m.match, r"\b(MP|SP|reg|final) [\d.]+( s)?" => s"\1 _")
        push!(lines, replace(s, r"wall [\d.]+ s" => "wall _"))
    end
    return lines
end

# An HDF5 dump line with its run-specific parts blanked: run_id lines dropped, the run's own
# folder (`root`) and durations in text replaced
h5_line(l, root) = occursin(r"/run_id ::", l) ? nothing : replace(l, root => "<OUT>", r"[\d.]+ s\b" => "_ s")

# Every differing line of two line lists (by position), at most `max_shown`
function line_diffs(la, lb; max_shown = 10)
    issues = String[]
    length(la) == length(lb) || push!(issues, "$(length(la)) vs $(length(lb)) lines")
    for i in 1:max(length(la), length(lb))
        a, b = get(la, i, "<end>"), get(lb, i, "<end>")
        a == b && continue
        length(issues) >= max_shown && (push!(issues, "..."); break)
        push!(issues, "line $i:\n      - $a\n      + $b")
    end
    return issues
end

function compare_csv(a, b)
    da = CSV.read(a, DataFrame; types = String, silencewarnings = true)
    db = CSV.read(b, DataFrame; types = String, silencewarnings = true)
    names(da) == names(db) || return ["columns differ: $(symdiff(names(da), names(db)))"]
    nrow(da) == nrow(db) || return ["rows: $(nrow(da)) vs $(nrow(db))"]
    issues = String[]
    for col in names(da)
        occursin(TIMING_COLUMN, col) && continue
        bad = findall(i -> !isequal(da[i, col], db[i, col]), 1:nrow(da))
        isempty(bad) || push!(issues, "column $col differs in $(length(bad)) rows, first row $(bad[1]): $(da[bad[1], col]) vs $(db[bad[1], col])")
    end
    return issues
end

function files_under(dir)
    out = String[]
    for (root, _, files) in walkdir(dir), f in files
        push!(out, relpath(joinpath(root, f), dir))
    end
    return sort!(out)
end

# (problems, files compared, ITER|/SOLVE| lines); problems is a list of where => issues
function compare_runs(base, new; ignore = nothing)
    problems = Pair{String,Vector{String}}[]
    keep(lines) = ignore === nothing ? lines : filter(l -> !occursin(ignore, l), lines)
    seq_a, seq_b = keep(solve_sequence(base * ".log")), keep(solve_sequence(new * ".log"))
    isempty(seq_a) && push!(problems, "log" => ["no ITER|/SOLVE| lines in $(base).log"])
    seq_a == seq_b || push!(problems, "log ITER|/SOLVE| sequence" => line_diffs(seq_a, seq_b))

    fa, fb = files_under(base), files_under(new)
    isempty(setdiff(fa, fb)) || push!(problems, "files only in baseline" => setdiff(fa, fb))
    isempty(setdiff(fb, fa)) || push!(problems, "files only in new run" => setdiff(fb, fa))
    n = 0
    for f in intersect(fa, fb)
        occursin(SKIPPED_FILE, f) && continue
        a, b = joinpath(base, f), joinpath(new, f)
        issues = if endswith(f, ".csv")
            compare_csv(a, b)
        elseif basename(dirname(f)) == "h5"
            line_diffs(keep(filter(!isnothing, h5_line.(readlines(a), base))), keep(filter(!isnothing, h5_line.(readlines(b), new))))
        else
            read(a) == read(b) ? String[] : line_diffs(keep(readlines(a)), keep(readlines(b)))
        end
        n += 1
        isempty(issues) || push!(problems, f => issues)
    end
    return problems, n, length(seq_a)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (2, 3) || error("usage: golden_compare.jl <baseline_dir> <new_dir> [ignore_regex]")
    base, new = rstrip.(abspath.(ARGS[1:2]), '/')
    problems, n_files, n_lines = compare_runs(base, new; ignore = length(ARGS) == 3 ? Regex(ARGS[3]) : nothing)
    if isempty(problems)
        println("GOLDEN MATCH: $n_files files and $n_lines ITER|/SOLVE| lines identical")
    else
        println("GOLDEN MISMATCH in $(length(problems)) place(s):")
        for (what, issues) in problems
            println("  ", what)
            foreach(i -> println("    ", i), issues)
        end
        exit(1)
    end
end
