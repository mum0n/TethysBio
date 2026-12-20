"""
Command-Line Interface (CLI) for the Organism Individual-Based Model (IBM).

Usage:
    julia --project=. scripts/organism_ibm.jl --key=value [options]

Parameter names are matched exactly against the fields declared in
`configs/default.toml` and the parameter structs. There are no abbreviations.
Run with `--help` for the full list of flags and common parameters.

Common options:
    --config <Path>     Configuration file (TOML format)
    --n_agents <Int>    Initial individuated population; overrides the sum of the
                        sex-cohort vectors (default: that sum, 0 as shipped)
    --days <Int>        Simulation run duration in days (default: 730)
    --grid <nx,ny>      Grid spatial dimensions (default: 100,100)
    --temp_offset <Float>     Bottom-temperature offset in °C (default: 0.0)
    --temp_multiplier <Float> Seasonal temperature multiplier (default: 1.0)
    --temp_base <Float>       Legacy alias for --temp_offset
    --temp_amplitude <Float>  Legacy alias for --temp_multiplier
    --dt <Float>        Simulation time step in days (default: 1.0)
    --seed <Int>        Random number generator seed (default: 1234)
    --plot <Bool>       Generate and save visualization plots
    --animate <Bool>    Generate and record a spatial animation
    --html <Bool>       Launch the standalone interactive HTML browser dashboard
                        (--gui is a deprecated alias; the desktop GUI was removed)
    --output_dir <Path> Directory to save generated figures (default: outputs)
    --help              Print this help message
"""

using Printf
using Random
using Statistics
using DataFrames
using CairoMakie

# Activate environment and load TethysBio
using TethysBio

"""
    main()

Entry point for the organism IBM CLI simulation execution.
Delegates directly to `TethysBio.run_ibm_cli(ARGS)` to guarantee canonical
argument parsing, parameter discovery, and dashboard dispatch.
"""
function main()
    return TethysBio.run_ibm_cli(ARGS)
end

# If invoked as a standalone script from terminal, execute main()
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
