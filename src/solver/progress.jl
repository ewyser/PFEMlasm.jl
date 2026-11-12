# PFEM: new in PFEMlasm. One progress bar for every solver's loop over load or time steps (ProgressMeter).

export show_progress

"""
    show_progress() -> Bool

Whether the solvers (`load!`, `run!`, `consolidate!`, `heat!`, `darcy!`, `thermo_flow!`) draw a progress bar by default:
yes, unless the environment variable `PFEMLASM_PROGRESS` is `"0"` (the test suite sets it). Each solver's `progress`
keyword overrides it for one call.
"""
function show_progress()
    return get(ENV, "PFEMLASM_PROGRESS", "1") != "0"
end

# a bar for one solver call, in thousandths of its load or time
function progress_bar(name::AbstractString, enabled::Bool)
    return ProgressMeter.Progress(1000; desc=rpad(name, 14), enabled, dt=0.5, barlen=30, showspeed=false)
end

# the bar at a fraction of the load or time, with the step's values (name => value pairs) beneath it
function progress!(bar, fraction::Real, values)
    ProgressMeter.update!(bar, clamp(round(Int, 1000 * fraction), 0, 1000); showvalues=values)
    return bar
end

# the bar closed at the end of the call (its last update may have rounded below 1000)
function progress_done!(bar)
    ProgressMeter.finish!(bar)
    return bar
end
