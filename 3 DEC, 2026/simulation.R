# Runs the 15% contamination simulation.
# The status is kept in options(), because each driver starts with rm(list=ls()).
options(sim.failed = FALSE)


tryCatch(
  source("do.simulation.5.R"),
  error = function(e) {
    message("ERROR in do.simulation.5.R: ", conditionMessage(e))
    options(sim.failed = TRUE)
  },
  finally = {
    if (exists("cl")) try(parallel::stopCluster(cl), silent = TRUE)
  }
)

tryCatch(
  source("do.simulation.10.R"),
  error = function(e) {
    message("ERROR in do.simulation.10.R: ", conditionMessage(e))
    options(sim.failed = TRUE)
  },
  finally = {
    if (exists("cl")) try(parallel::stopCluster(cl), silent = TRUE)
  }
)
tryCatch(
  source("do.simulation.15.R"),
  error = function(e) {
    message("ERROR in do.simulation.15.R: ", conditionMessage(e))
    options(sim.failed = TRUE)
  },
  finally = {
    if (exists("cl")) try(parallel::stopCluster(cl), silent = TRUE)
  }
)

quit(save = "no", status = if (isTRUE(getOption("sim.failed"))) 1 else 0)
