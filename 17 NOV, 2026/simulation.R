options(sim.failed = FALSE)

tryCatch(
  source("do.simulation.R"),
  error = function(e) {
    message("ERROR: ", conditionMessage(e))
    options(sim.failed = TRUE)
  },
  finally = {
    if (exists("cl")) try(parallel::stopCluster(cl), silent = TRUE)
  }
)

quit(save = "no", status = if (isTRUE(getOption("sim.failed"))) 1 else 0)