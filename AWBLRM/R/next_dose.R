#'Next Recommended Dose
#'
#'Function to determine the next recommended dose according to the input data.
#'
#'@export
#'@param dose_levels A vector of length d, where d is the number of dose levels considered.
#'@param max_cycle Integer; Number of total treament cycles.
#'@param cycle_time Double; The length of a single treatment cycle.
#'@param mode Integer; Choose the decision rule to implement.
#'@param target The defined target probability of toxicity. For point-estimate-based decision rules, please input a single numeric value.
#'For interval-estimate-based decision rules, please input a vector indicating the target toxicity range, e.g. c(0.2, 0.33).
#'@param od_control Double(0-1); Escalation with overdose control.
#'@param cohort Vector; The cohort label of all patients currently observed.
#'@param dlt Vector; If toxic response was observed during the patient's evaluation window.
#'@param dose Vector;The dose level administered to the patients.
#'@param dlt_cycle Vector;Cycle in which DLT is observed for each patient. If no DLT please input -1.
#'@param obs_time Vector; How long has each patient been in the trial.
#'@param mcmc_chains Integer; Number of chains to run for MCMC sampling.
#'@param mcmc_samples Integer; Number of posterior samples to obtain
#'
#'@return
#'
#'A list with two elements. The first element is the next recommended dose. The second element is a summary information
#'matrix of the implemented decision rule.
#'
#'@examples
#'#################################################################################
#'# Consider a 3-cycle treatment scenario with observed information of 9 patients #
#'
#'all_doses = c(1, 2, 3, 4, 5)
#'max_cycle = 3
#'cycle_time = 30
#'mode = 1
#'target = 0.25
#'od_control = 1
#'cohort = c(1, 1, 1, 2, 2, 2, 3, 3, 3)
#'dlt = c(0, 0, 0, 1, 0, 0, 1, 0, 1)
#'dose = c(1, 1, 1, 2, 2, 2, 2, 2, 2)
#'dlt_cycle = c(-1, -1, -1, 2, -1, -1, 3, -1, 2)
#'obs_time = c(90, 45, 90, 35, 90, 75, 80, 90, 55)
#'
#'test = decision.dose(all_doses, max_cycle, cycle_time, mode, target, od_control, cohort, dlt,
#'dose, dlt_cycle, obs_time)
#'


decision.dose = function(dose_levels, max_cycle, cycle_time, mode, target, od_control, cohort, dlt, dose, dlt_cycle, obs_time,
                         mcmc_chains = 4, mcmc_samples = 3000) {

  # Calculate weight of each observation according to observed information
  weight = find_weight(obs_DLT = dlt == 1, obs_time = obs_time, cycle_time = cycle_time, K = max_cycle, cycle = dlt_cycle)

  # Combine information into a matrix
  mat = data.frame(cbind(cohort, dlt, dose, dlt_cycle, obs_time, weight))

  # Run stan to find the betas
  fit = run_stan2(mat, 500, mcmc_samples, mcmc_chains, 1, 0.95)

  # Do not trust a dose recommendation from a fit that has not converged
  d = attr(fit, "diagnostics")
  if (d["divergent"] > 0 || d["rhat"] > 1.01 || min(d["ess_bulk"], d["ess_tail"]) < 400) {
    warning("MCMC diagnostics flag a problem; resolve before using this recommendation (",
            paste(names(d), signif(d, 3), sep = " = ", collapse = ", "),
            "). Try more iterations or a higher adapt_delta.")
  }

  # Determine next recommended dose depending on implemented decision rule
  decision = decision_rule(dose_levels, mat$dose, tail(mat$dose, 1), target, fit[,1], fit[,2], mode, od_control)

  if (decision$next_dose == -1) {
    return("All doses are identified to be too toxic. No MTD found.")
  }

  # Final information table to return depending on
  if (mode == 1) {  # mode 1
    vital = rbind(decision$info[c(3,5),], decision$safety)
    rownames(vital) = c("Prob DLT", "Prob Overdose", "Patient Protection")
    return(list(decision = decision$next_dose, information = round(vital, 4)))

  } else if (mode == 2) {  # mode 2
    vital = rbind(decision$info[c(3,4),], decision$safety)
    rownames(vital) = c("Dist to d_hat", "Prob Overdose", "Patient Protection")
    return(list(decision = decision$next_dose, information = round(vital, 4), d_hat = decision$d_hat))

  } else if (mode == 3) {  # mode 3
    vital = rbind(decision$info[c(3,4), ], decision$safety)
    rownames(vital) = c("Target Probability", "Prob Overdose", "Patient Protection")
    return(list(decision = decision$next_dose, information = round(vital, 4)))

  } else {  # mode 4
    vital = rbind(decision$info[3,], decision$ratio[,2], decision$info[4,], decision$safety)
    rownames(vital) = c("Prob DLT", "Proportion of Overlap", "Prob Overdose", "Patient Protection")
    return(list(decision = decision$next_dose, information = round(vital, 4)))
  }
}

###############################################################################################
### Part 2: Run MCMC via rStan
#' Bayesian logistic regression with Stan, for live trial data
#'
#' Wrapper around \code{run_stan} for the live dose-recommendation tool: every reported
#' DLT is treated as observed. Uses the same model, prior and diagnostics as the simulation.
#'
#' @export
#' @param mat Current trial data, with columns \code{dlt}, \code{dose} and \code{weight}.
#' @param warmup Number of warmup (burn-in) iterations per chain.
#' @param iter Total iterations per chain, including warmup.
#' @param chains Number of chains to run.
#' @param cores Number of cores for sampling. Recommend 1 if iter < 10000.
#' @param cont Target acceptance rate for NUTS (adapt_delta). Higher values give smaller steps and fewer divergences, but slower sampling.
#' @return Posterior draws of alpha and beta on the dose-level scale, with an attribute
#'   "diagnostics" (see \code{run_stan}).

run_stan2 = function(mat, warmup, iter, chains, cores, cont) {
  mat$obs_y = mat$dlt            # live data: every reported DLT is observed
  run_stan(mat, warmup, iter, chains, cores, cont)
}


