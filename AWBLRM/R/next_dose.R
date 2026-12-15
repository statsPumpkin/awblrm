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
  weight = find_weight2(length(cohort), dlt, obs_time, cycle_time, max_cycle, dlt_cycle)

  # Combine information into a matrix
  mat = data.frame(cbind(cohort, dlt, dose, dlt_cycle, obs_time, weight))

  # Run stan to find the betas
  fit = run_stan2(mat, 500, mcmc_samples, mcmc_chains, 1, 0.95)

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

############################################################################
# Weight function

find_weight2 = function(size, obs_DLT, obs_time, cycle_time, K, cycle) {

  # Linear Weight (1 if DLT==1 OR actual observation time reaches the full assessment time)
  Gt = numeric(size)
  for (i in 1:size) {
    if (obs_DLT[i] || (obs_time[i] %% cycle_time == 0)) {
      Gt[i] = 1
    } else {
      Gt[i] = (obs_time[i] %% cycle_time) / cycle_time
    }
  }

  # Update cycle information
  alpha = rep(1, K) # Prior for dirichlet distribution (assume all a's are 1)

  # Update posterior distribution of P given observed cycle information
  for (i in 1:size) {
    if (obs_DLT[i] & cycle[i] >= 1) {
      alpha[cycle[i]] = alpha[cycle[i]] + 1
    }
  }
  p_hat = alpha / (sum(alpha))  # Posterior mean of P|Z (Updated probaility of cycle information)

  cyc_assess = ceiling(obs_time / cycle_time)
  # Combine P_hat and G(t) to calculate the final adaptive cycle weight of the observed data
  weight = numeric(size)
  for (i in 1:size) {

    # Weight is equal to 1 if DLT is observed during assessment window, else the weight is calculated linearly
    if (obs_DLT[i] == 1) {
      weight[i] = 1
      next
    }
    if (cyc_assess[i] > 1) {
      for (j in 1:(cyc_assess[i]-1)) {
        weight[i] = weight[i] + p_hat[j]
      }
    }
    weight[i] = weight[i] + p_hat[cyc_assess[i]] * Gt[i]
  }
  info = cbind(Gt, weight)

  return(info)
}

###############################################################################################
### Part 2: Run MCMC via rStan
### model.stan saved in a seperate file

#' Bayesian Logistic Regression with Stan
#'
#' @export
#' @param mat Current information matrix.
#' @param warmup Number of burn-in samples.
#' @param iter Number of posterior samples to obtain.
#' @param chains Number of chains to run.
#' @param samp_cores Number of cores to perform sampling. Recommend to 1 if iter < 10000.
#' @param cont Step size of the path search algorithm.
#' @return The posterior samples of the slope and intercept.

run_stan2 = function(mat, warmup, iter, chains, cores, cont) {

  # Save into rstan required format
  stan_dat = list(N = length(mat$dlt), y = mat$dlt, dose = mat$dose, W = mat$weight)

  sink(tempfile())
  # Run the MCMC
  fit = rstan::sampling(stanmodels$model, data = stan_dat, warmup = warmup, iter = iter, chains = chains,
                 cores = cores, verbose = FALSE, refresh = -1, control = list(adapt_delta = cont))
  sink(NULL)

  # Extract posterior samples
  extract_fit = rstan::extract(fit)
  alpha = extract_fit$alpha; beta = extract_fit$beta

  return(data.matrix(cbind(alpha, beta)))

}



