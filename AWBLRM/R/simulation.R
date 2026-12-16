##################################################################################################
# Parallel computing for 1 trial of one model

#' Simulated Dose-finding Trial
#'
#' This function simulates a user defined number of dose-finding trials with the pre-specified design in parallel.
#'
#' @param true Matrix; Pre-defined true dose-toxicity relationship. The input should be a 2-by-p matrix, with the 1st row being the
#' p dose levels and the 2nd row being the corresponding probability of DLT.
#' @param n Integer; Number of trials to be simulated. Minimum of 1.
#' @param cores Integer; Number of cores to utilize for parallel computing. Defaults to 1.
#' @param K Integer; Number of treatment cycles considered.
#' @param size Integer; Number of patients to enrolled in each cohort.
#' @param cycle_prob K-simplex; A vector that contains the true probability of DLT happening in each of the cycles. Sums up to one.
#' @param cycle_time Integer; Duration of a single treatment cycle (NOT entire treatment window!). Units are arbitrary.
#' @param target The defined target probability of toxicity. For point-estimate-based decision rules, please input a single numeric value.
#' For interval-estimate-based decision rules, please input a vector indicating the target toxicity range, e.g. c(0.2, 0.33).
#' @param samples Integer; The maximum number of patients to be enrolled into the trial. Also serves as the default stopping rule.
#' @param assessment Integer; The cycle in which the model is assessed to determine the dose level of the next cohort (1 means the model is assessed
#' after the completion of the 1st cycle of each cohort, 2 means 2nd cycle...).
#' @param fixed Boolean; TRUE if patients in the same cohort are enrolled at the same time. FALSE if the enrollment time of patients in the same
#' cohort follows a Uniform (0, cycle_time).
#' @param mode Integer; Determine which decision rule to implement to perform dose escalation / de-escalation. 1 = Original CRM, 2 = Inverse Point-Estimate,
#' 3 = BLRM, 4 = Ratio. Defaults to 1. For details on the decision rule please refer to the report.
#' @param stopping Integer; Defined the stopping criteria. 1 = stop the trial when maximum enrollment is achieved, 2 = stop the trial if at least 12
#' patients are enrolled and 9 patients have already been treated at the next recommended dose. Defaults to 1.
#' @param least Integer; Least amount of patients to enrolled if using the second stopping rule. Defaults to 12, directly impacts "stopping".
#' @param dropout Boolean; TRUE if patient dropout time is assumed to follow an exponential distribution with a cumulative probability of 15% at the end
#' of the treatment window.
#' @param od_control Double (0 - 1); Escalation with overdose control. Escalate to the next dose if the probability of overdosing does not exceed the
#' input probability. No overdose control if od_control is set to 1.
#' @param mcmc_chains Integer; Number of chains to consider during MCMC sampling. Defaults to 3.
#' @param mcmc_samples Integer; Numbers of samples from the posterior distribution of the betas. Default to 3000 with a burn-in period of 500
#' samples.
#' @param min_n_mtd Minimum number of patients treated at a dose for it to be declared the MTD (default 6).
#' @param seed Optional random seed. With a seed, the whole run (including Stan) is reproducible, whatever the number of cores.
#' @return Returns a list with two sublist.
#'
#' ###########################################################################
#'
#' The first sublist contains the two information tables of the simulated trials.
#'
#' The first table provides the allocation of patients and number of DLTs averaged over all simulations.
#' The second table gives the summary information of the simulations. Below are the meaning of the summary information.
#'
#' # The first four probabilities sums up to 1.
#'
#' P(Choose True MTD): Probability of choosing the true MTD as the final recommended dose.
#'
#' P(Choose Over MTD): Probability of choosing a dose level above the true MTD as the final recommended dose.
#'
#' P(Choose Under MTD): Probability of choosing a dose level below the true MTD as the final recommended dose.
#'
#' P(No Selection): Probability of terminating the trial due to all dose levels deemed toxic.
#'
#' Mean Final Dose: Numeric average of the final recommended dose.
#'
#' Allo Under / True / Over MTD: Average allocation of patients under / at / over the true MTD during trials.
#'
#' Total / Prop DLT: Average total number and proportion of patients who had DLT.
#'
#' Patients Enrolled / Trial Duration: Average number of patients enrolled before meeting stopping criteria
#' and duration of the trials.
#'
#' Computation Time: Average computation time of a trial.
#'
#' ###########################################################################
#'
#' The second sublist gives the detail generated information table of each trial. The last element within the sublist
#' gives the total computation time of simulated trials.
#'
#'
#' @examples
#' ################################# Example 1 ################################
#' # Simple uniform 2-cycle treatment design simulation with 4 trials and 4 cores. #
#'
#' set.seed(123)
#' dose1 = rbind(1:5, c(0.05, 0.1, 0.25, 0.4, 0.6))
#' n1 = 4
#' cores1 = 4
#' K1 = 2
#' size1 = 3
#' cycle_prob1 = c(0.5, 0.5)
#' cycle_time1 = 30
#' samples1 = 36
#' assessment1 = 1
#' fixed1 = TRUE
#' mode1 = 1
#' stopping1 = 1
#' least1 = 12
#' dropout1 = FALSE
#' od_control1 = 0.8
#' target1 = 0.25
#' mcmc_chains = 4
#' mcmc_samples = 1000
#'
#' # Simulate 4 trials in parallel with 4 cores according to the defined parameters. #
#' test = parallel.trial(dose1, n1, cores1, K1, size1, cycle_prob1, cycle_time1, target1, samples1, assessment1,
#' fixed1, mode1, stopping1, least1, dropout1, od_control1, mcmc_chains, mcmc_samples)
#'
#' ################################# Example 2 ################################
#' # 3-cycle treatment design simulation with 4 trials and 4 cores. #
#' # BLRM Decision Rule
#' # Early Dropout
#'
#' set.seed(123)
#' dose2 = rbind(1:5, c(0.05, 0.1, 0.25, 0.4, 0.6))
#' n2 = 4
#' cores2 = 4
#' K2 = 3
#' size2 = 3
#' cycle_prob2 = c(0.25, 0.25, 0.5)
#' cycle_time2 = 30
#' samples2 = 36
#' assessment2 = 2
#' fixed2 = TRUE
#' mode2 = 3
#' stopping2 = 2
#' least2 = 12
#' dropout2 = TRUE
#' od_control2 = 0.75
#' target2 = c(0.2, 0.33)
#' mcmc_chains = 3
#' mcmc_samples = 2000
#'
#' # Simulate 4 trials in parallel with 4 cores according to the defined parameters. #
#' test = parallel.trial(dose2, n2, cores2, K2, size2, cycle_prob2, cycle_time2, target2, samples2, assessment2,
#' fixed2, mode2, stopping2, least2, dropout2, od_control2, mcmc_chains, mcmc_samples)
#'
#' @export

parallel.trial = function(true, n, cores = 1, K, size, cycle_prob, cycle_time, target, samples, assessment, fixed, mode,
                          stopping, least, dropout, od_control, mcmc_chains = 4, mcmc_samples = 3000,
                          min_n_mtd = 6, seed = NULL) {

  if (cores > detectCores()) {
    cores = detectCores()
    warning("Input number of clusters is greater than the number of clusters on the current machine.")
  } else if (cores < 1) {
    cores = 1
    warning("Input number of clusters is less than 1. Uses 1 core instead.")
  }

  cl = makeCluster(cores)
  registerDoParallel(cl)
  on.exit(stopCluster(cl))                  # close the workers even if something fails

  # One seed -> an independent, reproducible random-number stream per trial (doRNG)
  if (!is.null(seed)) set.seed(seed)

  ptm = proc.time()
  run = foreach(i = 1:n, .packages = "AWBLRM", .errorhandling = "pass") %dorng% {
    trial(true, K, size, cycle_prob, cycle_time, target, samples, assessment, fixed, mode,
          stopping, least, dropout, od_control, mcmc_chains, mcmc_samples, min_n_mtd)
  }
  time = proc.time() - ptm

  # Report failed trials and warn user
  failed = vapply(run, inherits, logical(1), what = "error")
  failures = data.frame(trial = which(failed),
                        message = vapply(run[failed], conditionMessage, character(1)))
  if (all(failed)) {
    stop("All ", n, " simulated trials failed. First error: ", failures$message[1])
  }
  if (any(failed)) {
    warning(sum(failed), " of ", n, " simulated trials failed; operating characteristics use the other ",
            n - sum(failed), ". See $failures.")
  }

  result = mean_res(c(run[!failed], list(time[3])), true, target)

  # result: formatted for reading; result_raw: unrounded numbers; failures: what went wrong, if anything
  return(list(result = format_oc(result), result_raw = result, failures = failures, all_trials = run))
}

##################################################################################################

#' Simulated Dose-finding Trial
#'
#' This function simulates one dose-finding trial with the pre-specified design.
#' @param true Matrix; Pre-defined true dose-toxicity relationship. The input should be a 2-by-p matrix, with the 1st row being the
#' p dose levels and the 2nd row being the corresponding probability of DLT.
#' @param K Integer; Number of treatment cycles considered.
#' @param size Integer; Number of patients to enrolled in each cohort.
#' @param cycle_prob K-simplex; A vector that contains the true probability of DLT happening in each of the cycles. Sums up to one.
#' @param cycle_time Integer; Duration of a single treatment cycle (NOT entire treatment window!). Units are arbitrary.
#' @param target The defined target probability of toxicity. For point-estimate-based decision rules, please input a single numeric value.
#' For interval-estimate-based decision rules, please input a vector indicating the target toxicity range, e.g. c(0.2, 0.33).
#' @param samples Integer; The maximum number of patients to be enrolled into the trial. Also serves as the default stopping rule.
#' @param assessment Integer; The cycle in which the model is assessed to determine the dose level of the next cohort (1 means the model is assessed
#' after the completion of the 1st cycle of each cohort, 2 means 2nd cycle...).
#' @param fixed Boolean; TRUE if patients in the same cohort are enrolled at the same time. FALSE if the enrollment time of patients in the same
#' cohort follows a Uniform (0, cycle_time).
#' @param mode Integer; Determine which decision rule to implement to perform dose escalation / de-escalation. 1 = Original CRM, 2 = Inverse Point-Estimate,
#' 3 = BLRM, 4 = Ratio. Defaults to 1. For details on the decision rule please refer to the report.
#' @param stopping Integer; Defined the stopping criteria. 1 = stop the trial when maximum enrollment is achieved, 2 = stop the trial if at least 12
#' patients are enrolled and 9 patients have already been treated at the next recommended dose. Defaults to 1.
#' @param least Integer; Least amount of patients to enrolled if using the second stopping rule. Defaults to 12, directly impacts "stopping".
#' @param dropout Boolean; TRUE if patient dropout time is assumened to follow an exponential distribution with a cumulative probability of 15% at the end
#' of the treatment window.
#' @param od_control Numeric (0 - 1); Escalation with overdose control. Escalate to the next dose if the probability of overdosing does not exceed the
#' input probability. No overdose control if od_control is set to 1.
#' @param mcmc_chains Integer; Number of chains to consider during MCMC sampling. Defaults to 3.
#' @param mcmc_samples Integer; Numbers of samples from the posterior distribution of the betas. Default to 3000 with a burn-in period of 500
#' samples.
#' @param min_n_mtd Minimum number of patients treated at a dose for it to be declared the MTD (default 6).
#' @return Returns a list with three information tables.
#'
#' The first table gives the dose allocation of the patients during the trial(number of patients treated at each dose), including the corresponding
#' rate of DLT at each dose level.
#'
#' The second table provides a summary table of the results after the trial is finished. This table includes the
#' number of patients treated, the duration of the trial, the number / proportion of DLTs, the proportion of patients allocated in dose levels
#' that are under / on / over the true MTD, and the final recommended dose.
#'
#' The third table entails a full detailed information matrix of the trial.
#'
#'
#' @examples
#' # Set up the parameters for a simple simulation #
#' dose1 = rbind(1:5, c(0.05, 0.1, 0.25, 0.4, 0.6))
#' K1 = 2
#' size1 = 3
#' cycle_prob1 = c(0.5, 0.5)
#' cycle_time1 = 30
#' samples1 = 36
#' assessment1 = 1
#' fixed1 = TRUE
#' mode1 = 1
#' stopping1 = 1
#' least1 = 12
#' dropout1 = FALSE
#' od_control1 = 0.8
#' target1 = 0.25
#'
#' # Simulate one trial according to the defined parameters. #
#' trial(dose1, K1, size1, cycle_prob1, cycle_time1, target1, samples1, assessment1,
#' fixed1, mode1, stopping1, least1, dropout1, od_control1)
#' @export

trial = function(true, K, size, cycle_prob, cycle_time, target, samples,
                 assessment, fixed = TRUE, mode = 1, stopping = 1, least = 12, dropout, od_control,
                 mcmc_chains = 4, mcmc_samples = 3000, min_n_mtd = 6) {

  # Basic initialization of parameters
  cohort = 1; index = 1 # dose index
  dose = true[1,]; true_prob = true[2,]

  stopped_early = FALSE
  mcmc_diag = NULL

  # Administer the drug to the first cohort
  new_cohort = generate(cohort, size, dose[index], true_prob[index], K, cycle_prob, cycle_time,
                        assessment, fixed = fixed,cumu_days = 0, dropout = dropout)
  full_tab = new_cohort$info; cumulate = new_cohort$cumu_days;

  # Deterministic dose-escalation until first DLT is witnessed.
  while (sum(full_tab$obs_y) < 1 & nrow(full_tab) < samples) {

    # Special case to stop
    if (stopping == 2 & length(which(full_tab$dose == max(dose))) > 6) {
      break
    }

    # New cohort of patients comes into the study
    cohort = cohort + 1; index = ifelse(index == max(dose), max(dose), index + 1)
    new_cohort = generate(cohort, size, dose[index], true_prob[index], K, cycle_prob, cycle_time,
                          assessment, fixed = fixed, cumu_days = cumulate, dropout = dropout)
    full_tab = rbind(full_tab, new_cohort$info)
    cumulate = new_cohort$cumu_days

    # Continously update previous cohorts' information as new patients are enrolled
    if (nrow(full_tab) > size) {
      full_tab = update(full_tab, cumulate, K, cycle_time, final = FALSE)
    }
  }

  # Enter modeling loop when first DLT is observed
  if (sum(full_tab$obs_y) > 0) {
    # Primary loop depending on the total sample size. Stop generating new patient info after sample size has been reached.
    while(nrow(full_tab) < samples) {

      # Run MCMC to obtain posterior samples of slope and intercept of dose toxicity curve
      fit = run_stan(full_tab, 500, mcmc_samples, mcmc_chains, 1, 0.975)
      mcmc_diag = rbind(mcmc_diag, attr(fit, "diagnostics"))

      # Implement dose decision rule to find the next recommended dose
      curr_dose = full_tab[nrow(full_tab),]$dose;
      recommend = decision_rule(dose, full_tab$dose, curr_dose, target, fit[,1], fit[,2], mode, od_control)
      new_dose = as.numeric(recommend$next_dose); dose = recommend$dose_tab

      # Stop current trial if starting dose level is too toxic.
      if (new_dose == -1) {
        stopped_early = TRUE
        break
      }

      # Additional stopping rule.
      # Default: stopping = 1, the if statements below will not be visited. Stopping rule purely based on exhausting the sample size.
      # stopping = 2: Stop the trial if "max" patients are at the current dose and the next recommended dose is the same as current dose.
      if (stopping == 2 & nrow(full_tab) >= least & sum(full_tab$dose == new_dose) >= 9) {
        break
      }

      # Administer recommended dose to next cohort
      cohort = cohort + 1
      new_cohort = generate(cohort, size, new_dose, true_prob[new_dose], K, cycle_prob, cycle_time,
                            assessment, fixed = fixed, cumu_days = cumulate, dropout = dropout)
      full_tab = rbind(full_tab, new_cohort$info)
      cumulate = new_cohort$cumu_days
      full_tab = update(full_tab, cumulate, K, cycle_time, final = FALSE)

    }
  }

  # Update final cohort if assessment is not at the end of cycle
  if (K != assessment) {
    full_tab = update(full_tab, cumulate, K, cycle_time, final = TRUE)
  }

  # Final MTD on complete data: the highest dose that has not been eliminated, passes EWOC
  # (Pr(DLT rate > 0.33) <= od_control) and has at least min_n_mtd patients treated.
  # If no dose qualifies, no MTD is declared (-1).
  final_eval = NULL
  if (stopped_early) {
    final_MTD = -1
  } else {
    fit = run_stan(full_tab, 500, mcmc_samples, mcmc_chains, 1, 0.975)
    mcmc_diag = rbind(mcmc_diag, attr(fit, "diagnostics"))
    od_prob = sapply(dose, function(d) mean(plogis(fit[, 1] + fit[, 2] * d) > 0.33))
    n_treated = sapply(dose, function(d) sum(full_tab$dose == d))
    final_eval = data.frame(dose = dose, n_treated = n_treated, od_prob = od_prob,
                            ewoc_ok = od_prob <= od_control, enough_n = n_treated >= min_n_mtd)
    eligible = dose[final_eval$ewoc_ok & final_eval$enough_n]
    final_MTD = if (length(eligible) > 0) max(eligible) else -1
  }

  res = results(full_tab, true, final_MTD, target)
  res$data = full_tab
  res$final_eval = final_eval     # per-dose evidence behind the final MTD, for QC
  res$mcmc = mcmc_diag
  return(res)
}

##########################################################################
### Report the results of the simulation
# Target toxicity interval used to score operating characteristics:
# the target interval for interval-based rules (modes 3, 4), otherwise [0.16, 0.33)
mtd_interval = function(target) {
  if (length(target) == 2) sort(target) else c(0.16, 0.33)
}

results = function(tab, true, final_MTD, target) {

  doses = true[1,]; p_true = true[2,]
  band = mtd_interval(target)

  # Each dose's category by its TRUE DLT rate: under [0, lower), target [lower, upper), over [upper, 1]
  category = ifelse(p_true < band[1], "under", ifelse(p_true < band[2], "target", "over"))

  # Patients and observed DLTs per dose (after complete follow-up)
  num_dose = sapply(doses, function(d) sum(tab$dose == d))
  num_dlt_dose = sapply(doses, function(d) sum(tab$obs_y[tab$dose == d]))
  prop_dose = num_dose / sum(num_dose)
  prop_dlt_dose = ifelse(num_dose > 0, num_dlt_dose / num_dose, 0)
  dose_tab = rbind(num_dose, prop_dose, num_dlt_dose, prop_dlt_dose)
  colnames(dose_tab) = doses

  num_patients = nrow(tab)
  total_dlt = sum(tab$obs_y)
  prop_dlt = total_dlt / num_patients
  duration = max(tab$cumu_arrival + tab$obs_time)   # when the last patient's follow-up ends

  # Share of patients treated at under / target / over doses
  prop_low = sum(prop_dose[category == "under"])
  prop_MTD = sum(prop_dose[category == "target"])
  prop_high = sum(prop_dose[category == "over"])

  # Selection outcome, judged by the TRUE DLT rate of the selected dose
  selection = if (final_MTD == -1) "none" else category[doses == final_MTD]

  info = data.frame(num_patients, total_dlt, prop_dlt, duration, prop_low, prop_MTD, prop_high,
                    final_MTD, selection)
  return(list(table = dose_tab, info = info))
}

###############################################################################################
### Generate cohort information for simulation
# Parameters for the function
# cohort: Current cohort number
# size: Size of cohort at a dose level
# x: dose level
# prob: true dose skeleton
# K: number of considered cycles
# cycle_prob: true probability of DLT happening in any of the cycles
# cycle_time: time of observation for a full cycle
# assessment: assessment period by clinicians, set as the first cycle after DLT is observed, then similarly for future cycles
# fixed: control the time of arrival between patients. If fixed is true then the time between arrival is set as constant
# for all patients. If fixed=FALSE then time between arrival is randomly generated.

generate = function(cohort, size, x, prob, K, cycle_prob, cycle_time, assessment, fixed = TRUE, cumu_days, dropout) {

  # Generate True Info #
  # 1. If patient has DLT.
  # 2. For patients that have DLTs, when did the DLT happen.
  # 3. Given patient's cycle information of DLT, the time to toxicity within the cycle
  # 4. Time to dropout using an exponential hazard function
  # 5. Time between arrival of patients

  cohort = rep(cohort, size)
  y = rbinom(size, 1, prob) # True y, DLT or no DLT after administering dose
  cycle = ifelse(y == 1, sample(1:K, size, replace = TRUE, prob = cycle_prob), -1) # one draw per patient, kept only for DLTs
  ttt = ifelse(y == 1, sample(1:cycle_time, size, replace = TRUE), -1) # True time-to-toxicity
  dose = rep(x, size) # Dose level for current cohort
  total = cycle_time * K
  rate = 0.15

  # Time of dropout of patients using a hazard function
  # Adds a corresponding dropout indicator if the dropout time is less than the total time (dropout is true)
  if (dropout) {
    lambda = log(1 - rate) / -total
    drop_time = round(rexp(size, lambda), 3)
    drop_time = ifelse(drop_time > total, total, drop_time)
  } else {
    drop_time = total
  }
  drop = ifelse(drop_time == total, 0, 1)


  # Time between arrivals of patients
  if (fixed) {
    tba = rep(0, size)
  } else {
    tba = c(0, sample((cycle_time/2):cycle_time, size-1, replace = TRUE))
  }

  # Time of patient entering study (tba[1] = 0, so the first patient arrives at day 0)
  time_arrival = cumsum(tba)

  # Calculate observed time during clinical assessment
  time_as = time_arrival[size] + assessment * cycle_time
  obs_time = time_as - time_arrival
  obs_time[which(obs_time > total)] = total

  # Set observed time as dropout out time
  obs_time = ifelse(drop_time < obs_time, drop_time, obs_time)

  # Calculate time of toxicity
  toxic_time = ifelse(y == 1, time_arrival + (cycle - 1) * cycle_time + ttt, -1)

  # cumu Days of arrival
  if (cumu_days == 0) {
    cumu_arrival = time_arrival
  } else {
    cumu_arrival = time_arrival + cumu_days
  }

  # Cumulative counter to keep track of total days
  cumu_days = cumu_days + time_arrival[size] + cycle_time * assessment

  # Indicator if DLT has been observed at time of assessment
  obs_DLT = (y == 1) & ((toxic_time - time_arrival) <= obs_time)

  # Cycle of patient at assessment time
  cyc_assess = pmax(1, ceiling(obs_time / cycle_time))

  # Calculate weight using the weight function
  weight_info = find_weight(obs_DLT = obs_DLT, obs_time = obs_time, cycle_time = cycle_time, K = K, cycle = cycle)

  obs_y = as.numeric(obs_DLT)

  # Complete information matrix
  mat = data.frame(cbind(cohort, y, dose, cycle, time_arrival, cumu_arrival, ttt, toxic_time,
                         obs_time, cyc_assess, weight_info, drop_time, drop, obs_y))

  # Output: A listed format of the data to be pass into Stan for MCMC computation.
  return(list(info = mat, cumu_days = cumu_days))
}

###########################

# Function to update observed time and weight after inclusion of new cohorts

update = function(mat, cumulate, K, cycle_time, final) {

  window = K * cycle_time

  # Follow-up at this point in calendar time
  if (final) {
    # Final analysis: everyone is followed to the end of the DLT window, or to dropout
    # (drop_time equals the window length for patients who never drop out)
    mat$obs_time = mat$drop_time
  } else {
    # Interim: time since arrival, capped at the window and at dropout, but only once dropout has happened
    mat$obs_time = pmin(cumulate - mat$cumu_arrival, mat$drop_time, window)
  }
  mat$cyc_assess = pmax(1, ceiling(mat$obs_time / cycle_time))

  # DLTs observed by now. Update these before the weights so the Dirichlet uses them.
  mat$obs_y = as.numeric(mat$y == 1 & (mat$toxic_time - mat$time_arrival) <= mat$obs_time)

  weight_info = find_weight(obs_DLT = mat$obs_y == 1, obs_time = mat$obs_time,
                            cycle_time = cycle_time, K = K, cycle = mat$cycle)
  mat[, c("Gt", "weight")] = weight_info

  return(mat)
}

###############################################################################################
### Part 2: Run MCMC via rStan
### model.stan saved in a seperate file

#' Bayesian Logistic Regression with Stan
#'
#' @export
#' @param mat Current information matrix.
#' @param warmup Number of warmup (burn-in) iterations per chain.
#' @param iter Total iterations per chain, including warmup.
#' @param chains Number of chains to run.
#' @param samp_cores Number of cores to perform sampling. Recommend to 1 if iter < 10000.
#' @param cont Target acceptance rate for NUTS (adapt_delta). Higher values give smaller steps and fewer divergences, but slower sampling.
#' @param ref_level Reference dose level d* (default 3, the middle of 5 levels).
#' @param dose_ratio Ratio between consecutive dose levels (default 2, doubling doses).
#' @param prior Named vector for the bivariate normal prior on (log alpha, log beta):
#'   mu_log_alpha, sd_log_alpha, mu_log_beta, sd_log_beta, corr. Default: prior median DLT
#'   rate 0.25 at the reference dose, the standard weakly informative BLRM prior, with corr = 0.
#' @return Posterior draws of alpha and beta, with an attribute "diagnostics": divergent transitions,
#'   transitions at maximum tree depth, worst R-hat, smallest bulk and tail ESS.
#'

run_stan = function(mat, warmup, iter, chains, samp_cores = 1, cont,
                    ref_level = 3, dose_ratio = 2,
                    prior = c(mu_log_alpha = stats::qlogis(0.25), sd_log_alpha = 2,
                              mu_log_beta = 0, sd_log_beta = 1, corr = 0)) {

  # Model: logit p = log_alpha + exp(log_beta) * log(d / d*),
  # with doses multiplying by dose_ratio per level and d* = ref_level
  stan_dat = list(N = nrow(mat), y = mat$obs_y, W = mat$weight,
                  x = (mat$dose - ref_level) * log(dose_ratio),
                  prior_mean = c(prior[["mu_log_alpha"]], prior[["mu_log_beta"]]),
                  prior_sd   = c(prior[["sd_log_alpha"]], prior[["sd_log_beta"]]),
                  prior_corr = prior[["corr"]])

  # Silence sampler output; the diagnostics are recorded below instead
  fit = suppressWarnings(
    rstan::sampling(stanmodels$model, data = stan_dat, warmup = warmup, iter = iter, chains = chains,
                    cores = samp_cores, refresh = 0, show_messages = FALSE,
                    control = list(adapt_delta = cont))
  )

  # Convert to intercept and slope per dose level, the form the decision rules use:
  # log_alpha + exp(log_beta) * (level - ref) * log(ratio)  =  alpha + beta * level  (exact)
  draws = rstan::extract(fit)
  beta  = exp(draws$log_beta) * log(dose_ratio)
  alpha = draws$log_alpha - beta * ref_level
  out = cbind(alpha = alpha, beta = beta)

  # Convergence diagnostics on the sampled parameters (theta = log_alpha, log_beta)
  arr = as.array(fit, pars = "theta")                     # iterations x chains x parameters
  attr(out, "diagnostics") = c(
    divergent = rstan::get_num_divergent(fit),            # divergent transitions after warmup
    treedepth = rstan::get_num_max_treedepth(fit),        # transitions that hit the maximum tree depth
    rhat      = max(apply(arr, 3, rstan::Rhat)),          # worst R-hat across parameters
    ess_bulk  = min(apply(arr, 3, rstan::ess_bulk)),      # smallest bulk ESS
    ess_tail  = min(apply(arr, 3, rstan::ess_tail))       # smallest tail ESS
  )
  return(out)
}

###############################################################################
# Function to calculate the results of the simulated trials.

mean_res = function(list, true, target_prob) {

  time = list[[length(list)]]               # parallel.trial() appends the total run time last
  trials = list[-length(list)]
  n = length(trials)

  info = do.call(rbind, lapply(trials, function(x) x$info))

  # Per-dose operating characteristics, averaged over ALL trials
  allo = Reduce(`+`, lapply(trials, function(x) x$table)) / n
  allo["prop_dlt_dose", ] = ifelse(allo["num_dose", ] > 0, allo["num_dlt_dose", ] / allo["num_dose", ], 0)  # pooled DLT rate
  allo = rbind(true[2, ],
               sapply(true[1, ], function(d) mean(info$final_MTD == d)),
               allo)
  rownames(allo) = c("True DLT rate", "Prop Selected as MTD", "Num Patients Treated",
                     "Prop Patients Treated", "Number of DLTs", "Prop of DLTs")

  # Every trial counts in every denominator; the four selection outcomes sum to 1
  p_sel = as.numeric(table(factor(info$selection, levels = c("target", "over", "under", "none")))) / n

  summary = c(p_sel,
              mean(info$prop_low), mean(info$prop_MTD), mean(info$prop_high),
              mean(info$num_patients), mean(info$total_dlt), mean(info$prop_dlt), mean(info$duration),
              n, time / n)
  names(summary) = c("P(Select target)", "P(Select over)", "P(Select under)", "P(No selection)",
                     "Allo under", "Allo target", "Allo over",
                     "Patients enrolled", "Total DLTs", "Prop DLT", "Trial duration",
                     "Trials", "Computation time per trial")

  # MCMC diagnostics across every Stan fit in every trial
  diag = do.call(rbind, lapply(trials, function(x) x$mcmc))
  mcmc = if (is.null(diag)) NULL else c(
    "Stan fits"                  = nrow(diag),
    "Fits with divergences"      = mean(diag[, "divergent"] > 0),
    "Fits hitting max treedepth" = mean(diag[, "treedepth"] > 0),
    "Fits with R-hat > 1.01"     = mean(diag[, "rhat"] > 1.01),
    "Fits with ESS < 400"        = mean(pmin(diag[, "ess_bulk"], diag[, "ess_tail"]) < 400),
    "Worst R-hat"                = max(diag[, "rhat"]),
    "Smallest ESS"               = min(diag[, c("ess_bulk", "ess_tail")])
  )

  return(list(allocation = allo, summary = summary, mcmc = mcmc))
}

# Display version of the operating characteristics: proportions as percentages,
# everything else to 1 decimals. Returns text for reading; keep the numeric version for calculations.
format_oc = function(oc) {

  pct = function(x) sprintf("%.1f%%", 100 * x)
  dec = function(x) sprintf("%.1f", x)

  # Per-dose table
  allo = oc$allocation
  pct_rows = c("True DLT rate", "Prop Selected as MTD", "Prop Patients Treated", "Prop of DLTs")
  allo_fmt = matrix(dec(allo), nrow = nrow(allo), dimnames = dimnames(allo))
  allo_fmt[pct_rows, ] = pct(allo[pct_rows, ])

  # Summary
  s = oc$summary
  pct_items = c("P(Select target)", "P(Select over)", "P(Select under)", "P(No selection)",
                "Allo under", "Allo target", "Allo over", "Prop DLT")
  s_fmt = ifelse(names(s) %in% pct_items, pct(s), dec(s))
  s_fmt[names(s) == "Trials"] = format(s["Trials"])
  s_fmt = matrix(s_fmt, ncol = 1, dimnames = list(names(s), "Value"))

  # MCMC diagnostics
  m = oc$mcmc
  m_fmt = NULL
  if (!is.null(m)) {
    m_fmt = c(format(m["Stan fits"]), pct(m[2:5]), sprintf("%.3f", m["Worst R-hat"]), sprintf("%.0f", m["Smallest ESS"]))
    m_fmt = noquote(matrix(m_fmt, ncol = 1, dimnames = list(names(m), "Value")))
  }

  return(list(allocation = noquote(allo_fmt), summary = noquote(s_fmt), mcmc = m_fmt))
}
