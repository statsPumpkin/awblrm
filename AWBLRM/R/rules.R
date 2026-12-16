# Decision rules shared by decision.dose() (live tool) and trial() (simulation).
# One copy on purpose: simulate exactly what you'll run.

################################################################################################
### Rule 1: Dose Level that gives the closest probability of toxicity from target toxicity.
#
# all_dose: Predefined doses considered for the experiment.
# dose: Actual dose information of the patients.
# current: Current dose level.
# target: Target MTD probability.
# beta: Posterior mean of the estimated coeffcient of dose-toxicity curve.

rule_1 = function(all_dose, dose, current, target, alpha, beta, od_control, od_prob) {

  # Add levels and indiator function
  levels = 1:length(all_dose)
  tested = ifelse(all_dose %in% dose, 1, 0)

  # Posterior mean of P(DLT) at each dose, averaged over draws
  prob_hat = sapply(all_dose, function(d) mean(plogis(alpha + beta * d)))

  # Calculate distance between estimated and targeted probabilty
  dist = abs(prob_hat - rep(target, length(all_dose)))

  # Store info within a matrix
  info = rbind(all_dose, levels, tested, prob_hat, dist, od_prob)
  colnames(info) = info[1,]
  info = info[-1,]

  # Escalation / Expansion / De-escalation (no dose skipping if dose level has not been tested before)
  safe_dose = as.matrix(info[,which(info[5,] <= od_control)]) # Apply overdose control
  if (length(safe_dose) == 0) {
    return(list(info = info, next_dose = -1))
  }

  cand = as.numeric(safe_dose[1, which.min(safe_dose[4,])])
  level_diff = cand - current
  if (level_diff > 1 & info[2, which(colnames(info) == cand)] == 0) {
    cand = as.numeric(colnames(info)[which(colnames(info) == current) + 1])
  }

  return(list(info = info, next_dose = cand))
}

############################################################################
### Rule 2: CRM-based. Dose level computed from target closest to dose level

rule_2 = function(all_dose, dose, current, target, alpha, beta, od_control, od_prob) {

  # Set up info matrix, levels and tested indicator
  levels = 1:length(unique(all_dose))
  tested = ifelse(all_dose %in% dose, 1, 0)

  # Estimate the "target" dose given the target toxicity rate and beta
  target_dose = (log(target / (1 - target)) - alpha) / beta

  # Estimate the maximum "safe" dose before crossing overdose threshold (33%)
  safe_thres = (log(0.33 / (1 - 0.33)) - alpha) / beta

  # Difference between target dose and pre-defined all_dose
  diff = abs(target_dose - all_dose)

  # Bind info together
  info = rbind(all_dose, levels, tested, diff, od_prob)
  colnames(info) = all_dose
  info = info[-1,]

  # Escalation / Expansion / De-escalation (no dose skipping if dose level has not been tested before)
  safe_dose = as.matrix(info[,which(info[4,] <= od_control)]) # Apply overdose control
  if (length(safe_dose) == 0) {
    return(list(info = info, next_dose = -1))
  }

  cand = as.numeric(safe_dose[1, which.min(safe_dose[3,])])
  level_diff = cand - current
  if (level_diff > 1 & info[2, which(colnames(info) == cand)] == 0) {
    cand = as.numeric(colnames(info)[which(colnames(info) == current) + 1])
  }

  return(list(info = info, next_dose = cand, d_hat = target_dose))
}

###########################
### Rule 3: Interval-based

#target = c(0.2, 0.3)

rule_3 = function(all_dose, dose, current, target, alpha, beta, od_control, od_prob) {

  # Stop algorithm and throw error message if target is not a length-2 vector (interval)
  if (length(target) != 2) {
    stop("Target toxicity is not a interval. A 2-tuple with the lower and upper bound of the target interval is required.")
  }

  # Set up info matrix, levels and tested indicator
  levels = 1:length(unique(all_dose))
  tested = ifelse(all_dose %in% dose, 1, 0)
  info = rbind(all_dose, levels, tested)
  colnames(info) = all_dose
  info = info[-1,]

  # Calculate posterior interval
  res = c()
  for (i in 1:length(all_dose)) {
    post_y = exp(beta * all_dose[i] + alpha) / (1 + exp(beta * all_dose[i] + alpha))
    below = mean(post_y < min(target))
    bingo = mean(post_y > min(target) & post_y < max(target))
    above = mean(post_y > 0.33)
    output = c(all_dose[i], below, bingo, above)
    res = rbind(res, output)
  }
  colnames(res) = c("Dose", "Below Target", "On Target", "Above Target")

  info = rbind(info, res[,3], res[,4]);
  rownames(info) = c("levels", "tested", "target", "overdose")

  # Escalation / Expansion / De-escalation (no dose skipping if dose level has not been tested before)
  safe_dose = as.matrix(info[,which(info[4,] <= od_control)]) # Apply overdose control
  if (length(safe_dose) == 0) {
    return(list(info = info, next_dose = -1))
  }
  cand = as.numeric(safe_dose[1, which.max(safe_dose[3,])])
  level_diff = cand - current
  if (level_diff > 1 & info[2, which(colnames(info) == cand)] == 0) {
    cand = as.numeric(colnames(info)[which(colnames(info) == current) + 1])
  }

  return(list(info = info, post_interval = res, next_dose = cand))

}

##########################
### Rule 4: Interval Ratio

# Function to calculate midpoint of two points
midpoint = function(vec) {
  res = c()
  for (i in 1:(length(vec)-1)) {
    mid = (vec[i] + vec[i+1]) / 2
    res = c(res, mid)
  }
  res = c(vec[1], res, vec[length(vec)])
  return(res)
}

# Ratio Calculation
ratio = function(midpoints, target) {
  res = c()
  for (i in 1:(length(midpoints) - 1)) {
    range = Overlap(c(midpoints[i], midpoints[i+1]), target)
    ratio = range / (midpoints[i + 1] - midpoints[i])
    #ratio = range / (max(target) - min(target))
    res = rbind(res, c(range, ratio))
  }
  colnames(res) = c("range", "ratio")
  return (data.frame(res))
}


# The actual rule function
rule_4 = function(all_dose, dose, current, target, alpha, beta, od_control, od_prob) {

  # Stop algorithm and throw error message if target is not a length-2 vector (interval)
  if (length(target) != 2) {
    stop("Target toxicity is not a interval. A 2-tuple with the lower and upper bound of the target interval is required.")
  }

  temp_dose = c(min(all_dose) - 0.5, all_dose, max(all_dose) + 0.5)

  # Set up levels and tested indicator
  levels = 1:length(unique(all_dose))
  tested = ifelse(all_dose %in% dose, 1, 0)

  # Create info matrix
  info = rbind(all_dose, levels, tested)
  colnames(info) = all_dose
  info = info[-1,]

  # Calculate estimated toxicity probability given dose and beta
  prob_hat = exp(beta * temp_dose + alpha) / (1 + exp(beta * temp_dose + alpha))
  temp_prob = prob_hat[-c(1, length(prob_hat))]
  info = rbind(info, temp_prob, od_prob)

  # Calculate midpoint of estimated toxicity probabilities
  intervals = midpoint(temp_prob)
  intervals[c(1,length(intervals))] = prob_hat[c(1, length(prob_hat))]

  # Decision rule for candidate dose
  if (max(target) < min(prob_hat)) {
    ratio_tab  = 0; safe_dose = info
    cand = min(all_dose)
  } else if (min(target) > max(prob_hat)) {
    ratio_tab = 0; safe_dose = info
    cand = max(all_dose)
  } else {
    ratio_tab = ratio(intervals, target)
    index = which.max(ratio_tab$ratio)
    safe_dose = as.matrix(info[,which(info[4,] <= od_control)]) # Apply overdose control
    if (length(safe_dose) == 0) {
      return(list(info = info, next_dose = -1))
    }
    cand = ifelse(index <= ncol(safe_dose), safe_dose[1,index], current)
  }

  level_diff = cand - current
  if (level_diff > 1 & info[2, which(colnames(info) == cand)] == 0) {
    cand = as.numeric(colnames(info)[which(colnames(info) == current) + 1])
  }
  else if (level_diff < 0){
    cand = as.numeric(colnames(info)[which(colnames(info) == current) - 1])
  }

  return(list(info = info, ratio = ratio_tab, next_dose = cand))
}

#############################################################################
# Wrapper function for decision rule

decision_rule = function(all_dose, dose, current, target, alpha, beta, mode, od_control) {

  # If the current dose has already been eliminated (e.g. the trial stopped right after the last
  # cohort's dose was found too toxic), decide from the highest dose still in play
  current = min(current, max(all_dose))

  # od_prob: calculates the posterior probability of the probability of toxicity falling above 33%
  # safety_prob: calculates the posterior probability of the probability of toxicity falling above target MTD
  safety_prob = c(); od_prob = c()
  for (i in 1:length(all_dose)) {
    post_y = exp(beta * all_dose[i] + alpha) / (1 + exp(beta * all_dose[i] + alpha))
    od = mean(post_y > 0.33); od_prob = c(od_prob, od)

    safe = mean(post_y > max(target));
    safety_prob = c(safety_prob, safe)
  }

  # If the current dose is extremely toxic, de-escalate immediately and remove any dose levels equal to or higher.
  # In particular, if the first dose is extremely toxic, then the trial is terminated.

  if (safety_prob[current] > 0.95) {
    if (all_dose[1] == current) {
      decision = list(dose_tab = 0, next_dose = -1)
    } else {
      decision = list(dose_tab = all_dose[-c(current:length(all_dose))], next_dose = current - 1)
    }

    # Special case when the only available dose level is the starting dose. This happens after applying the
    # safety precautions in certain trial scenarios.
  } else if (length(all_dose) == 1){
    decision = list(dose_tab = all_dose[current], next_dose = all_dose[current])
  } else {

    if (mode == 1) {
      # Rule 1 uses all posterior draws
      decision = rule_1(all_dose, dose, current, target, alpha, beta, od_control = od_control, od_prob)
    } else if (mode == 3) {
      # Rule 3 (interval-based BLRM) uses all posterior draws
      decision = rule_3(all_dose, dose, current, target, alpha, beta, od_control = od_control, od_prob)
    } else {
      # Rules 2 and 4 work from a point estimate of the curve
      alpha = mean(alpha); beta = mean(beta)
      if (mode == 2) {
        decision = rule_2(all_dose, dose, current, target, alpha, beta, od_control = od_control, od_prob)
      } else {
        decision = rule_4(all_dose, dose, current, target, alpha, beta, od_control = od_control, od_prob)
      }
    }
    decision$dose_tab = all_dose
  }

  decision$safety = safety_prob
  return(decision)
}
