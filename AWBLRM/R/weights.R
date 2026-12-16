# AWBLRM adaptive cycle weight, shared by decision.dose() (live tool) and the simulation.
#
# obs_DLT:    TRUE if the patient's DLT has been observed
# obs_time:   follow-up so far (days)
# cycle_time: length of one cycle (days)
# K:          number of cycles in the DLT window
# cycle:      cycle in which each observed DLT occurred (ignored for patients without one)
#
# Weight = P(DLT would have shown by now | it will occur within the window):
# completed cycles count in full, the current cycle in proportion to time completed,
# with cycle probabilities from a Dirichlet(1, ..., 1) prior updated by the cycles of observed DLTs.

find_weight = function(obs_DLT, obs_time, cycle_time, K, cycle) {

  obs_DLT = as.logical(obs_DLT)
  obs_time = pmin(obs_time, K * cycle_time)                 # follow-up cannot exceed the window
  cyc_assess = pmax(1, ceiling(obs_time / cycle_time))      # current cycle; zero follow-up = start of cycle 1

  # G(t): fraction of the current cycle completed
  Gt = (obs_time - (cyc_assess - 1) * cycle_time) / cycle_time
  Gt[obs_DLT] = 1

  # Dirichlet posterior mean of the cycle probabilities
  alpha = rep(1, K) + tabulate(cycle[obs_DLT], nbins = K)
  p_hat = alpha / sum(alpha)

  cum_p = c(0, cumsum(p_hat))                               # cum_p[k] = total probability of cycles before cycle k
  weight = cum_p[cyc_assess] + p_hat[cyc_assess] * Gt
  weight[obs_DLT] = 1                                       # an observed DLT counts fully

  return(cbind(Gt, weight))
}
