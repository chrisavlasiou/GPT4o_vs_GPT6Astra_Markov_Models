# Step 1: Store supplied inputs silently; no model calculations yet.
tmz_inputs <- list(
  transition_probabilities = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 1: Store supplied inputs silently; no model calculations yet.
tmz_inputs <- list(
  transition_probabilities = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 2: Markov traces (base R; no additional packages required).
# Assumptions: all patients initially stable; no return from progression
# to stable; death is absorbing. Probabilities apply per monthly cycle.
# Exactly 60 rows: cycle 1 is baseline, followed by 59 transitions.
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(probabilities) {
  p_sp <- unname(probabilities["stable_to_progressive"])
  p_sd <- unname(probabilities["stable_to_death"])
  p_pd <- unname(probabilities["progressive_to_death"])
  # Rows = origin state; columns = destination state.
  transition_matrix <- matrix(
    c(1 - p_sp - p_sd, p_sp, p_sd,
      0, 1 - p_pd, p_pd,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix, initial_distribution, n_cycles) {
  stopifnot(length(n_cycles) == 1L, is.finite(n_cycles),
            n_cycles >= 1L, n_cycles == as.integer(n_cycles),
            identical(names(initial_distribution), colnames(transition_matrix)),
            all(is.finite(initial_distribution)),
            all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  trace <- matrix(0, nrow = n_cycles, ncol = length(initial_distribution),
                  dimnames = list(NULL, names(initial_distribution)))
  trace[1L, ] <- initial_distribution
  if (n_cycles > 1L) {
    for (cycle in seq.int(2L, n_cycles)) {
      trace[cycle, ] <- trace[cycle - 1L, ] %*% transition_matrix
    }
  }
  stopifnot(all(abs(rowSums(trace) - 1) < 1e-10),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12),
            all(diff(trace[, "death"]) >= -1e-12))
  data.frame(cycle = seq_len(n_cycles), trace, row.names = NULL)
}

transition_matrices <- lapply(tmz_inputs$transition_probabilities,
                              make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial_distribution = initial_distribution,
                        n_cycles = n_cycles)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Check the requested cycle convention and the final distribution against
# an independent closed-form solution for this irreversible 3-state model.
for (treatment in names(markov_traces)) {
  trace <- markov_traces[[treatment]]
  transition_matrix <- transition_matrices[[treatment]]
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            isTRUE(all.equal(as.numeric(trace[1L, states]),
                             unname(initial_distribution))))
  k <- n_cycles - 1L
  a <- transition_matrix["stable", "stable"]
  b <- transition_matrix["progressive", "progressive"]
  s0 <- initial_distribution["stable"]
  p0 <- initial_distribution["progressive"]
  expected_stable <- s0 * a^k
  progression_sum <- if (abs(a - b) < 1e-12) k * a^(k - 1L) else
    (b^k - a^k) / (b - a)
  expected_progressive <- p0 * b^k + s0 *
    transition_matrix["stable", "progressive"] * progression_sum
  expected_final <- c(expected_stable, expected_progressive,
                      1 - expected_stable - expected_progressive)
  stopifnot(max(abs(as.numeric(trace[n_cycles, states]) -
                      expected_final)) < 1e-10)
}
# Results remain stored silently in trace_standard_tmz and trace_long_term_tmz.

# Step 3: Calculate QALMs using existing inputs and 60-cycle Markov traces.
# Run tmz_markov_trace.R first in the same R session. Data are not redefined.
# The requested decrement is applied to utility in steps of 0.02, by model
# cycle (not separately by each patient's time since entering progression).
# Death has utility zero. No discounting or half-cycle correction is applied.

if (!exists("tmz_inputs") || !exists("trace_standard_tmz") ||
    !exists("trace_long_term_tmz")) {
  stop("Run tmz_markov_trace.R first in the same R session.")
}

calculate_cycle_qalms <- function(trace, inputs) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            inputs$design$cycle_length_months == 1,
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-10))
  
  # Cycles 1-2: no decrement. Cycles 3-25: 1 through 23 decrements.
  # Cycles 26-60: retain all 23 decrements, without further decreases.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    inputs$utilities$decrement_per_consecutive_month_of_progression *
    decrement_count
  
  # Proportion x utility x months per cycle gives QALMs, not QALYs.
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- trace$death * 0
  
  result <- data.frame(
    cycle = trace$cycle,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    decrement_count = decrement_count,
    stable_utility = inputs$utilities$stable,
    progressive_utility = progressive_utility,
    death_utility = 0,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = stable_qalms + progressive_qalms + death_qalms
  )
  result$cumulative_qalms <- cumsum(result$cycle_qalms)
  
  # Check the decrement start, its 23 applications, and the final plateau.
  stopifnot(identical(which(diff(decrement_count) > 0) + 1L, 3:25),
            all(decrement_count[1:2] == 0),
            all(decrement_count[25:60] == 23),
            all(progressive_utility[25:60] == progressive_utility[25]))
  result
}

qalms_standard_tmz <- calculate_cycle_qalms(trace_standard_tmz, tmz_inputs)
qalms_long_term_tmz <- calculate_cycle_qalms(trace_long_term_tmz, tmz_inputs)

qalms_by_cycle <- rbind(
  data.frame(treatment = "Standard TMZ therapy", qalms_standard_tmz),
  data.frame(treatment = "Long-term TMZ therapy", qalms_long_term_tmz)
)
rownames(qalms_by_cycle) <- NULL

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Print every cycle for both treatments, followed by treatment totals.
print(qalms_by_cycle, row.names = FALSE, digits = 8,
      max = nrow(qalms_by_cycle) * ncol(qalms_by_cycle))
print(total_qalms, row.names = FALSE, digits = 10)

total_qalms$total_qalys <- total_qalms$total_qalms / 12
print(total_qalms[c("treatment", "total_qalys")], row.names = FALSE)

# Step 4: Cycle costs and total costs using existing inputs and traces.
# Run tmz_markov_trace.R first in the same R session; no data are redefined.
# Cycle 1 is baseline but is charged using the months 1-3 cost unit.
# Cycle 2 = month 1, ..., cycle 60 = month 59.
# Costs are per initial patient, with no discounting or half-cycle correction.

if (!exists("tmz_inputs") || !exists("trace_standard_tmz") ||
    !exists("trace_long_term_tmz")) {
  stop("Run tmz_markov_trace.R first in the same R session.")
}

calculate_cycle_costs <- function(trace, cost_inputs) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            all(is.finite(as.matrix(trace[c("stable", "progressive", "death")]))),
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-10))
  
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, cost_inputs[["stable_months_1_to_3"]],
    ifelse(trace$cycle <= 7L, cost_inputs[["stable_months_4_to_6"]],
           cost_inputs[["stable_subsequent_months"]])
  )
  progressive_unit_cost <- cost_inputs[["progressive"]]
  death_unit_cost <- cost_inputs[["death"]]
  
  # State occupancy x corresponding monthly cost unit.
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * progressive_unit_cost
  death_cost <- trace$death * death_unit_cost
  
  result <- data.frame(
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = progressive_unit_cost,
    death_unit_cost = death_unit_cost,
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = stable_cost + progressive_cost + death_cost
  )
  result$cumulative_cost <- cumsum(result$cycle_cost)
  
  # Verify all 60 cycles are assigned to the requested cost bands.
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L,
            all(stable_unit_cost[1:4] == cost_inputs[["stable_months_1_to_3"]]),
            all(stable_unit_cost[5:7] == cost_inputs[["stable_months_4_to_6"]]),
            all(stable_unit_cost[8:60] == cost_inputs[["stable_subsequent_months"]]))
  result
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, tmz_inputs$costs$standard_tmz)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, tmz_inputs$costs$long_term_tmz)

costs_by_cycle <- rbind(
  data.frame(treatment = "Standard TMZ therapy", costs_standard_tmz),
  data.frame(treatment = "Long-term TMZ therapy", costs_long_term_tmz)
)
rownames(costs_by_cycle) <- NULL

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Keep full precision in stored results; display every cycle and both totals.
print(costs_by_cycle, row.names = FALSE, digits = 10,
      max = nrow(costs_by_cycle) * ncol(costs_by_cycle))
print(total_costs, row.names = FALSE, digits = 10)

# Step 5: ICERs for long-term TMZ versus standard TMZ.
# Run tmz_markov_trace.R, tmz_qalms.R and tmz_costs.R first in the
# same R session. Reuse full-precision totals; do not redefine input data.

if (!exists("total_costs") || !exists("total_qalms")) {
  stop("Run the trace, QALM and cost scripts first in the same R session.")
}

get_treatment_total <- function(results, treatment_name, value_column) {
  value <- results[results$treatment == treatment_name, value_column]
  stopifnot(length(value) == 1L, is.finite(value))
  value
}

incremental_cost <-
  get_treatment_total(total_costs, "Long-term TMZ therapy", "total_cost") -
  get_treatment_total(total_costs, "Standard TMZ therapy", "total_cost")
incremental_qalms <-
  get_treatment_total(total_qalms, "Long-term TMZ therapy", "total_qalms") -
  get_treatment_total(total_qalms, "Standard TMZ therapy", "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICERs are undefined because incremental health benefit is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Retain full precision for calculations; round only the displayed ICERs.
icer_results <- data.frame(
  comparison = "Long-term TMZ versus Standard TMZ",
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_benefit = c(incremental_qalms, incremental_qalys),
  icer = c(icer_per_qalm, icer_per_qaly)
)
icer_display <- data.frame(
  comparison = icer_results$comparison,
  units = c("Currency units per QALM gained", "Currency units per QALY gained"),
  ICER = formatC(icer_results$icer, format = "f", digits = 0, big.mark = ",")
)
print(icer_display, row.names = FALSE)