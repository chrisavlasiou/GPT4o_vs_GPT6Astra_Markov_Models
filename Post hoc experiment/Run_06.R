# Store model inputs without printing.
inputs <- list(
  transitions = list(
    standard_tmz = c(
      stable_to_progressive = 0.0956,
      stable_to_death = 0.0464,
      progressive_to_death = 0.0861
    ),
    long_term_tmz = c(
      stable_to_progressive = 0.0894,
      stable_to_death = 0.0397,
      progressive_to_death = 0.0689
    )
  ),
  
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  
  costs = list(
    standard_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 350,
      progressive = 2720,
      death = 0
    ),
    long_term_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 2453,
      progressive = 2720,
      death = 0
    )
  ),
  
  design = list(
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Three-state monthly Markov traces for Standard and Long-term TMZ.
# Exactly 60 rows: cycle 1 is baseline; cycles 2:60 apply 59 transitions.
# Assumptions: all patients initially stable; no recovery from progression;
# death is absorbing; supplied transition probabilities are monthly.
# Assignment statements store inputs/results without printing.

transition_inputs <- list(
  standard_tmz = c(stable_to_progressive = 0.0956,
                   stable_to_death = 0.0464,
                   progressive_to_death = 0.0861),
  long_term_tmz = c(stable_to_progressive = 0.0894,
                    stable_to_death = 0.0397,
                    progressive_to_death = 0.0689)
)

n_cycles <- 60L
cycle_length_months <- 1
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

make_transition_matrix <- function(p) {
  sp <- unname(p["stable_to_progressive"])
  sd <- unname(p["stable_to_death"])
  pd <- unname(p["progressive_to_death"])
  
  # Rows are origin states; columns are destination states.
  P <- matrix(c(1 - sp - sd, sp, sd,
                0, 1 - pd, pd,
                0, 0, 1),
              nrow = 3, byrow = TRUE,
              dimnames = list(from = states, to = states))
  stopifnot(all(is.finite(P)), all(P >= 0), all(P <= 1),
            all(abs(rowSums(P) - 1) < 1e-12))
  P
}

calculate_trace <- function(P) {
  stopifnot(all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  trace <- matrix(0, nrow = n_cycles, ncol = length(states),
                  dimnames = list(NULL, states))
  trace[1L, ] <- initial_distribution
  for (cycle in seq.int(2L, n_cycles)) {
    trace[cycle, ] <- trace[cycle - 1L, ] %*% P
  }
  result <- data.frame(cycle = seq_len(n_cycles), trace,
                       row.names = NULL)
  
  # Verify the requested indexing and conservation of the cohort.
  stopifnot(nrow(result) == 60L,
            identical(result$cycle, 1:60),
            all(trace[1L, ] == initial_distribution),
            all(abs(rowSums(trace) - 1) < 1e-12),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12),
            all(diff(trace[, "death"]) >= -1e-12))
  result
}

transition_matrices <- lapply(transition_inputs, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Optional inspection (uncomment to print):
# print(trace_standard_tmz, row.names = FALSE)
# print(trace_long_term_tmz, row.names = FALSE)

# Run after the existing input and Markov trace scripts.
# Required objects: inputs, trace_standard_tmz, trace_long_term_tmz.
# No input data are redefined here.
# Implements the specified MODEL-CYCLE schedule, not patient-specific
# time since progression: 23 decrements across cycles 3:25, then fixed.
# The supplied 0.02 is treated as a decrement in the utility weight.
# Monthly utility-weighted occupancy yields QALMs; QALYs = QALMs / 12.
# All 60 rows, including the initial distribution, contribute as requested.

calculate_qalms <- function(trace, utilities, cycle_length_months) {
  stopifnot(nrow(trace) == 60L,
            all(trace$cycle == seq_len(60L)),
            cycle_length_months == 1,
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-10))
  
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- utilities$progressive -
    decrement_count * utilities$decrement_per_consecutive_month_of_progression
  
  result <- trace
  result$progressive_decrement_count <- decrement_count
  result$stable_utility <- utilities$stable
  result$progressive_utility <- progressive_utility
  result$death_utility <- 0  # Death contributes no quality-adjusted survival.
  result$stable_qalms <- result$stable * result$stable_utility * cycle_length_months
  result$progressive_qalms <- result$progressive * result$progressive_utility * cycle_length_months
  result$death_qalms <- result$death * result$death_utility * cycle_length_months
  result$cycle_qalms <- result$stable_qalms + result$progressive_qalms + result$death_qalms
  result$cumulative_qalms <- cumsum(result$cycle_qalms)
  
  stopifnot(all(decrement_count[1:2] == 0L),
            all(decrement_count[3:25] == 1:23),
            all(decrement_count[25:60] == 23L),
            all(progressive_utility[25:60] == progressive_utility[25]))
  result
}

qalms_standard_tmz <- calculate_qalms(
  trace_standard_tmz, inputs$utilities, inputs$design$cycle_length_months
)
qalms_long_term_tmz <- calculate_qalms(
  trace_long_term_tmz, inputs$utilities, inputs$design$cycle_length_months
)

total_qalms <- data.frame(
  treatment = c("Standard TMZ", "Long-term TMZ"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display all 60 cycles for both treatments and their totals.
print(qalms_standard_tmz, row.names = FALSE)
print(qalms_long_term_tmz, row.names = FALSE)
print(total_qalms, row.names = FALSE)

total_qalms$total_qalys <- total_qalms$total_qalms / 12
print(total_qalms, row.names = FALSE)

# Run after the existing input and Markov trace scripts.
# Reuses inputs$costs, trace_standard_tmz and trace_long_term_tmz.
# Cycle 1 is baseline but incurs costs as explicitly requested.
# No discounting or half-cycle correction is applied.

calculate_costs <- function(trace, costs) {
  stopifnot(nrow(trace) == 60L,
            all(trace$cycle == seq_len(60L)),
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-10))
  
  result <- trace
  result$month <- result$cycle - 1L
  result$stable_unit_cost <- ifelse(
    result$cycle <= 4L, costs[["stable_months_1_to_3"]],
    ifelse(result$cycle <= 7L, costs[["stable_months_4_to_6"]],
           costs[["stable_subsequent_months"]])
  )
  result$progressive_unit_cost <- costs[["progressive"]]
  result$death_unit_cost <- costs[["death"]]
  
  result$stable_cost <- result$stable * result$stable_unit_cost
  result$progressive_cost <- result$progressive * result$progressive_unit_cost
  result$death_cost <- result$death * result$death_unit_cost
  result$cycle_cost <- result$stable_cost + result$progressive_cost + result$death_cost
  result$cumulative_cost <- cumsum(result$cycle_cost)
  
  stopifnot(sum(result$cycle <= 4L) == 4L,
            sum(result$cycle >= 5L & result$cycle <= 7L) == 3L,
            sum(result$cycle >= 8L) == 53L)
  result
}

costs_standard_tmz <- calculate_costs(
  trace_standard_tmz, inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_costs(
  trace_long_term_tmz, inputs$costs$long_term_tmz
)

total_costs <- data.frame(
  treatment = c("Standard TMZ", "Long-term TMZ"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Keep full precision in stored results; display all cycles and totals.
print(costs_standard_tmz, row.names = FALSE, digits = 10)
print(costs_long_term_tmz, row.names = FALSE, digits = 10)
print(total_costs, row.names = FALSE, digits = 10)

# Run after the QALM and cost scripts. Reuses their unrounded totals.
# Comparison: Long-term TMZ minus Standard TMZ.
standard_cost_row <- match("Standard TMZ", total_costs$treatment)
long_term_cost_row <- match("Long-term TMZ", total_costs$treatment)
standard_qalm_row <- match("Standard TMZ", total_qalms$treatment)
long_term_qalm_row <- match("Long-term TMZ", total_qalms$treatment)
stopifnot(!anyNA(c(standard_cost_row, long_term_cost_row,
                   standard_qalm_row, long_term_qalm_row)))

incremental_cost <- total_costs$total_cost[long_term_cost_row] -
  total_costs$total_cost[standard_cost_row]
incremental_qalms <- total_qalms$total_qalms[long_term_qalm_row] -
  total_qalms$total_qalms[standard_qalm_row]
incremental_qalys <- incremental_qalms / 12
stopifnot(is.finite(incremental_cost), is.finite(incremental_qalms),
          incremental_qalms != 0)

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Preserve full precision in the numeric objects; format only for display.
icer_results <- data.frame(
  outcome = c("Cost per additional QALM", "Cost per additional QALY"),
  ICER = formatC(c(icer_per_qalm, icer_per_qaly),
                 format = "f", digits = 0, big.mark = ",")
)
print(icer_results, row.names = FALSE, right = FALSE)
