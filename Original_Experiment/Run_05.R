# Store model inputs without printing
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

# Three-state monthly cohort Markov model for TMZ therapies.
# Assumptions: all patients initially stable; no recovery from progression;
# death is absorbing. Supplied probabilities are monthly probabilities.
# Cycle 1 is the initial distribution. Cycles 2:60 apply 59 transitions.
# No cycle 0 or cycle 61 is included. No packages are required.

states <- c("stable", "progressive", "death")
cycle_length_months <- 1L
n_cycles <- 60L
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

# Store inputs silently.
transition_inputs <- list(
  standard_tmz = c(stable_to_progressive = 0.0956,
                   stable_to_death = 0.0464,
                   progressive_to_death = 0.0861),
  long_term_tmz = c(stable_to_progressive = 0.0894,
                    stable_to_death = 0.0397,
                    progressive_to_death = 0.0689)
)

# Rows are origin states; columns are destination states.
make_transition_matrix <- function(p) {
  sp <- unname(p["stable_to_progressive"])
  sd <- unname(p["stable_to_death"])
  pd <- unname(p["progressive_to_death"])
  transition_matrix <- matrix(
    c(1 - sp - sd, sp, sd,
      0, 1 - pd, pd,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0),
            all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix) {
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(states),
                      dimnames = list(NULL, states))
  occupancy[1L, ] <- initial_distribution[states]
  
  for (cycle in seq.int(2L, n_cycles)) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL)
  
  # Check indexing, initial conditions, probability conservation and bounds.
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, 1:60),
            all(occupancy[1L, ] == initial_distribution[states]),
            all(abs(rowSums(occupancy) - 1) < 1e-10),
            all(occupancy >= -1e-12),
            all(occupancy <= 1 + 1e-12),
            all(diff(occupancy[, "death"]) >= -1e-12))
  trace
}

transition_matrices <- lapply(transition_inputs, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace)

# Each output has exactly 60 rows, with state occupancy expressed as proportions.
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Nothing is printed automatically. To inspect or export, uncomment as needed:
# print(trace_standard_tmz, row.names = FALSE)
# print(trace_long_term_tmz, row.names = FALSE)
# write.csv(trace_standard_tmz, "trace_standard_tmz.csv", row.names = FALSE)
# write.csv(trace_long_term_tmz, "trace_long_term_tmz.csv", row.names = FALSE)

# Run after the original inputs definition and tmz_markov_trace.R.
# Reuses inputs$utilities and both existing 60-cycle traces; no input data
# or transition probabilities are redefined.
#
# Interpretation: the requested 0.02 decrement is a utility decrement.
# This is the explicitly requested calendar-cycle schedule, shared by everyone
# in progression, rather than a patient-specific time-in-progression schedule.
# With one-month cycles, occupancy * utility gives QALMs per initial patient.
# Sum all 60 rows, including the initial distribution, as requested.
# No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"),
          exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_qalms <- function(trace, utilities) {
  required_utilities <- c("stable", "progressive",
                          "decrement_per_consecutive_month_of_progression")
  stopifnot(all(required_utilities %in% names(utilities)),
            all(vapply(utilities[required_utilities], function(x)
              is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))),
            nrow(trace) == 60L,
            identical(as.integer(trace$cycle), 1:60),
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)),
            all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  
  # Zero decrements in cycles 1 and 2; 1 in cycle 3; 23 in cycle 25.
  # The count remains 23 for all subsequent cycles through cycle 60.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- utilities$progressive - decrement_count *
    utilities$decrement_per_consecutive_month_of_progression
  
  results <- trace
  results$progressive_decrement_count <- decrement_count
  results$stable_utility <- utilities$stable
  results$progressive_utility <- progressive_utility
  results$death_utility <- 0 # Death contributes no quality-adjusted survival.
  results$stable_qalms <- results$stable * results$stable_utility
  results$progressive_qalms <- results$progressive * results$progressive_utility
  results$death_qalms <- results$death * results$death_utility
  results$cycle_qalms <- results$stable_qalms + results$progressive_qalms +
    results$death_qalms
  results$cumulative_qalms <- cumsum(results$cycle_qalms)
  
  stopifnot(all(decrement_count[1:2] == 0L),
            all(decrement_count[3:25] == 1:23),
            all(decrement_count[26:60] == 23L),
            all(progressive_utility[26:60] == progressive_utility[25]))
  results
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz, inputs$utilities)
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz, inputs$utilities)

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display all 60 cycles for both treatments and their totals.
print(qalms_standard_tmz, row.names = FALSE)
print(qalms_long_term_tmz, row.names = FALSE)
print(total_qalms, row.names = FALSE)

# Optional exports:
# write.csv(qalms_standard_tmz, "qalms_standard_tmz.csv", row.names = FALSE)
# write.csv(qalms_long_term_tmz, "qalms_long_term_tmz.csv", row.names = FALSE)
# write.csv(total_qalms, "total_qalms.csv", row.names = FALSE)

total_qalms$total_qalys <- total_qalms$total_qalms / 12
print(total_qalms, row.names = FALSE)

# Run after the original inputs definition and tmz_markov_trace.R.
# Reuses existing input costs and 60-row traces without redefining data.
# Costs are per initial patient, undiscounted, with no half-cycle correction.
# Cycle 1 is the initial distribution (month 0) and incurs costs as requested.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_cycle_costs <- function(trace, unit_costs) {
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(all(required_costs %in% names(unit_costs)),
            all(is.finite(unit_costs[required_costs])),
            all(unit_costs[required_costs] >= 0),
            nrow(trace) == 60L,
            identical(as.integer(trace$cycle), 1:60),
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)),
            all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  
  results <- trace
  results$month <- results$cycle - 1L
  results$stable_unit_cost <- ifelse(
    results$cycle <= 4L, unit_costs[["stable_months_1_to_3"]],
    ifelse(results$cycle <= 7L, unit_costs[["stable_months_4_to_6"]],
           unit_costs[["stable_subsequent_months"]])
  )
  results$progressive_unit_cost <- unit_costs[["progressive"]]
  results$death_unit_cost <- unit_costs[["death"]]
  
  results$stable_cost <- results$stable * results$stable_unit_cost
  results$progressive_cost <- results$progressive * results$progressive_unit_cost
  results$death_cost <- results$death * results$death_unit_cost
  results$cycle_cost <- results$stable_cost + results$progressive_cost +
    results$death_cost
  results$cumulative_cost <- cumsum(results$cycle_cost)
  
  # Verify the specified cost boundaries: 4, 3 and 53 cycles.
  stopifnot(
    all(results$stable_unit_cost[1:4] == unit_costs[["stable_months_1_to_3"]]),
    all(results$stable_unit_cost[5:7] == unit_costs[["stable_months_4_to_6"]]),
    all(results$stable_unit_cost[8:60] == unit_costs[["stable_subsequent_months"]])
  )
  results
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, inputs$costs$standard_tmz)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, inputs$costs$long_term_tmz)

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Retain full precision in the objects; round only when presenting results.
print(costs_standard_tmz, row.names = FALSE)
print(costs_long_term_tmz, row.names = FALSE)
print(total_costs, row.names = FALSE)

# Optional exports:
# write.csv(costs_standard_tmz, "costs_standard_tmz.csv", row.names = FALSE)
# write.csv(costs_long_term_tmz, "costs_long_term_tmz.csv", row.names = FALSE)
# write.csv(total_costs, "total_costs.csv", row.names = FALSE)

# Run after tmz_qalms.R and tmz_costs.R.
# Reuses total_qalms and total_costs without redefining model inputs.
# Comparison: Long-term TMZ therapy minus Standard TMZ therapy.

stopifnot(exists("total_qalms"), exists("total_costs"))
treatments <- c("Standard TMZ therapy", "Long-term TMZ therapy")
stopifnot(all(c("treatment", "total_cost") %in% names(total_costs)),
          all(c("treatment", "total_qalms") %in% names(total_qalms)),
          !anyDuplicated(total_costs$treatment),
          !anyDuplicated(total_qalms$treatment),
          all(treatments %in% total_costs$treatment),
          all(treatments %in% total_qalms$treatment))

# Match by treatment name so the result does not depend on row order.
costs <- total_costs$total_cost[match(treatments, total_costs$treatment)]
qalms <- total_qalms$total_qalms[match(treatments, total_qalms$treatment)]
qalys <- qalms / 12
stopifnot(all(is.finite(c(costs, qalms, qalys))))

incremental_cost <- costs[2] - costs[1]
incremental_qalms <- qalms[2] - qalms[1]
incremental_qalys <- qalys[2] - qalys[1]
if (incremental_qalms == 0 || incremental_qalys == 0) {
  stop("ICER is undefined because incremental effectiveness is zero.")
}

# Keep full precision for calculations; format only the displayed ICERs.
icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys
icer_results <- data.frame(
  measure = c("Cost per additional QALM", "Cost per additional QALY"),
  incremental_cost = incremental_cost,
  incremental_effectiveness = c(incremental_qalms, incremental_qalys),
  icer = c(icer_per_qalm, icer_per_qaly)
)

icer_display <- data.frame(
  measure = icer_results$measure,
  ICER = formatC(icer_results$icer, format = "f", digits = 0, big.mark = ",")
)
cat("Long-term TMZ therapy versus Standard TMZ therapy\n")
print(icer_display, row.names = FALSE, right = FALSE)