# Store model inputs without printing
inputs <- list(
  transition_probabilities = list(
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
    cycle_length_months = 1L,
    time_horizon_months = 60L
  )
)

# Three-state TMZ Markov traces; base R only.
# Assumption: all patients start stable. Death is absorbing, and there
# is no transition from progressive disease back to stable disease.
# Cycle 1 is the initial distribution; cycles 2:60 apply 59 transitions.
# All inputs and results are stored silently.

transition_probabilities <- list(
  standard_tmz = c(stable_to_progressive = 0.0956,
                   stable_to_death = 0.0464,
                   progressive_to_death = 0.0861),
  long_term_tmz = c(stable_to_progressive = 0.0894,
                    stable_to_death = 0.0397,
                    progressive_to_death = 0.0689)
)

cycle_length_months <- 1L
n_cycles <- 60L
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

make_transition_matrix <- function(p) {
  # Rows are origin states; columns are destination states.
  sp <- unname(p["stable_to_progressive"])
  sd <- unname(p["stable_to_death"])
  pd <- unname(p["progressive_to_death"])
  P <- matrix(c(1 - sp - sd, sp, sd,
                0, 1 - pd, pd,
                0, 0, 1),
              nrow = 3L, byrow = TRUE,
              dimnames = list(from = states, to = states))
  stopifnot(all(is.finite(P)), all(P >= 0), all(P <= 1),
            all(abs(rowSums(P) - 1) < 1e-12))
  P
}

calculate_trace <- function(P, initial, n_cycles) {
  stopifnot(n_cycles >= 1L, n_cycles == as.integer(n_cycles),
            identical(names(initial), colnames(P)),
            all(is.finite(initial)), all(initial >= 0),
            abs(sum(initial) - 1) < 1e-12)
  
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(initial),
                      dimnames = list(NULL, names(initial)))
  occupancy[1L, ] <- initial
  if (n_cycles > 1L) {
    for (cycle in seq.int(2L, n_cycles)) {
      occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% P
    }
  }
  
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL)
  stopifnot(nrow(trace) == n_cycles,
            identical(trace$cycle, seq_len(n_cycles)),
            all(abs(rowSums(occupancy) - 1) < 1e-12),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12),
            all(occupancy[1L, ] == initial))
  trace
}

transition_matrices <- lapply(transition_probabilities,
                              make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial = initial_distribution, n_cycles = n_cycles)

trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Check that cycle 2 is exactly one transition from the initial state.
stopifnot(
  isTRUE(all.equal(unname(as.numeric(trace_standard_tmz[2L, states])),
                   c(0.8580, 0.0956, 0.0464))),
  isTRUE(all.equal(unname(as.numeric(trace_long_term_tmz[2L, states])),
                   c(0.8709, 0.0894, 0.0397)))
)

# Results remain available as trace_standard_tmz and trace_long_term_tmz.
# Each has exactly 60 rows and columns: cycle, stable, progressive, death.
# Under this indexing, cycle 60 is 59 months after the initial distribution.

# Run after the original inputs assignment and the Markov trace script.
# Reuses inputs, trace_standard_tmz and trace_long_term_tmz;
# no input data or transition probabilities are redefined here.
# The requested 0.02 decrement is interpreted as a utility decrement.
# This is a model-cycle schedule, not patient-specific time since progression:
# all progressive patients in a given cycle receive the same utility.
# Death contributes zero QALMs. No discounting or half-cycle correction.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_qalms <- function(trace, utilities, cycle_length_months) {
  stopifnot(identical(as.integer(trace$cycle), seq_len(60L)),
            nrow(trace) == 60L, cycle_length_months == 1,
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= 0),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  
  # 0 decrements in cycles 1-2; 1 in cycle 3; 23 in cycle 25;
  # capped at 23 for every remaining cycle through cycle 60.
  n_decrements <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- utilities$progressive -
    n_decrements * utilities$decrement_per_consecutive_month_of_progression
  
  stable_qalms <- trace$stable * utilities$stable * cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    cycle_length_months
  death_qalms <- numeric(nrow(trace))
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  stopifnot(n_decrements[3L] == 1L, n_decrements[25L] == 23L,
            all(progressive_utility[25:60] == progressive_utility[25L]))
  
  data.frame(
    trace,
    n_decrements = n_decrements,
    stable_utility = utilities$stable,
    progressive_utility = progressive_utility,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms)
  )
}

qalms_standard_tmz <- calculate_qalms(
  trace_standard_tmz, inputs$utilities, inputs$design$cycle_length_months
)
qalms_long_term_tmz <- calculate_qalms(
  trace_long_term_tmz, inputs$utilities, inputs$design$cycle_length_months
)

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display all 60 cycles for both treatments, followed by totals.
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)

print(total_qalys, row.names = FALSE)

# Run after the original inputs assignment and the Markov trace script.
# Reuses inputs, trace_standard_tmz and trace_long_term_tmz.
# Costs are per initial patient, weighted by state occupancy.
# Cycle 1 is the initial distribution and receives a full cycle of costs.
# No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_costs <- function(trace, unit_costs) {
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), seq_len(60L)),
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(all(required_costs %in% names(unit_costs)),
            all(is.finite(unit_costs[required_costs])),
            all(is.finite(occupancy)), all(occupancy >= 0),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  
  # Month = cycle - 1, with cycle 1 receiving the months 1-3 cost.
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unit_costs[["stable_months_1_to_3"]],
    ifelse(trace$cycle <= 7L, unit_costs[["stable_months_4_to_6"]],
           unit_costs[["stable_subsequent_months"]])
  )
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L)
  
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * unit_costs[["progressive"]]
  death_cost <- trace$death * unit_costs[["death"]]
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  data.frame(
    trace,
    month = trace$cycle - 1L,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = unit_costs[["progressive"]],
    death_unit_cost = unit_costs[["death"]],
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost)
  )
}

costs_standard_tmz <- calculate_costs(
  trace_standard_tmz, inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_costs(
  trace_long_term_tmz, inputs$costs$long_term_tmz
)

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Print all 60 cycles for each treatment, followed by totals.
# Calculations retain full precision; printing controls display only.
print(costs_standard_tmz, row.names = FALSE, digits = 10, max = 10000)
print(costs_long_term_tmz, row.names = FALSE, digits = 10, max = 10000)
print(total_costs, row.names = FALSE, digits = 10)

# Run after tmz_qalms.R and tmz_costs.R.
# Reuses total_costs and total_qalms without redefining input data.
# Comparison: Long-term TMZ therapy minus Standard TMZ therapy.

stopifnot(exists("total_costs"), exists("total_qalms"))

get_treatment_value <- function(results, treatment_name, value_column) {
  index <- which(results$treatment == treatment_name)
  stopifnot(length(index) == 1L)
  value <- results[[value_column]][index]
  stopifnot(length(value) == 1L, is.finite(value))
  value
}

incremental_cost <-
  get_treatment_value(total_costs, "Long-term TMZ therapy", "total_cost") -
  get_treatment_value(total_costs, "Standard TMZ therapy", "total_cost")

incremental_qalms <-
  get_treatment_value(total_qalms, "Long-term TMZ therapy", "total_qalms") -
  get_treatment_value(total_qalms, "Standard TMZ therapy", "total_qalms")

# Convert QALMs to QALYs using 12 months per year, retaining full precision.
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICERs are undefined because incremental health benefit is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Keep numeric ICERs at full precision; round only the displayed values.
icer_results <- data.frame(
  measure = c("Cost per QALM gained", "Cost per QALY gained"),
  icer = c(icer_per_qalm, icer_per_qaly)
)
icer_display <- data.frame(
  measure = icer_results$measure,
  ICER = sprintf("%.0f", icer_results$icer)
)
print(icer_display, row.names = FALSE, right = FALSE)