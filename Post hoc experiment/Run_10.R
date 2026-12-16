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
  
  utilities = c(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_progression = 0.02
  ),
  
  costs = list(
    standard_tmz = c(
      stable_months_1_3 = 1944,
      stable_months_4_6 = 2453,
      stable_subsequent_months = 350,
      progressive = 2720,
      death = 0
    ),
    long_term_tmz = c(
      stable_months_1_3 = 1944,
      stable_months_4_6 = 2453,
      stable_subsequent_months = 2453,
      progressive = 2720,
      death = 0
    )
  ),
  
  design = list(
    states = c("stable", "progressive", "death"),
    cycle_length_months = 1L,
    time_horizon_months = 60L
  )
)

# Three-state monthly Markov traces; base R only.
# Cycle 1 is the initial distribution. Exactly 59 transitions produce
# cycles 2:60. No cycle 0 or cycle 61 is generated.
# Assumptions: all patients initially stable; no recovery from progression;
# death is absorbing. Supplied probabilities are monthly probabilities.

states <- c("stable", "progressive", "death")
n_cycles <- 60L
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

transition_inputs <- list(
  standard_tmz = c(stable_to_progressive = 0.0956,
                   stable_to_death = 0.0464,
                   progressive_to_death = 0.0861),
  long_term_tmz = c(stable_to_progressive = 0.0894,
                    stable_to_death = 0.0397,
                    progressive_to_death = 0.0689)
)

make_transition_matrix <- function(p) {
  sp <- unname(p["stable_to_progressive"])
  sd <- unname(p["stable_to_death"])
  pd <- unname(p["progressive_to_death"])
  # Rows: origin state; columns: destination state.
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
  trace <- matrix(0, nrow = n_cycles, ncol = length(initial),
                  dimnames = list(NULL, names(initial)))
  trace[1L, ] <- initial
  if (n_cycles > 1L) {
    for (cycle in seq.int(2L, n_cycles)) {
      trace[cycle, ] <- as.numeric(trace[cycle - 1L, ] %*% P)
    }
  }
  stopifnot(all(abs(rowSums(trace) - 1) < 1e-12),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12))
  data.frame(cycle = seq_len(n_cycles), trace, row.names = NULL)
}

transition_matrices <- lapply(transition_inputs, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial = initial_distribution, n_cycles = n_cycles)

trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Verify the requested indexing and the first transition for both treatments.
for (treatment in names(markov_traces)) {
  tr <- markov_traces[[treatment]]
  P <- transition_matrices[[treatment]]
  stopifnot(nrow(tr) == 60L, identical(tr$cycle, 1:60),
            all(as.numeric(tr[1L, states]) == initial_distribution),
            all(abs(as.numeric(tr[2L, states]) - P["stable", ]) < 1e-12))
}

# Results remain stored without printing. To inspect, run for example:
# View(trace_standard_tmz)
# View(trace_long_term_tmz)
# Costs and utilities do not affect state occupancy and are not applied here.

# Run after the original inputs definition and tmz_markov_trace.R.
# Uses existing inputs and markov_traces; does not redefine input data.
# Interpretation: the requested 0.02 decrement is a utility decrement,
# applied by MODEL CYCLE to everyone currently in progression.
# This is not a progression-duration cohort/tunnel-state calculation:
# later entrants receive the utility scheduled for their model cycle.
# One-month cycles: state proportion * utility gives QALMs per person.
# No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"), exists("markov_traces"),
          inputs$design$cycle_length_months == 1,
          all(c("standard_tmz", "long_term_tmz") %in% names(markov_traces)))

calculate_qalms <- function(trace, utilities, cycle_length_months) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            all(c("stable", "progressive", "death") %in% names(trace)),
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-12))
  
  # 0 decrements for cycles 1-2; 1-23 for cycles 3-25;
  # 23 decrements for every remaining cycle, 26-60.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- unname(utilities["progressive"]) -
    decrement_count * unname(utilities[
      "decrement_per_consecutive_month_progression"])
  
  results <- trace
  results$progressive_decrement_count <- decrement_count
  results$stable_utility <- unname(utilities["stable"])
  results$progressive_utility <- progressive_utility
  results$death_utility <- 0 # Death contributes no quality-adjusted survival.
  results$stable_qalms <- results$stable * results$stable_utility * cycle_length_months
  results$progressive_qalms <- results$progressive * results$progressive_utility * cycle_length_months
  results$death_qalms <- results$death * results$death_utility * cycle_length_months
  results$cycle_qalms <- results$stable_qalms + results$progressive_qalms + results$death_qalms
  results$cumulative_qalms <- cumsum(results$cycle_qalms)
  
  stopifnot(identical(as.integer(decrement_count[1:3]), c(0L, 0L, 1L)),
            decrement_count[25L] == 23L,
            all(progressive_utility[25:60] == progressive_utility[25L]),
            all(is.finite(results$cycle_qalms)))
  results
}

qalm_results <- lapply(markov_traces, calculate_qalms,
                       utilities = inputs$utilities,
                       cycle_length_months = inputs$design$cycle_length_months)

qalm_results_standard_tmz <- qalm_results$standard_tmz
qalm_results_long_term_tmz <- qalm_results$long_term_tmz

total_qalms <- data.frame(
  treatment = names(qalm_results),
  total_qalms = vapply(qalm_results, function(x) sum(x$cycle_qalms), numeric(1)),
  row.names = NULL
)

# Display all 60 cycles for each treatment, then the totals.
print(qalm_results_standard_tmz, row.names = FALSE, max = 10000)
print(qalm_results_long_term_tmz, row.names = FALSE, max = 10000)
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)

print(total_qalys, row.names = FALSE)

# Run after the original inputs definition and tmz_markov_trace.R.
# Reuses inputs and markov_traces without redefining input data.
# Costs are per patient, undiscounted, with no half-cycle correction.
# Cycle 1 is the initial distribution and is costed as explicitly requested.
# Cycle 2 = month 1; cycle 60 = month 59.

stopifnot(exists("inputs"), exists("markov_traces"),
          all(c("standard_tmz", "long_term_tmz") %in% names(markov_traces)))

calculate_cycle_costs <- function(trace, costs) {
  states <- c("stable", "progressive", "death")
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            all(states %in% names(trace)),
            all(is.finite(as.matrix(trace[states]))),
            all(as.matrix(trace[states]) >= 0),
            all(abs(rowSums(trace[states]) - 1) < 1e-12))
  
  # 4 cycles at the months 1-3 rate, 3 at the months 4-6 rate,
  # and 53 at the subsequent-month rate.
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unname(costs["stable_months_1_3"]),
    ifelse(trace$cycle <= 7L, unname(costs["stable_months_4_6"]),
           unname(costs["stable_subsequent_months"]))
  )
  
  results <- trace
  results$month <- results$cycle - 1L # Month 0 denotes the initial distribution.
  results$stable_unit_cost <- stable_unit_cost
  results$progressive_unit_cost <- unname(costs["progressive"])
  results$death_unit_cost <- unname(costs["death"])
  results$stable_cost <- results$stable * results$stable_unit_cost
  results$progressive_cost <- results$progressive * results$progressive_unit_cost
  results$death_cost <- results$death * results$death_unit_cost
  results$cycle_cost <- results$stable_cost + results$progressive_cost + results$death_cost
  results$cumulative_cost <- cumsum(results$cycle_cost)
  
  stopifnot(all(is.finite(results$cycle_cost)),
            sum(results$cycle <= 4L) == 4L,
            sum(results$cycle >= 5L & results$cycle <= 7L) == 3L,
            sum(results$cycle >= 8L) == 53L)
  results
}

cost_results <- setNames(lapply(names(markov_traces), function(treatment) {
  calculate_cycle_costs(markov_traces[[treatment]], inputs$costs[[treatment]])
}), names(markov_traces))

cost_results_standard_tmz <- cost_results$standard_tmz
cost_results_long_term_tmz <- cost_results$long_term_tmz

total_costs <- data.frame(
  treatment = names(cost_results),
  total_cost = vapply(cost_results, function(x) sum(x$cycle_cost), numeric(1)),
  row.names = NULL
)

# Keep full precision in the stored results; print all 60 cycles.
print(cost_results_standard_tmz, row.names = FALSE, max = 10000)
print(cost_results_long_term_tmz, row.names = FALSE, max = 10000)
print(total_costs, row.names = FALSE)

# Run after tmz_costs.R and tmz_qalms.R.
# Reuses total_costs and total_qalms; no input data are redefined.
# Comparison: Long-term TMZ minus Standard TMZ.

stopifnot(exists("total_costs"), exists("total_qalms"))
treatments <- c("standard_tmz", "long_term_tmz")
stopifnot(all(vapply(treatments, function(t) {
  sum(total_costs$treatment == t) == 1L &&
    sum(total_qalms$treatment == t) == 1L
}, logical(1))))

costs <- total_costs$total_cost[match(treatments, total_costs$treatment)]
qalms <- total_qalms$total_qalms[match(treatments, total_qalms$treatment)]
qalys <- qalms / 12
stopifnot(all(is.finite(c(costs, qalms, qalys))))

incremental_cost <- costs[2L] - costs[1L]
incremental_qalms <- qalms[2L] - qalms[1L]
incremental_qalys <- qalys[2L] - qalys[1L]
if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental effectiveness is zero.")
}

# Calculate from full-precision values; round only for display.
icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys
icer_results <- data.frame(
  measure = c("Cost per QALM gained", "Cost per QALY gained"),
  ICER = c(icer_per_qalm, icer_per_qaly)
)
icer_display <- icer_results
icer_display$ICER <- sprintf("%.0f", icer_results$ICER)
print(icer_display, row.names = FALSE)
