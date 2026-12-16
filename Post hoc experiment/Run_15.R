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

# Three-state monthly Markov traces for Standard and Long-term TMZ.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing; supplied transition probabilities are monthly.
# Exactly 60 rows: cycle 1 is the initial distribution (time zero),
# and cycles 2-60 apply 59 monthly transitions. No cycle 0 or 61 is added.

states <- c("stable", "progressive", "death")
n_cycles <- 60L
cycle_length_months <- 1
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
  # Rows are origin states; columns are destination states.
  sp <- unname(p["stable_to_progressive"])
  sd <- unname(p["stable_to_death"])
  pd <- unname(p["progressive_to_death"])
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
  trace <- matrix(0, nrow = n_cycles, ncol = length(states),
                  dimnames = list(NULL, states))
  trace[1, ] <- initial_distribution[states]
  
  for (cycle in 2:n_cycles) {
    trace[cycle, ] <- trace[cycle - 1L, ] %*% P
  }
  
  stopifnot(nrow(trace) == 60L,
            all(trace[1, ] == initial_distribution[states]),
            all(abs(rowSums(trace) - 1) < 1e-12),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12),
            all(diff(trace[, "death"]) >= -1e-12))
  data.frame(cycle = seq_len(n_cycles), trace, row.names = NULL)
}

transition_matrices <- lapply(transition_inputs, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace)

trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Results are stored silently as proportions, with exactly 60 rows each.
# To display a trace interactively, run e.g.:
# print(trace_standard_tmz)
# print(trace_long_term_tmz)

# Run after the original inputs assignment and the Markov trace script.
# Uses existing inputs, trace_standard_tmz and trace_long_term_tmz.
# No input data are redefined.
# The requested decrement is interpreted as 0.02 utility units per step.
# This is a model-cycle schedule shared by everyone in progression, rather
# than a patient-specific duration schedule (which would need tunnel states
# or tracking of separate progression-entry cohorts).
# Each of the 60 rows contributes one monthly reward, including cycle 1,
# as requested. No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_qalms <- function(trace) {
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), seq_len(60L)),
            all(is.finite(as.matrix(trace[c("stable", "progressive", "death")]))),
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-12))
  
  # 0 decrements for cycles 1-2, 1-23 for cycles 3-25,
  # then exactly 23 decrements for cycles 26-60.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    decrement_count *
    inputs$utilities$decrement_per_consecutive_month_of_progression
  
  # Death contributes zero utility. Multiplying utility by months yields
  # quality-adjusted life months (QALMs); divide by 12 only for QALYs.
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- rep(0, nrow(trace))
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  stopifnot(decrement_count[3] == 1L, decrement_count[25] == 23L,
            all(progressive_utility[26:60] == progressive_utility[25]))
  
  data.frame(trace,
             progressive_decrement_count = decrement_count,
             stable_utility = inputs$utilities$stable,
             progressive_utility = progressive_utility,
             death_utility = 0,
             stable_qalms = stable_qalms,
             progressive_qalms = progressive_qalms,
             death_qalms = death_qalms,
             cycle_qalms = cycle_qalms,
             cumulative_qalms = cumsum(cycle_qalms))
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz)
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz)

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display every cycle for both treatments, followed by the totals.
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)

print(total_qalys, row.names = FALSE)

# Run after the original inputs assignment and Markov trace script.
# Uses existing inputs and traces without redefining input data.
# Cycle 1 is the initial distribution; cycles 2-60 are months 1-59.
# Charge cycle 1 using the same stable-state unit cost as cycles 2-4.
# All supplied costs are treated as per-cycle state costs.
# No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_costs <- function(trace, cost_inputs) {
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), seq_len(60L)))
  proportions <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(proportions)),
            all(proportions >= 0), all(proportions <= 1),
            all(abs(rowSums(proportions) - 1) < 1e-12))
  
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L,
    cost_inputs[["stable_months_1_to_3"]],
    ifelse(trace$cycle <= 7L,
           cost_inputs[["stable_months_4_to_6"]],
           cost_inputs[["stable_subsequent_months"]])
  )
  
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * cost_inputs[["progressive"]]
  death_cost <- trace$death * cost_inputs[["death"]]
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L)
  
  data.frame(
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = cost_inputs[["progressive"]],
    death_unit_cost = cost_inputs[["death"]],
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

# Keep full precision in calculations; display all 60 cycles per treatment.
print(costs_standard_tmz, row.names = FALSE, digits = 10, max = 10000)
print(costs_long_term_tmz, row.names = FALSE, digits = 10, max = 10000)
print(total_costs, row.names = FALSE, digits = 10)

# Run after the QALM and cost scripts. No inputs are redefined.
# Comparison: Long-term TMZ therapy minus Standard TMZ therapy.
# Use full precision for calculations; round only the displayed ICERs.

stopifnot(exists("total_costs"), exists("total_qalms"))

standard_cost_row <- match("Standard TMZ therapy", total_costs$treatment)
long_term_cost_row <- match("Long-term TMZ therapy", total_costs$treatment)
standard_qalm_row <- match("Standard TMZ therapy", total_qalms$treatment)
long_term_qalm_row <- match("Long-term TMZ therapy", total_qalms$treatment)
stopifnot(!anyNA(c(standard_cost_row, long_term_cost_row,
                   standard_qalm_row, long_term_qalm_row)))

incremental_cost <- total_costs$total_cost[long_term_cost_row] -
  total_costs$total_cost[standard_cost_row]
incremental_qalms <- total_qalms$total_qalms[long_term_qalm_row] -
  total_qalms$total_qalms[standard_qalm_row]
incremental_qalys <- incremental_qalms / 12

stopifnot(all(is.finite(c(incremental_cost, incremental_qalms,
                          incremental_qalys))))
if (incremental_qalms == 0) {
  stop("ICERs are undefined because incremental effectiveness is zero.")
}

icer_results <- data.frame(
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_effect = c(incremental_qalms, incremental_qalys),
  ICER = c(incremental_cost / incremental_qalms,
           incremental_cost / incremental_qalys)
)

# Character formatting ensures no decimal places appear in the output.
icer_display <- data.frame(
  comparison = "Long-term TMZ versus Standard TMZ",
  units = c("Cost per QALM gained", "Cost per QALY gained"),
  ICER = formatC(icer_results$ICER, format = "f", digits = 0,
                 big.mark = ",")
)
print(icer_display, row.names = FALSE, right = FALSE)